"""Run the nine NMOS cases under three device/worker configurations."""

import argparse
import csv
import math
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


DEVICES = [
    (2, 10, 1e16),
    (1, 5, 5e15),
    (1, 5, 2e16),
    (1, 20, 5e15),
    (1, 20, 2e16),
    (3, 5, 5e15),
    (3, 5, 2e16),
    (3, 20, 5e15),
    (3, 20, 2e16),
]
PROFILES = [(1, 23), (2, 16), (4, 8)]
EXPECTED = [
    ("iv", gate / 100, drain / 10)
    for gate in range(30, 141, 5)
    for drain in range(11)
] + [
    ("metric_difference", 1.395, 1.0),
    ("metric_difference", 1.405, 1.0),
    ("metric_difference", 1.4, 0.995),
    ("metric_difference", 1.4, 1.005),
]


def save_csv(path, rows, columns):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def run_device(binary, folder, case, workers, profile):
    length, oxide, doping = DEVICES[case]
    folder.mkdir()
    start = time.monotonic()
    with (folder / "run.log").open("w", encoding="utf-8") as log:
        proc = subprocess.run(
            [str(binary), "--pilot", str(length), str(oxide), str(doping), str(workers)],
            cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=False,
        )
    return read_device(folder, case, profile, time.monotonic() - start, proc.returncode)


def read_device(folder, case, profile, elapsed, exit_code):
    length, oxide, doping = DEVICES[case]
    file = folder / "output" / "pilot_points.csv"
    points = {}
    if file.exists():
        with file.open(newline="", encoding="utf-8") as data:
            for point in csv.DictReader(data):
                key = point["kind"], float(point["Vgs_V"]), float(point["Vds_V"])
                if key in points:
                    raise RuntimeError(f"Duplicate bias in {file}: {key}")
                points[key] = point
    if set(points) - set(EXPECTED):
        raise RuntimeError(f"Unexpected biases in {file}")
    outside_error = ""
    log = folder / "run.log"
    if len(points) != len(EXPECTED) and log.is_file():
        outside_error = log.read_text(encoding="utf-8", errors="replace").strip()
    failures = []
    converged = 0
    imbalance = 0.0
    for key in EXPECTED:
        point = points.get(key)
        if point and point["converged"] == "1":
            currents = [float(point[name]) for name in ("Id_A", "Is_A", "Ib_A")]
            if not all(math.isfinite(v) for v in (*currents, float(point["Qg_C"]))):
                raise RuntimeError(f"Invalid result marked converged in {file}: {key}")
            converged += 1
            imbalance = max(imbalance, abs(sum(currents)))
        else:
            kind, gate, drain = key
            failures.append(dict(
                profile=profile, device=case, kind=kind, Vgs_V=gate, Vds_V=drain,
                attempted=int(point is not None), elapsed_s=point["elapsed_s"] if point else "",
                iterations=point["newton_iterations"] if point else "",
                residual=point["normalized_residual"] if point else "",
                reason=point["error"] if point else outside_error or "No record",
            ))
    summary = dict(
        profile=profile, device=case, L_um=length, tox_nm=oxide, NA_cm3=doping,
        elapsed_s=elapsed, exit_code=exit_code, attempted=len(points),
        converged=converged, failed=len(points) - converged, missing=len(EXPECTED) - len(points),
        max_terminal_imbalance_A=imbalance if converged else "",
    )
    return summary, failures


def write_summary(output, profiles, summaries, failures):
    failures.sort(key=lambda row: (row["profile"], row["device"], row["kind"],
                                   row["Vgs_V"], row["Vds_V"]))
    save_csv(output / "profiles.csv", profiles, list(profiles[0]))
    save_csv(output / "devices.csv", summaries, list(summaries[0]))
    save_csv(output / "failed_points.csv", failures,
             ["profile", "device", "kind", "Vgs_V", "Vds_V", "attempted",
              "elapsed_s", "iterations", "residual", "reason"])


def profile_summary(devices, workers, wall, rows):
    planned = len(DEVICES) * len(EXPECTED)
    totals = {key: sum(row[key] for row in rows)
              for key in ("attempted", "converged", "failed", "missing")}
    return dict(
        profile=f"{devices}x{workers}", concurrent_devices=devices, workers_per_device=workers,
        wall_s=wall, planned=planned, **totals,
        convergence_pct=100 * totals["converged"] / planned,
        devices_per_hour=len(DEVICES) * 3600 / wall,
    )


def summarize_existing(output):
    """Build the same reports from the benchmark's Bash-managed device runs."""
    profiles, summaries, failures = [], [], []
    for devices, workers in PROFILES:
        profile = f"{devices}x{workers}"
        folder = output / profile
        wall = float((folder / "elapsed.txt").read_text().strip())
        rows = []
        for case in range(len(DEVICES)):
            job = folder / f"device_{case:02}"
            elapsed = float((job / "elapsed.txt").read_text().strip())
            exit_code = int((job / "exit_code.txt").read_text().strip())
            row, points = read_device(job, case, profile, elapsed, exit_code)
            rows.append(row)
            failures.extend(points)
        summaries.extend(rows)
        profiles.append(profile_summary(devices, workers, wall, rows))
    write_summary(output, profiles, summaries, failures)


def run_benchmark(binary, output):
    output.mkdir(parents=True)
    profiles, summaries, failures = [], [], []
    for devices, workers in PROFILES:
        profile = f"{devices}x{workers}"
        print(f"START {profile}: {len(DEVICES)} devices", flush=True)
        folder = output / profile
        folder.mkdir()
        start = time.monotonic()
        profile_devices = []
        with ThreadPoolExecutor(max_workers=devices) as pool:
            tasks = [
                pool.submit(run_device, binary, folder / f"device_{case:02}", case, workers, profile)
                for case in range(len(DEVICES))
            ]
            for task in as_completed(tasks):
                row, point_failures = task.result()
                profile_devices.append(row)
                failures.extend(point_failures)
                print(f"{profile} device {row['device']:02}: "
                      f"{row['converged']}/257 in {row['elapsed_s']:.2f} s", flush=True)
        wall = time.monotonic() - start
        profile_devices.sort(key=lambda row: row["device"])
        summaries.extend(profile_devices)
        summary = profile_summary(devices, workers, wall, profile_devices)
        profiles.append(summary)
        write_summary(output, profiles, summaries, failures)
        print(f"DONE {profile}: {summary['converged']}/{summary['planned']} in {wall:.2f} s",
              flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path, nargs="?")
    parser.add_argument("output", type=Path)
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if args.summarize:
        summarize_existing(args.output.resolve(strict=True))
    elif args.binary is not None:
        run_benchmark(args.binary.resolve(strict=True), args.output.resolve())
    else:
        parser.error("specify the simulator binary or --summarize")
