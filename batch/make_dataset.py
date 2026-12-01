"""Generate the reproducible 2,000-device input manifest."""

import csv
import math
import random
import sys
from pathlib import Path


def nested_samples(rng):
    # The first 100 samples also form a Latin hypercube at the coarser resolution.
    groups = [list(range(i, i + 20)) for i in range(0, 2000, 20)]
    for group in groups:
        rng.shuffle(group)
    first = [group[0] for group in groups]
    rest = [index for group in groups for index in group[1:]]
    rng.shuffle(first)
    rng.shuffle(rest)
    return [(index + rng.random()) / 2000 for index in first + rest]


def squared_distance(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b))


def make_manifest(path):
    axes = [nested_samples(random.Random(20261127 + axis)) for axis in range(3)]
    samples = list(zip(*axes))
    selected = [min(range(100), key=lambda i: squared_distance(samples[i], (0.5,) * 3))]
    while len(selected) < 20:
        candidates = (i for i in range(100) if i not in selected)
        selected.append(max(candidates, key=lambda i: min(
            squared_distance(samples[i], samples[j]) for j in selected)))
    splits = ["train"] * 1400 + ["validation"] * 300 + ["test"] * 300
    random.Random(20261201).shuffle(splits)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["device", "L_um", "tox_nm", "NA_cm3", "split", "save_fields"])
        log_min, log_max = math.log10(5e15), math.log10(2e16)
        for i, (length, oxide, doping) in enumerate(samples):
            writer.writerow([f"{i:04d}", format(1 + 2 * length, ".16g"),
                             format(5 + 15 * oxide, ".16g"),
                             format(10 ** (log_min + (log_max - log_min) * doping), ".16g"),
                             splits[i], int(i in selected)])


if __name__ == "__main__":
    make_manifest(Path(sys.argv[1]))
