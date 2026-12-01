#!/usr/bin/env bash
set -eu
export LC_ALL=C

binary="$(realpath "$1")"
manifest="$(realpath "$2")"
root="$3"
shift 3
groups=("$@")
slots=2
workers=16
if (( ${#groups[@]} > 0 )); then
    slots=${#groups[@]}
    workers=8
fi
mkdir -p "$root"
exec 9>"$root/.lock"
flock -n 9 || { echo "This dataset is already running." >&2; exit 1; }

run_device() {
    local id="$1" length="$2" oxide="$3" doping="$4" fields="$5" cpus="$6" rc=0
    local dir="$root/device_$id"
    mkdir -p "$dir"
    if [[ -f "$dir/complete" ]]; then
        return 0
    fi
    printf 'START %s %s\n' "$id" "$(date -Is)"
    (
        cd "$dir"
        args=(--pilot "$length" "$oxide" "$doping" "$workers")
        if [[ "$fields" == 1 ]]; then args+=(--fields); fi
        command=("$binary")
        if [[ -n "$cpus" ]]; then command=(taskset -c "$cpus" "$binary"); fi
        "${command[@]}" "${args[@]}" >> run.log 2>&1 || rc=$?
        if [[ "$rc" == 0 || "$rc" == 2 ]] &&
           [[ -f output/pilot_points.csv ]] &&
           [[ "$(wc -l < output/pilot_points.csv)" == 258 ]]; then
            printf '%s\n' "$rc" > complete.tmp
            mv complete.tmp complete
            printf 'DONE %s %s %s\n' "$id" "$(grep 'converged_points=' run.log | tail -1)" "$(date -Is)"
        else
            printf 'INCOMPLETE %s exit=%s %s\n' "$id" "$rc" "$(date -Is)"
        fi
    )
}

pids=()
{
    read -r header
    while IFS=, read -r id length oxide doping split fields; do
        if [[ -f "$root/device_$id/complete" ]]; then continue; fi
        while true; do
            for ((slot=0; slot<slots; ++slot)); do
                if [[ -z "${pids[slot]:-}" ]] || ! kill -0 "${pids[slot]}" 2>/dev/null; then
                    break
                fi
            done
            if (( slot < slots )); then break; fi
            sleep 1
        done
        run_device "$id" "$length" "$oxide" "$doping" "$fields" "${groups[slot]:-}" &
        pids[slot]=$!
    done
} < "$manifest"
wait
echo "DATASET_ATTEMPTS_FINISHED $(date -Is)"
