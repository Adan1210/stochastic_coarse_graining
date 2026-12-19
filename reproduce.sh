#!/usr/bin/env bash
# Single entry point. Julia (with CUDA on the GPUs) computes every number;
# Matplotlib only draws the CSVs. Results are published to gallery/.
#
#   bash reproduce.sh          full study: exact N=6-16, Monte Carlo N=16-22, all figures
#   bash reproduce.sh smoke    quick end-to-end check at N=6,8 (output kept in runs/)
#   bash reproduce.sh plot     redraw the figures from the published CSVs
#   bash reproduce.sh verify   check the published gallery
#   bash reproduce.sh test     independent CPU tests of the solvers
set -Eeuo pipefail
cd "$(dirname "$0")"
mode=${1:-full}
case "$mode" in full|smoke|plot|verify|test) ;; *) sed -n '5,9p' "$0" >&2; exit 2 ;; esac
[[ $# -le 1 ]] || { sed -n '5,9p' "$0" >&2; exit 2; }
export SCG_MODE=$([[ $mode == smoke ]] && echo smoke || echo full)
jl=("${JULIA:-julia}" --startup-file=no --project=src)
threads=${CPU_THREADS:-32}
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo 'CPU_THREADS must be a positive integer' >&2; exit 2; }

case "$mode" in
    test) exec "${jl[@]}" src/tests.jl ;;
    verify) "${jl[@]}" src/provenance.jl --check; exec "${jl[@]}" src/verify.jl ;;
esac

# Matplotlib in a local environment (requirements.txt), unless PYTHON is given.
py=${PYTHON:-.venv/bin/python}
if [[ -z ${PYTHON:-} ]]; then
    [[ -x $py ]] || "${PYTHON_BOOTSTRAP:-python3}" -m venv .venv
    "$py" -c 'import matplotlib' 2>/dev/null || "$py" -m pip install -r requirements.txt
fi
# Lock on this script itself, so no lock file is left behind.
exec 9<"$0"
flock -n 9 || { echo 'Another run is active in this checkout.' >&2; exit 1; }

# runs/ only holds the checkpoints of the current run. RESUME=runs/<name> continues one.
run=${RESUME:-runs/$mode-$(date -u +%Y%m%dT%H%M%SZ)}
mkdir -p "$run/.matplotlib"
export MPLBACKEND=Agg MPLCONFIGDIR="$PWD/$run/.matplotlib"
exec > >(tee -a "$run/run.log") 2>&1
echo "=== $(date -u) mode=$mode run=$run"

if [[ $mode == full || $mode == smoke ]]; then
    if [[ -z ${BACKEND:-} ]]; then
        BACKEND=cpu
        if command -v nvidia-smi >/dev/null && nvidia-smi -L 2>/dev/null | grep -q GPU; then BACKEND=cuda; fi
    fi
    export BACKEND USE_MKL=${USE_MKL:-1} CPU_THREADS=$threads
    if [[ $BACKEND == cuda ]]; then
        ids=${GPU_IDS:-$(nvidia-smi --query-gpu=index --format=csv,noheader | paste -sd,)}
        [[ $ids =~ ^[0-9]+(,[0-9]+)*$ ]] || { echo 'Use numeric GPU_IDS' >&2; exit 2; }
        IFS=, read -ra devices <<< "$ids"
    else
        devices=(cpu)
    fi
    "${jl[@]}" src/environment.jl "$run/environment.txt"
    # Checkpoints are only reused with identical sources, backend and Julia version.
    identity=$({ echo "$mode $BACKEND $USE_MKL"; "${JULIA:-julia}" --version
                 sha256sum src/{common,kernels,mc,exact,propagate}.jl src/Project.toml; } | sha256sum)
    if [[ -f $run/identity.txt ]]; then
        [[ $(cat "$run/identity.txt") == "$identity" ]] || { echo "Incompatible checkpoints in $run" >&2; exit 1; }
    else
        echo "$identity" > "$run/identity.txt"
    fi
    pids=()
    trap 'for p in ${pids[@]+"${pids[@]}"}; do kill "$p" 2>/dev/null || true; done' EXIT
    # One Monte Carlo worker per GPU and two CPU jobs (exact sizes, field controls).
    for i in "${!devices[@]}"; do
        if [[ $BACKEND == cuda ]]; then export CUDA_VISIBLE_DEVICES=${devices[i]}; fi
        "${jl[@]}" --threads=1 src/propagate.jl "$run" "$((i+1))" "${#devices[@]}" &
        pids+=("$!")
    done
    unset CUDA_VISIBLE_DEVICES
    for task in exact controls; do
        "${jl[@]}" src/exact.jl "$run" "$task" &
        pids+=("$!")
    done
    failed=0
    for p in "${pids[@]}"; do wait "$p" || failed=1; done
    pids=()
    ((failed == 0)) || { echo "FAILED. Rerun with RESUME=$run bash reproduce.sh $mode"; exit 1; }
    echo "=== Calculations finished $(date -u)"
fi

# Build the complete gallery in a staging folder; publish only if every check passes.
export SCG_OUTPUT=$PWD/$run/gallery
rm -rf "$SCG_OUTPUT"
mkdir -p "$SCG_OUTPUT/data"
if [[ $mode == plot ]]; then
    cp -r gallery/data/. "$SCG_OUTPUT/data/"
    cp gallery/*.tex gallery/environment.txt "$SCG_OUTPUT/"
else
    "${jl[@]}" src/montecarlo.jl "$run"
    "${jl[@]}" --threads="$threads" src/small.jl "$run"
    cp "$run/environment.txt" "$SCG_OUTPUT/"
    "$py" -c 'import matplotlib, sys; print(f"\nPython {sys.version.split()[0]}, Matplotlib {matplotlib.__version__}")' \
        >> "$SCG_OUTPUT/environment.txt"
fi
# Every number the manuscript quotes in its text, from the CSV files above.
"${jl[@]}" src/numbers.jl
"$py" src/plot.py
"${jl[@]}" src/verify.jl
"${jl[@]}" src/readme.jl
(cd "$SCG_OUTPUT" && find . -type f ! -name SHA256SUMS -printf '%P\n' | LC_ALL=C sort | xargs -d '\n' sha256sum > SHA256SUMS)

if [[ $mode == smoke ]]; then
    echo "Smoke run passed. Inspect $SCG_OUTPUT"
    exit 0
fi
"${jl[@]}" src/provenance.jl
rm -rf gallery.previous
[[ ! -d gallery ]] || mv gallery gallery.previous
mv "$SCG_OUTPUT" gallery
rm -rf gallery.previous
(cd gallery && sha256sum -c --quiet SHA256SUMS)
echo "=== Published gallery/ $(date -u)"
# Checkpoints are no longer needed once the gallery is published and sealed.
rm -rf "$run"
rmdir runs 2>/dev/null || true
