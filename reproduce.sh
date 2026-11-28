#!/usr/bin/env bash
# Recreate all manuscript figures and the LaTeX values that describe them.
set -euo pipefail
repo="$(cd -- "$(dirname -- "$0")" && pwd -P)"
python_bin="${PYTHON_BOOTSTRAP:-python3}"
julia_bin="${JULIA:-julia}"
preset=production
samples=8192
if [[ "${1:-}" == "--pilot" ]]; then
    preset=pilot
    samples=32
    shift
fi
if (( $# )); then
    echo "Usage: bash reproduce.sh [--pilot]" >&2
    exit 2
fi
command -v "$julia_bin" >/dev/null || { echo "Install Julia 1.12.7 or set JULIA to its executable." >&2; exit 1; }
"$python_bin" -c 'import sys; sys.exit(0 if sys.version_info >= (3,11) else "Python 3.11 or later is required.")'
"$julia_bin" --startup-file=no -e 'VERSION.major == 1 && VERSION.minor == 12 || error("Use Julia 1.12 (tested on 1.12.7)")'
# The shell holds descriptor 9, so its advisory lock survives the Python call.
exec 9>"$repo/.release.lock"
"$python_bin" -c '
import fcntl, sys
try:
    fcntl.flock(9, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    sys.exit("Another release is in progress in this checkout.")
'
if [[ ! -x "$repo/.venv/bin/python" ]]; then
    "$python_bin" -m venv "$repo/.venv"
fi
"$repo/.venv/bin/python" -m pip install --disable-pip-version-check -r "$repo/requirements.txt"
"$julia_bin" --startup-file=no --project="$repo/paper/julia" -e 'using Pkg; Pkg.instantiate()'
export JULIA="$julia_bin"
export MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-$repo/runs/.matplotlib}"
mkdir -p "$MPLCONFIGDIR"
"$repo/.venv/bin/python" "$repo/paper/reproduce.py" all --out "$repo/runs/$preset" \
    --samples "$samples" --jobs "${PAPER_JOBS:-1}" --threads "${PAPER_THREADS:-4}" \
    --chunk "${PAPER_CHUNK:-16}"
printf '\nCopy %s/figures/ beside main_arxiv.tex and recompile the document.\n' "$repo"
