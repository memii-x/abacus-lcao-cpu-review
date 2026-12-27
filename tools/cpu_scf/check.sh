#!/usr/bin/env bash
# Run in an unused working directory. Prefix paths are resolved before changing directories.
set -euo pipefail
export ABACUS_CPU_GRID_BALANCE=auto
src=$(cd "$(dirname "$0")/../.." && pwd)
exe=$(realpath "${1:?usage: check.sh EXE WORK_DIR [BASELINE_EXE]}")
work=$(realpath -m "${2:?missing output path}")
test -x "$exe"
mkdir "$work"
run() {
    bash "$src/tools/cpu_scf/run.sh" "$src" "$1" "$work/$2" "$3"
}
if [[ $# == 3 ]]; then run "$(realpath "$3")" base off; fi
run "$exe" off off
run "$exe" local local
run "$exe" boxes boxes
run "$exe" on on
python3 "$src/tools/cpu_scf/compare.py" "$work"
bash "$src/tools/cpu_scf/extra.sh" "$work" "$exe" "${3:-$exe}"
python3 -B "$src/tools/cpu_scf/extended.py" "$work"
