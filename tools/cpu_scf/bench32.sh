#!/usr/bin/env bash
# Build the original and optimized executables with identical CMake options.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
out=$(realpath -m "${1:?usage: bench32.sh NEW_DIR [CMAKE_OPTIONS...]}")
shift
base=c10318040538abaecf4d299847485bfd079e79c5
if ! git -C "$repo" cat-file -e "$base^{commit}" 2>/dev/null; then
    echo "The reference commit is missing. Use a full git clone (no --depth)." >&2
    exit 1
fi
mkdir -- "$out"
git clone --quiet --no-checkout --local "$repo" "$out/reference"
git -C "$out/reference" checkout --quiet --detach "$base"
for source in "$out/reference" "$repo"; do
    git -C "$source" rev-parse HEAD
done | tee "$out/revisions.txt"
bash "$here/build.sh" --source "$out/reference" "$out/build-base" "$@" |& tee "$out/base.log"
bash "$here/build.sh" "$out/build-cpu" "$@" |& tee "$out/cpu.log"
python3 -B "$here/bench32/run.py" "$out/build-cpu/abacus_basic_para" \
    "$out/build-base/abacus_basic_para" "$out/results" |& tee "$out/bench.log"
