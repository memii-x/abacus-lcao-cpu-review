#!/usr/bin/env bash
# Additional k-parallel checks using the same CO input as the single-pool case.
set -euo pipefail
work=$(realpath "$1")
opt=$(realpath "$2")
base=$(realpath "${3:-$2}")
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir "$work/extra"
for mode in base on; do
    exe=$opt
    export ABACUS_CPU_SCF=on
    if [[ $mode == base ]]; then
        exe=$base
        export ABACUS_CPU_SCF=off
    fi
    for case in cross matrix; do
        dir=$work/extra/$mode/$case
        mkdir -p "$dir"
        cd "$dir"
        cp -r "$work/off/slab"/{INPUT,KPT,STRU,resources} .
        sed -i 's/^kpar 1$/kpar 2/' INPUT
        if [[ $case == matrix ]]; then
            printf 'out_chg 1 12\nout_mat_hs2 1 12\nout_mat_r 1 12\n' >> INPUT
        fi
        sha256sum INPUT KPT STRU resources/* > inputs.sha256
        sha256sum "$exe" > binary.sha256
        mpirun -np 4 "$exe" > run.log 2>&1 || { tail -40 run.log; exit 1; }
        grep -i 'final_etot' OUT.cpu/running_scf.log
    done
done
