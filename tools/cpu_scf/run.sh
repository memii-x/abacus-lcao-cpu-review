#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$1" && pwd)
exe=$(realpath "$2")
target=$(realpath -m "$3")
mode=$4
test -x "$exe"
mkdir "$target"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ABACUS_CPU_SCF="$mode"
sha256sum "$exe" > "$target/binary.sha256"
for case in si slab; do
  dir=$target/$case
  mkdir "$dir"
  cd "$dir"
  if [[ $case == si ]]; then
    cp "$root"/tests/03_NAO_multik/scf_pp_upf1/{STRU,KPT} .
    threshold=1e-8
    bands=6
    pools=2
  else
    cat > STRU <<'EOF'
ATOMIC_SPECIES
C 12.011 C_ONCV_PBE-1.0.upf
O 15.999 O_ONCV_PBE-1.0.upf

NUMERICAL_ORBITAL
C_gga_8au_100Ry_2s2p1d.orb
O_gga_7au_100Ry_2s2p1d.orb

LATTICE_CONSTANT
1.0

LATTICE_VECTORS
16 0 0
0 16 0
0 0 40

ATOMIC_POSITIONS
Cartesian
C
0
1
8 8 10.0 1 1 1
O
0
1
8 8 12.2 1 1 1
EOF
    printf 'K_POINTS\n0\nGamma\n2 1 1 0 0 0\n' > KPT
    # Resolve force differences below the existing regression tolerance.
    threshold=1e-10
    bands=8
    pools=1
  fi
  mkdir resources
  for item in $(awk '/^ATOMIC_SPECIES/{s=1;next} /^NUMERICAL_ORBITAL/{s=2;next} /^LATTICE_CONSTANT/{exit} NF && s==1{print $3} NF && s==2{print $1}' STRU);do
    cp "$root/tests/PP_ORB/$item" resources/
  done
  cat > INPUT <<EOF
INPUT_PARAMETERS
suffix cpu
calculation scf
basis_type lcao
ks_solver scalapack_gvx
nbands $bands
nspin 1
symmetry -1
gamma_only 0
kpar $pools
pseudo_dir ./resources
orbital_dir ./resources
ecutwfc 25
scf_thr $threshold
scf_nmax 100
mixing_type broyden
mixing_beta 0.3
smearing_method gauss
smearing_sigma 0.002
cal_force 1
cal_stress 0
EOF
  sha256sum INPUT KPT STRU resources/* > inputs.sha256
  mpirun -np 4 "$exe" > run.log 2>&1 || { tail -50 run.log; exit 1; }
  grep -i 'final_etot' OUT.cpu/running_scf.log
done
