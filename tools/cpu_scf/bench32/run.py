"""Run two reversed passes of the fixed 4 x 2 LCAO benchmark with Open MPI."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from report import compare, read_run, summarize

HERE = Path(__file__).resolve().parent
LIBRARY = HERE.parents[2] / "tests" / "PP_ORB"
RESOURCES = ("Si_ONCV_PBE-1.0.upf", "Si_gga_8au_100Ry_2s2p1d.orb")


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for data in iter(lambda: stream.read(1 << 20), b""):
            digest.update(data)
    return digest.hexdigest()


def prepare(directory, case):
    directory.mkdir(parents=True)
    for name in ("INPUT", "KPT", "STRU"):
        shutil.copyfile(HERE / case / name, directory / name)
    # Preserve the final empty record in the measured P101 structure and its input hash.
    if case == "si32":
        with (directory / "STRU").open("ab") as stream:
            stream.write(b"\n")
    (directory / "resources").mkdir()
    for name in RESOURCES:
        shutil.copyfile(LIBRARY / name, directory / "resources" / name)
    manifest = directory / "inputs.sha256"
    files = [p for p in sorted(directory.rglob("*")) if p.is_file()]
    manifest.write_text("".join(f"{sha256(p)}  {p.relative_to(directory)}\n" for p in files))
    return sha256(manifest)


def launch(directory, case, mode, binary, binary_hash):
    inputs = prepare(directory, case)
    env = dict(ABACUS_CPU_SCF="off" if mode == "base" else mode,
               ABACUS_CPU_GRID_BALANCE="auto", OMP_NUM_THREADS="2", OMP_PLACES="threads", OMP_PROC_BIND="close",
               OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    cmd = ["mpirun", "-np", "4", "--bind-to", "none", "python3", "-B",
           str(HERE / "pin.py"), str(binary)]
    with (directory / "run.log").open("xb") as log:
        start = time.perf_counter()
        rc = subprocess.run(cmd, cwd=directory, env={**os.environ, **env},
                            stdout=log, stderr=subprocess.STDOUT).returncode
        wall = time.perf_counter() - start
    meta = dict(mode=mode, case=case, inputs=inputs, cmd=cmd, env=env,
                binary_sha256=binary_hash, wall_s=wall, exit=rc)
    (directory / "meta.json").write_text(json.dumps(meta, indent=2))
    if rc:
        raise RuntimeError(f"mpirun returned {rc}, see {directory / 'run.log'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("optimized", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("new_directory", type=Path)
    args = parser.parse_args()
    opt, base = args.optimized.resolve(strict=True), args.reference.resolve(strict=True)
    hashes = {exe: sha256(exe) for exe in (base, opt)}
    if hashes[opt] == hashes[base]:
        parser.error("Pass the optimized binary and an independently built reference.")
    out = args.new_directory.resolve()
    out.mkdir(parents=True)
    if len(os.sched_getaffinity(0)) < 8:
        parser.error("Allow at least eight logical CPUs on this Linux host.")
    order = [(m, c) for m in ("base", "local", "on", "boxes", "off")
             for c in ("si32", "sheet32")]
    rows = []
    for rep, sequence in enumerate((order, reversed(order)), 1):
        for mode, case in sequence:
            exe = base if mode == "base" else opt
            d = out / f"r{rep}" / case / mode
            print(f"Starting {d.relative_to(out)}", flush=True)
            launch(d, case, mode, exe, hashes[exe])
            row = read_run(d, rep, case, mode)
            rows.append(row)
            print(f"  {row['iterations']} iterations, grid {row['grid']:.2f} s, "
                  f"wall {row['wall']:.3f} s, mapped ranks {row['rebalance']}, "
                  f"cached ranks {row['cache']}", flush=True)
    compare(out, rows)
    summarize(out, rows)
    print(f"PASS 20 SCF runs. See {out / 'summary.md'} and {out / 'runs.csv'}.")


if __name__ == "__main__":
    main()
