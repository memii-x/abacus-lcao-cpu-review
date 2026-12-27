"""Isolate grid ownership in two CPU LCAO SCF benchmarks. Python 3.8+, Linux, Open MPI."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import mean
import struct
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent / "bench32"
sys.path.insert(0, str(BENCH))
from report import density, grid_tables, records, require, save_tables

LIBRARY = HERE.parents[2] / "tests" / "PP_ORB"
RESOURCES = ("Si_ONCV_PBE-1.0.upf", "Ge_ONCV_PBE-1.0.upf",
             "Si_gga_6au_100Ry_2s2p1d.orb", "Ge_gga_8au_100Ry_2s2p2d.orb")
# MPI ranks, Ge sites and Si sites. Layout decisions are made by the executable.
CASES = {"layered": (3, 16, 32), "doped": (4, 8, 56)}
ORDERS = (("off", "auto"), ("auto", "off"))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def inputs(directory):
    files = ["INPUT", "KPT", "STRU"] + ["resources/" + name for name in RESOURCES]
    return {name: digest(directory / name) for name in files}


def launch(directory, case, mode, binary):
    directory.mkdir(parents=True)
    for name in ("INPUT", "KPT", "STRU"):
        shutil.copyfile(HERE / case / name, directory / name)
    (directory / "resources").mkdir()
    for name in RESOURCES:
        shutil.copyfile(LIBRARY / name, directory / "resources" / name)
    env = dict(ABACUS_CPU_SCF="on", ABACUS_CPU_GRID_BALANCE=mode,
               OMP_NUM_THREADS="2", OMP_DYNAMIC="FALSE", OMP_PLACES="threads",
               OMP_PROC_BIND="close", OMP_MAX_ACTIVE_LEVELS="1",
               MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    cmd = ["mpirun", "-np", str(CASES[case][0]), "--bind-to", "none",
           sys.executable, "-B", str(BENCH / "pin.py"), str(binary)]
    meta = dict(inputs=inputs(directory), binary=digest(binary), cmd=cmd, env=env)
    with (directory / "run.log").open("xb") as log:
        start = time.perf_counter()
        meta["exit"] = subprocess.run(cmd, cwd=directory, env={**os.environ, **env},
                                      stdout=log, stderr=subprocess.STDOUT).returncode
        meta["wall_s"] = time.perf_counter() - start
    (directory / "meta.json").write_text(json.dumps(meta, indent=2))
    require(meta["exit"] == 0, directory, "mpirun failed, see run.log")


def observables(state, case, label):
    require("#SCF IS CONVERGED#" in state and "!FINAL_ETOT_IS" in state, label, "SCF failed")
    steps = state.count("#ELEC ITER#")
    energy = float(re.findall(r"!FINAL_ETOT_IS\s+(\S+)", state)[-1])
    table = state.split("#TOTAL-FORCE (eV/Angstrom)#")[-1]
    rows = [s.split() for s in table.splitlines() if re.match(r"^\s*(Ge|Si)\d+\s", s)]
    atoms = [f"{symbol}{i+1}" for symbol, n in zip(("Ge", "Si"), CASES[case][1:]) for i in range(n)]
    require([row[0] for row in rows] == atoms, label, "missing or reordered atoms")
    forces = [float(v) for row in rows for v in row[1:4]]
    require(steps and len(forces) == 3 * len(atoms) and all(map(math.isfinite, [energy] + forces)),
            label, "invalid results")
    return steps, energy, forces


def rank_times(state, label, rank, steps):
    # The two outer calls include matrix conversion and field exchange.
    # Nested Gint timers must not be added a second time.
    row = dict(run=label, rank=rank)
    table = state.split("TIME STATISTICS")[-1]

    def seconds(owner, name, optional=False):
        hits = re.findall(rf"^\s*{owner}\s+{name}\s+(\S+)\s+(\d+)\s", table, re.M)
        if optional and not hits:  # No k pools, or below the log's 1% cutoff.
            return ""
        require(len(hits) == 1 and int(hits[0][1]) == steps, label, f"missing or invalid {name} on rank {rank}")
        value = float(hits[0][0])
        require(math.isfinite(value) and value >= 0, label, f"invalid {name}")
        return value

    row["contributeHR"] = seconds("Veff", "contributeHR")
    row["dm2rho"] = seconds("LCAO_domain", "dm2rho")
    row["grid_s"] = round(row["contributeHR"] + row["dm2rho"], 2)
    # The parallel solver encloses H/S distribution. Subtract on the same
    # rank. Barriers outside the distribution timer remain in k_rest_s.
    row["solve"] = seconds("HSolverLCAO", "solve", optional=True)
    row["parakSolve"] = seconds("HSolverLCAO", "parakSolve", optional=True)
    row["distribute_hsk"] = seconds("Parallel_K2D", "distribute_hsk", optional=True)
    row["k_rest_s"] = ""
    if row["parakSolve"] != "" and row["distribute_hsk"] != "":
        require(row["parakSolve"] >= row["distribute_hsk"], label, "inconsistent nested timers")
        row["k_rest_s"] = round(row["parakSolve"] - row["distribute_hsk"], 2)
    return row


def routing(log, mode, ranks, steps, label, tables):
    if ranks == 4:
        diag = re.findall(r"CPU_DIAG rank=(\d+) kpar=2 pool=(\d+) local_k=1", log)
        require(sorted(diag) == [(str(i), str(i // 2)) for i in range(4)], label, "k pools")
    require(log.count("CPU_GRID panels=on") == ranks
            and all(log.count("CPU_GRID_CALL " + task + "=panels") == ranks * steps
                    for task in ("density", "potential")), label, "local kernel fallback")
    if mode == "off":
        require(log.count("CPU_GRID balance=off reason=fixed_by_user") == ranks
                and not any(records(log, k) for k in ("CPU_GRID_BOX", "CPU_GRID_COST",
                                                       "CPU_GRID_COLUMNS", "CPU_GRID_EXCHANGE")),
                label, "partition override failed")
        layout = "native"
    else:
        plans, boxes = grid_tables(log, ranks, label)
        require(plans, label, "no candidates evaluated")
        tables[0].extend(plans)
        tables[1].extend(boxes)
        layout = boxes[0]["layout"]
        if layout != "native":
            require(all(int(b["fields"]) == steps + 1 and int(b["densities"]) == steps for b in boxes),
                    label, "incomplete exchanges")
    mapped = ranks if layout != "native" else 0
    require(log.count("CPU_GRID_FORCE mapped=1") == mapped, label, "force ownership")
    return layout


def read(root, case, rep, mode, tables, timers):
    label = f"{case}/r{rep}/{mode}"
    directory = root / label
    meta = json.loads((directory / "meta.json").read_text())
    env = meta["env"].copy()
    require(meta["exit"] == 0 and meta["inputs"] == inputs(directory) and env["ABACUS_CPU_SCF"] == "on"
            and env.pop("ABACUS_CPU_GRID_BALANCE") == mode and 0 < meta["wall_s"] < math.inf,
            label, "unexpected input or mode")
    log = (directory / "run.log").read_text(errors="replace")
    ranks = CASES[case][0]
    pins = sorted(re.findall(r"PIN rank=(\d+) cpu=(\d+),(\d+)", log))
    require([int(r) for r, _, _ in pins] == list(range(ranks))
            and len({cpu for _, a, b in pins for cpu in (a, b)}) == 2 * ranks, label, "CPU affinity")
    states = [(directory / f"OUT.cpu/running_scf_{r + 1}.log").read_text(errors="replace")
              for r in range(ranks)]
    steps, energy, forces = observables(states[0], case, label)
    times = [rank_times(state, label, i, steps) for i, state in enumerate(states)]
    timers.extend(times)
    layout = routing(log, mode, ranks, steps, label, tables)
    same = (meta["binary"], meta["inputs"], meta["cmd"], env, pins, steps)
    row = dict(case=case, pair=rep, mode=mode, layout=layout, iterations=steps, energy_eV=energy,
               grid_s=max(t["grid_s"] for t in times), wall_s=meta["wall_s"])
    return row, same, forces, density(directory)


def charge_error(reference, current, label):
    require(reference[0] == current[0], label, "lattice or G order changed")
    peak = 0.0
    for (x, y), (u, v) in zip(struct.iter_unpack("<dd", reference[1]), struct.iter_unpack("<dd", current[1])):
        err = math.hypot(x - u, y - v)
        require(math.isfinite(err), label, "invalid charge")
        peak = max(peak, err)
    return peak


def report(root, cases, verify_only):
    tables, timers, rows = ([], []), [], []
    for case in cases:
        reference = None
        for rep in (1, 2):
            fixed, auto = [read(root, case, rep, mode, tables, timers) for mode in ("off", "auto")]
            if reference is None:
                reference = fixed[1]
            require(reference == fixed[1] == auto[1], case, "binary, inputs, binding or SCF count changed")
            de = abs(fixed[0]["energy_eV"] - auto[0]["energy_eV"])
            df = max(abs(a - b) for a, b in zip(fixed[2], auto[2]))
            dr = charge_error(fixed[3], auto[3], case)
            require(de <= 1e-7 and df <= 1e-6 and dr <= 1e-8, case, f"mismatch: {de}, {df}, {dr}")
            fixed[0].update(dE="", dF="", dRhoG="")
            auto[0].update(dE=de, dF=df, dRhoG=dr)
            rows.extend([fixed[0], auto[0]])
        decisions = [r["layout"] for r in rows if r["case"] == case and r["mode"] == "auto"]
        print(f"{case} auto layouts: {', '.join(decisions)}")
        for key in ("grid_s", "wall_s"):
            a, b = [mean(r[key] for r in rows if r["case"] == case and r["mode"] == m)
                    for m in ("off", "auto")]
            print(f"{case} {key} off {a:.4f} auto {b:.4f} saved {100 * (a-b)/a:.2f}%")
    if verify_only:
        return
    for name, data in (("runs", rows), ("timers", timers)):
        with (root / (name + ".csv")).open("x", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=list(data[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    save_tables(root, tables)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--case", choices=CASES, help="default: both")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--binary", type=Path, help="run in a fresh output directory")
    group.add_argument("--report-only", action="store_true", help="check raw logs without running SCF")
    args = parser.parse_args()
    cases = [args.case] if args.case else list(CASES)
    if args.binary:
        args.directory.mkdir(parents=True)
        for case in cases:
            for rep, order in enumerate(ORDERS, 1):
                for mode in order:
                    launch(args.directory / case / f"r{rep}" / mode, case, mode, args.binary.resolve(strict=True))
    report(args.directory, cases, args.report_only)
