"""Verify SCF results and kernel selection before comparing paired wall times."""
import csv
import json
import math
import re
from statistics import mean
import struct

CASES = ("si32", "sheet32")
MODES = ("base", "off", "boxes", "local", "on")


def require(condition, where, what):
    if not condition:
        raise ValueError(f"{where}: {what}")


def records(log, key):
    return [dict(re.findall(r"(\w+)=(\S+)", line))
            for line in log.splitlines() if key + " " in line]


def grid_tables(log, ranks, label):
    """One SCF grid per log. Report the plan separately from executed work."""
    plans = records(log, "CPU_GRID_COST")
    boxes = sorted(records(log, "CPU_GRID_BOX"), key=lambda row: int(row["rank"]))
    exchange = sorted(records(log, "CPU_GRID_EXCHANGE"), key=lambda row: int(row["rank"]))
    owners = records(log, "CPU_GRID_COLUMNS")
    require(ranks > 0 and [int(b["rank"]) for b in boxes] == list(range(ranks)),
            label, "need one complete SCF partition report on every rank")
    require(len({b["step"] for b in boxes + exchange + plans}) == 1, label, "multiple grid generations")
    require(all(b["failed"] == "0" and b["active"] == boxes[0]["active"] for b in boxes),
            label, "inconsistent decisions or failed grid checks")
    require(boxes[0]["active"] in ("0", "1"), label, "invalid active flag")
    moved = boxes[0]["active"] == "1"
    modern = all("layout" in b for b in boxes)
    require(modern or not any("layout" in b for b in boxes), label, "incomplete layout metadata")
    layout = ("columns" if owners else "rectangle") if moved else "native"
    require(all(b.get("layout", layout) == layout for b in boxes), label, "inconsistent layouts")
    require(sorted(int(c["rank"]) for c in owners) == (list(range(ranks)) if layout == "columns" else []),
            label, "column ranks")
    require([int(e["rank"]) for e in exchange] == (list(range(ranks)) if moved else []),
            label, "missing or unexpected exchange records")
    for key in ("hits", "images", "work"):
        require(sum(int(b["old_" + key]) for b in boxes) == sum(int(b["new_" + key]) for b in boxes),
                label, "inconsistent support for " + key)
    if plans:
        chosen = [p for p in plans if p["layout"] == layout]
        numeric = ("arithmetic", "dispatch", "matrix", "exchange", "streaming", "peak_elements", "elements", "wire")
        require(modern and len(chosen) == 1 and len({p["layout"] for p in plans}) == len(plans)
                and all(math.isfinite(float(p[k])) and float(p[k]) >= 0 for k in numeric for p in plans)
                and (not moved or float(chosen[0]["delta"]) < 0)
                and any(p["layout"] == "native" and float(p["delta"]) == 0 for p in plans)
                and all(math.isfinite(float(p["delta"])) for p in plans)
                and math.isclose(float(chosen[0]["delta"]), min(float(p["delta"]) for p in plans), rel_tol=1e-8),
                label, "candidate and final layout disagree")
        # A field's send volume is the density's receive volume. The plan
        # sums both endpoints; bytes_each is one sender's outgoing field.
        require(4 * int(chosen[0]["wire"]) == sum(int(e["bytes_each"]) for e in exchange),
                label, "planned and actual exchange sizes disagree")
    elif moved and "layout" in boxes[0]:
        raise ValueError(f"{label}: missing candidate scores")
    cuts = {c["rank"]: c for c in owners}
    for plan in plans:
        plan.update(run=label, chosen=int(plan["layout"] == layout))
    for i, box in enumerate(boxes):
        cut = cuts.get(box["rank"], {})
        box.update(run=label, layout=layout, first=cut.get("first", ""), past=cut.get("past", ""))
        if moved:
            e = exchange[i]
            require(all(math.isfinite(float(e[k])) and float(e[k]) >= 0 for k in ("copy_s", "message_s"))
                    and all(int(e[k]) >= 0 for k in ("fields", "densities", "bytes_each", "skipped_bytes")),
                    label, "invalid exchange counter")
            box.update(e)
    return plans, boxes


def save_tables(directory, tables):
    for name, rows in zip(("partition-costs.csv", "partition-ranks.csv"), tables):
        if rows:
            with (directory / name).open("x", newline="") as out:
                keys = list(dict.fromkeys(key for row in rows for key in row))
                writer = csv.DictWriter(out, fieldnames=["run"] + [k for k in keys if k != "run"], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


def check_owners(state, directory, case, boxes, columns, costs):
    """Require a cost-winning partition with complete, disjoint ownership."""
    by_rank = sorted(boxes, key=lambda item: int(item["rank"]))
    if not costs:
        require(bool(columns) == (case == "si32"), directory, "unexpected legacy route")

    def dims(label):
        match = re.search(re.escape(label) + r"\s*=\s*\[\s*(\d+),\s*(\d+),\s*(\d+)\s*\]", state)
        require(match is not None, directory, "missing " + label)
        return tuple(map(int, match.groups()))

    nx, ny, nz = dims("FFT (big) grid for charge/potential")
    bz = dims("Division for big FFT grid")[2]
    ntotal = nx * ny * nz
    require(sum(int(b["old_hits"]) for b in boxes) <= ntotal, directory, "grid size")
    if case == "si32":
        require(sum(int(b["old_hits"]) for b in boxes) == ntotal, directory, "bulk mesh coverage")
    if columns:
        # Storage may overlap on a boundary plane. Ownership cannot.
        require([int(c["rank"]) for c in columns] == list(range(4)), directory, "column owners")
        begin = 0
        for cut, box in zip(columns, by_rank):
            end = int(cut["past"])
            live = int(box["new_hits"])
            capacity = (end - begin) * ny
            require(int(cut["first"]) == begin and end > begin
                    and int(box["grid_begin"]) == begin // nx * bz
                    and int(box["grid_end"]) == ((end - 1) // nx + 1) * bz
                    and int(box["x_count"]) == nx and int(box["y_count"]) == ny
                    and int(box["x_first"]) == int(box["y_first"]) == 0
                    and 0 < live <= capacity and (case != "si32" or live == capacity),
                    directory, "missing or duplicated columns")
            begin = end
        require(begin == nx * nz, directory, "incomplete final column")
        return

    regions = []
    for box in by_rank:
        x, y, z = (int(box[k]) for k in ("x_first", "y_first", "grid_begin"))
        u = x + int(box["x_count"])
        v = y + int(box["y_count"])
        w = int(box["grid_end"])
        require(0 <= x < u <= nx and 0 <= y < v <= ny and 0 <= z < w <= nz * bz
                and z % bz == w % bz == 0 and 0 < int(box["new_hits"]) <= (u-x)*(v-y)*(w-z)//bz,
                directory, "invalid integration rectangle")
        region = ((x, u), (y, v), (z, w))
        for prior in regions:
            require(any(hi <= lo2 or hi2 <= lo for (lo, hi), (lo2, hi2) in zip(region, prior)),
                    directory, "overlapping integration rectangles")
        regions.append(region)


def check_paths(log, directory, case, mode, steps, state):
    pins = re.findall(r"PIN rank=(\d+) cpu=(\d+),(\d+)", log)
    require(sorted(int(r) for r, _, _ in pins) == list(range(4))
            and len({i for _, a, b in pins for i in (a, b)}) == 8, directory, "binding")
    if mode not in ("base", "off"):
        diag = re.findall(r"CPU_DIAG rank=(\d+) kpar=2 pool=(\d+) local_k=2", log)
        require(sorted(diag) == [(str(i), str(i // 2)) for i in range(4)], directory, "k pools")
    else:
        require("CPU_GRID" not in log, directory, "unexpected CPU grid path")

    mapped = mode in ("boxes", "on")
    boxes = []
    expected = 4 if mapped else 0
    if mapped:
        costs, boxes = grid_tables(log, 4, str(directory))
        require(all(b["active"] == "1" for b in boxes), directory, "unexpected integration partition")
        require(max(int(b["new_work"]) for b in boxes) < max(int(b["old_work"]) for b in boxes),
                directory, "no peak reduction")
        columns = [b for b in boxes if b["layout"] == "columns"]
        check_owners(state, directory, case, boxes, columns, costs)
        require(all(int(b["fields"]) == steps + 1 and int(b["densities"]) == steps for b in boxes),
                directory, "grid exchange count")
    else:
        require(not any(records(log, key) for key in ("CPU_GRID_COST", "CPU_GRID_BOX", "CPU_GRID_COLUMNS",
                                                       "CPU_GRID_EXCHANGE")), directory, "unexpected partition")
    require(log.count("CPU_GRID_FORCE mapped=1") == expected, directory, "mapped force")
    panels = log.count("CPU_GRID panels=on")
    if mode in ("local", "on"):
        # With the original FFT slabs two of the sheet ranks have no atoms.
        wanted = 2 if case == "sheet32" and not mapped else 4
    else:
        wanted = 0
    require(panels == wanted and log.count("CPU_GRID_CALL density=panels") == panels * steps
            and log.count("CPU_GRID_CALL potential=panels") == panels * steps,
            directory, "panel fallback or missing calls")
    return dict(rebalance=expected, cache=panels,
                old_peak=max((int(b["old_work"]) for b in boxes), default=0),
                new_peak=max((int(b["new_work"]) for b in boxes), default=0))


def read_run(directory, rep, case, mode):
    meta = json.loads((directory / "meta.json").read_text())
    log = (directory / "run.log").read_text(errors="replace")
    state = (directory / "OUT.cpu/running_scf.log").read_text(errors="replace")
    require(meta["exit"] == 0 and "#SCF IS CONVERGED#" in state, directory, "SCF failed")
    energy = float(re.findall(r"!FINAL_ETOT_IS\s+(\S+)", state)[-1])
    lines = state.split("#TOTAL-FORCE (eV/Angstrom)#")[-1].splitlines()
    atoms = [line.split() for line in lines if re.match(r"^\s*Si\d+\s", line)]
    require([row[0] for row in atoms] == [f"Si{i}" for i in range(1, 33)], directory, "atom order")
    forces = [float(v) for row in atoms for v in row[1:4]]
    require(len(forces) == 96 and all(map(math.isfinite, [energy] + forces)), directory, "energy/force")
    steps = state.count("#ELEC ITER#")
    timers = {}
    for line in state.split("TIME STATISTICS")[-1].split("NAME---")[0].splitlines():
        cols = line.split()
        if cols[:1] == ["total"]:
            cols.insert(0, "run")
        if len(cols) == 6 and cols[-1][0].isdigit():
            timers[cols[0] + "." + cols[1]] = (float(cols[2]), int(cols[3]))

    def seconds(key, calls=None):
        require(key in timers, directory, f"{key} missing from timing table")
        elapsed, count = timers[key]
        require(calls is None or count == calls, directory, f"{key} call count")
        return elapsed

    vl = seconds("Gint.cal_gint_vl", steps)
    rho = seconds("Gint.cal_gint_rho", steps)
    outer = seconds("Veff.contributeHR", steps) + seconds("LCAO_domain.dm2rho", steps)
    return dict(case=case, round=rep, mode=mode, iterations=steps, vl=vl, rho=rho,
                grid=round(vl + rho, 3), outer=round(outer, 3),
                force=seconds("ESolver_KS_LCAO.cal_force"), runner=seconds("ESolver_KS.runner"),
                total=seconds("run.total"), wall=meta["wall_s"], energy=energy,
                **check_paths(log, directory, case, mode, steps, state),
                inputs=meta["inputs"], binary=meta["binary_sha256"], forces=forces)


def density(directory):
    # The scalar restart consists of header, lattice, Miller indices and complex rho(G).
    data = (directory / "OUT.cpu/cpu-CHARGE-DENSITY.restart").read_bytes()
    n = struct.unpack_from("<i", data, 8)[0]
    start = 112 + 12 * n
    require(n > 0 and len(data) == start + 16 * n + 4
            and struct.unpack_from("<6i", data) == (3, 0, n, 1, 3, 9)
            and struct.unpack_from("<2i", data, 96) == (9, 3 * n)
            and struct.unpack_from("<2i", data, start - 8) == (3 * n, n)
            and struct.unpack_from("<i", data, len(data) - 4)[0] == n,
            directory, "invalid charge restart")
    return data[:start], memoryview(data)[start:-4]


def compare(out, rows):
    for case in CASES:
        group = [r for r in rows if r["case"] == case]
        require(len({r["inputs"] for r in group}) == 1, case, "input mismatch")
        require(len({r["iterations"] for r in group}) == 1, case, "different SCF counts")
        for rep in (1, 2):
            parent = out / f"r{rep}" / case
            batch = {r["mode"]: r for r in group if r["round"] == rep}
            ref = batch["base"]
            header, original = density(parent / "base")
            for mode in MODES:
                row = batch[mode]
                row["dE"] = abs(row["energy"] - ref["energy"])
                row["dF"] = max(abs(a - b) for a, b in zip(row["forces"], ref["forces"]))
                prefix, values = density(parent / mode)
                require(prefix == header, parent / mode, "lattice or G order changed")
                peak = 0.0
                for (x, y), (u, v) in zip(struct.iter_unpack("<dd", original),
                                          struct.iter_unpack("<dd", values)):
                    err = math.hypot(x - u, y - v)
                    if not math.isfinite(err):
                        raise ValueError(f"Nonfinite charge in {parent / mode}")
                    peak = max(peak, err)
                row["dRhoG"] = peak
                require(row["dE"] <= 1e-7 and row["dF"] <= 1e-6 and peak <= 1e-8,
                        parent / mode, f"numerical mismatch: {row['dE']}, {row['dF']}, {peak}")
    for row in rows:
        del row["forces"]


def summarize(out, rows):
    tables = ([], [])
    for row in rows:
        if row["mode"] in ("boxes", "on"):
            label = "r{round}/{case}/{mode}".format(**row)
            log = (out / label / "run.log").read_text(errors="replace")
            for target, part in zip(tables, grid_tables(log, 4, label)):
                target.extend(part)
    save_tables(out, tables)
    with (out / "runs.csv").open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    lines = ["# LCAO CPU benchmark", "", "Mean seconds over two passes. Wall includes mpirun.",
             "", "| Case | Mode | VL | Rho | Grid | Outer | Total | Wall | Grid vs off | Wall vs off |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for case in CASES:
        keys = ("vl", "rho", "grid", "outer", "total", "wall")
        group = [r for r in rows if r["case"] == case]
        times = {m: {k: mean(r[k] for r in group if r["mode"] == m) for k in keys} for m in MODES}
        for mode in MODES:
            cells = [case, mode] + [f"{times[mode][k]:.3f}" for k in keys]
            cells += [f"{times['off'][k] / times[mode][k]:.2f}x" for k in ("grid", "wall")]
            lines.append("| " + " | ".join(cells) + " |")
    for case in CASES:
        group = [r for r in rows if r["case"] == case]
        gains = []
        for key in ("grid", "outer", "total", "wall"):
            base = mean(r[key] for r in group if r["mode"] == "base")
            on = mean(r[key] for r in group if r["mode"] == "on")
            gains.append(f"{key} {base / on:.2f}x")
        lines += ["", f"**{case} on vs base** " + ", ".join(gains)]
    lines += ["", "Maximum absolute differences vs base " + ", ".join(
        f"{k} {max(r[k] for r in rows):.3g}" for k in ("dE", "dF", "dRhoG"))]
    text = "\n".join(lines)
    print(text)
    (out / "summary.md").write_text(text + "\n")


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description="Extract partition estimates and per-rank counters from one SCF log.")
    parser.add_argument("log", type=Path)
    parser.add_argument("--ranks", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    extracted = grid_tables(args.log.read_text(errors="replace"), args.ranks, args.log.name)
    args.out.mkdir(parents=True)
    save_tables(args.out, extracted)
