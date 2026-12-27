"""Compare two ScaLAPACK builds on the same 3D SiGe input. Run in balanced order."""
import argparse
import csv
from pathlib import Path
from statistics import mean

from run import charge_error, launch, read, require


def compare(root):
    rows = []
    expected = None
    builds = {}
    for pair in (1, 2):
        for version in ("old", "new"):
            timers = []
            row, controls, forces, rho = read(root / version, "doped", pair, "auto", ([], []), timers)
            binary, inputs, cmd, env, pins, steps = controls
            require(binary == builds.setdefault(version, binary), root, "binary changed between runs")
            identity = (inputs, cmd[:-1], env, pins, steps, row["layout"])
            if expected is None:
                expected = identity
            require(identity == expected, root, "input, placement, grid layout or SCF count changed")
            if version == "old":
                reference = row["energy_eV"], forces, rho
            de = abs(row["energy_eV"] - reference[0])
            df = max(abs(x - y) for x, y in zip(forces, reference[1]))
            dr = charge_error(rho, reference[2], version)
            require(de <= 1e-7 and df <= 1e-6 and dr <= 1e-8, version, f"mismatch: {de}, {df}, {dr}")
            times = [item["k_rest_s"] for item in timers]
            row.update(version=version, dE=de, dF=df, dRhoG=dr,
                       k_rest_s=mean(times) if "" not in times else "")
            rows.append(row)
    require(builds["old"] != builds["new"], root, "expected two different builds")
    before, after = [mean(r["wall_s"] for r in rows if r["version"] == v) for v in ("old", "new")]
    print(f"Wall: {before:.4f} s -> {after:.4f} s, {before/after:.3f}x, saved {100*(1-after/before):.2f}%")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--binaries", type=Path, nargs=2, metavar=("OLD", "NEW"))
    mode.add_argument("--report-only", action="store_true", help="validate existing run directories")
    args = parser.parse_args()
    if args.binaries:
        old, new = [path.resolve(strict=True) for path in args.binaries]
        require(old != new, args.directory, "use distinct executables")
        args.directory.mkdir(parents=True)
        for pair, sequence in enumerate((("old", "new"), ("new", "old")), 1):
            for version in sequence:
                output = args.directory / version / "doped" / f"r{pair}" / "auto"
                launch(output, "doped", "auto", old if version == "old" else new)
    rows = compare(args.directory)
    if args.binaries:
        with (args.directory / "solver.csv").open("x", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
