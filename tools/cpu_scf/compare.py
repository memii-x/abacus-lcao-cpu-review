"""Compare independently launched SCF jobs on the same input and count actual kernel hits."""
from pathlib import Path
import re
import sys
import math

root = Path(sys.argv[1])


def read(case):
    log = (case / "run.log").read_text(errors="replace")
    md = (case / "OUT.cpu/running_scf.log").read_text(errors="replace")
    if "#SCF IS CONVERGED#" not in md:
        raise ValueError(f"unconverged {case}")
    energy = float(re.findall(r"!FINAL_ETOT_IS\s+(\S+)", md)[-1])
    section = md.split("#TOTAL-FORCE (eV/Angstrom)#")[-1].splitlines()
    force = [float(x) for row in section if re.match(r"^\s*(Si|C|O)[12]\s+", row)
             for x in row.split()[1:4]]
    if len(force) != 6 or not all(map(math.isfinite, [energy] + force)):
        raise ValueError(f"bad output {case}")
    return energy, force, log


def require(log, pattern, mode):
    if not re.search(pattern, log):
        raise ValueError(f"{mode} missing {pattern}")


if __name__ == "__main__":
    for name in ["si", "slab"]:
        base = root / ("base" if (root / "base").exists() else "off") / name
        energy, force, _ = read(base)
        for mode in ["off", "local", "boxes", "on"]:
            here = root / mode / name
            if (here / "inputs.sha256").read_bytes() != (base / "inputs.sha256").read_bytes():
                raise ValueError(f"input mismatch in {here}")
            e, f, log = read(here)
            de = abs(e - energy)
            df = max(abs(x-y) for x, y in zip(f, force))
            print(f"{name:6s} {mode:6s} E={e:.12f} delta_e={de:.3g} delta_f={df:.3g}", flush=True)
            if de > 1e-7 or df > 1e-6:
                raise ValueError(f"numerical regression in {here}")
            if mode == "off" and "CPU_GRID" in log:
                raise ValueError("unexpected grid override")
            if mode != "off" and name == "si":
                for pool in (0, 1):
                    require(log, f"CPU_DIAG rank=[0-3] kpar=2 pool={pool} local_k=4", mode)
            if mode in ("on", "local"):
                for op in ("potential", "density"):
                    require(log, f"CPU_GRID_CALL {op}=panels", mode)
            if mode in ("boxes", "on") and name == "slab":
                ranks = set(re.findall(r"CPU_GRID_BOX step=\d+ rank=(\d+) active=1", log))
                if ranks != set("0123"):
                    raise ValueError(f"incomplete box activation {ranks}")
                require(log, r"CPU_GRID_FORCE mapped=1", mode)
                require(log, r"CPU_GRID_EXCHANGE .*fields=[1-9]\d* densities=[1-9]", mode)
    print("PASS")
