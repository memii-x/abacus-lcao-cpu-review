"""Validate the native LCAO k pools and integration owners together."""
from itertools import zip_longest
import math
from pathlib import Path
import re
import sys

from compare import read, require

root = Path(sys.argv[1])
original = (root / 'off/slab/INPUT').read_text()
for name in ('cross', 'matrix'):
    ref = root / 'extra/base' / name
    opt = root / 'extra/on' / name
    if (ref / 'inputs.sha256').read_bytes() != (opt / 'inputs.sha256').read_bytes():
        raise ValueError('different inputs')
    if name == 'cross' and (ref / 'INPUT').read_text() != original.replace('kpar 1\n', 'kpar 2\n'):
        raise ValueError('only kpar may change')
    e0, f0, _ = read(ref)
    e, f, log = read(opt)
    de = abs(e-e0)
    df = max(abs(x-y) for x, y in zip(f, f0))
    print(f'{name} E={e:.12f} delta_e={de:.3g} delta_f={df:.3g}')
    if de > 1e-7 or df > 1e-6:
        raise ValueError('energy or force mismatch')
    for pool in (0, 1):
        require(log, f'CPU_DIAG rank=[0-3] kpar=2 pool={pool} local_k=1', name)
    for rank in range(4):
        require(log, f'CPU_GRID_BOX step=0 rank={rank} active=1', name)
        require(log, rf'CPU_GRID_EXCHANGE step=0 rank={rank} fields=[1-9]\d* densities=[1-9]', name)
    require(log, 'CPU_GRID_FORCE mapped=1', name)
    require(log, 'CPU_GRID_CALL density=panels', name)
    require(log, 'CPU_GRID_CALL potential=panels', name)
    require(log, 'CPU_PROJECTORS matrix_centers=2', name)
    require(log, 'CPU_PROJECTORS force_centers=2', name)
    require(log, 'CPU_TWO_CENTER angular=sparse', name)
    print('FFT line execution:', 'CPU_FFT executing=lines' in log)

require(log, r'CPU_POSITION radial_tasks=[1-9]', name)
# All non-numeric tokens and integer-valued CSR indices must match exactly.
# Compare charge values after checking the cell, atom list and mesh.
for file in ['chg.cube', 'hrs1_nao.csr', 'sr_nao.csr', 'rr_nao.txt']:
    peak = 0.
    count = 0
    with (ref / 'OUT.cpu' / file).open() as left, (opt / 'OUT.cpu' / file).open() as right:
        for i, (a, b) in enumerate(zip_longest(left, right), 1):
            if a is None or b is None or len(a.split()) != len(b.split()):
                raise ValueError(f'{file} layout differs on line {i}')
            for u, v in zip(a.split(), b.split()):
                try:
                    x, y = float(u), float(v)
                except ValueError:
                    if u != v:
                        raise ValueError(f'{file} text differs on line {i}')
                    continue
                if not (math.isfinite(x) and math.isfinite(y)):
                    raise ValueError(f'{file} nonfinite')
                if file == 'chg.cube' and i <= 8:
                    if i != 2 and x != y:
                        raise ValueError('cell or grid mismatch')
                    continue
                peak = max(peak, abs(x-y))
                count += 1
    print(f'{file} numeric_tokens={count} max_abs={peak:.4g}')
    if count == 0 or peak > 1.e-7:
        raise ValueError(f'{file} outside tolerance')
print('PASS extended checks')
