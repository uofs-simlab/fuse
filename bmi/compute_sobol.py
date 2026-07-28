#!/usr/bin/env python3
"""First-order + total Sobol' indices for the FUSE 2048-run Saltelli batch."""
import glob, os, sys
import numpy as np, xarray as xr
from SALib.sample import sobol as sobol_sample
from SALib.analyze import sobol as sobol_analyze

CONSTRAINTS = os.path.expanduser('~/fuse_grid_test/fuse_grid/settings/fuse_zConstraints_snow.txt')
PARAMSETS   = os.path.expanduser('~/fuse_grid_test/paramsets')
OUTPUTS     = os.path.expanduser('~/fuse_grid_test/fuse_grid/output')
N_BASE, SEED = 64, 20260724

names, lo, hi = [], [], []
for line in open(CONSTRAINTS):
    t = line.split(chr(33))[0].split()
    if len(t) >= 16 and t[0] in ('T', 'F'):
        if t[0] == 'T':
            names.append(t[-3]); lo.append(float(t[3])); hi.append(float(t[4]))
problem = {'num_vars': len(names), 'names': names, 'bounds': list(map(list, zip(lo, hi)))}
print(f"fitted parameters: {problem['num_vars']}")

X = sobol_sample.sample(problem, N_BASE, calc_second_order=False, seed=SEED)
print(f"regenerated sample matrix: {X.shape}")

pfiles = sorted(glob.glob(f'{PARAMSETS}/paramset_*.nc'))
assert len(pfiles) == X.shape[0], f"{len(pfiles)} paramset files vs {X.shape[0]} rows"
Xf = np.empty_like(X)
for i, f in enumerate(pfiles):
    with xr.open_dataset(f) as ds:
        Xf[i] = [float(np.squeeze(ds[n].values)) for n in names]
err = np.nanmax(np.abs(X - Xf))
print(f"CONSISTENCY CHECK max|regenerated - on-disk| = {err:.3e}")
if err > 1e-4:
    sys.exit("MISMATCH: sample ordering/bounds differ -- do not trust indices")

Y = np.empty(len(pfiles))
for i, f in enumerate(pfiles):
    tag = os.path.basename(f)[:-3]
    o = f'{OUTPUTS}/cesm1-cam5_902_{tag}_runs_bmi.nc'
    with xr.open_dataset(o) as ds:
        q = ds['q_routed'].values.astype(float)
    q[q < -9000] = np.nan
    Y[i] = np.nanmean(q)
print(f"Y: min={np.nanmin(Y):.4f} max={np.nanmax(Y):.4f} mean={np.nanmean(Y):.4f} NaN={int(np.isnan(Y).sum())}")

Si = sobol_analyze.analyze(problem, Y, calc_second_order=False, print_to_console=False)
order = np.argsort(Si['ST'])[::-1]
print(f"\n{'parameter':<12}{'S1':>9}{'S1_conf':>9}{'ST':>9}{'ST_conf':>9}")
for k in order:
    print(f"{names[k]:<12}{Si['S1'][k]:9.4f}{Si['S1_conf'][k]:9.4f}{Si['ST'][k]:9.4f}{Si['ST_conf'][k]:9.4f}")
out = os.path.expanduser('~/fuse_grid_test/sobol_indices_N64.csv')
with open(out, 'w') as fh:
    fh.write('parameter,S1,S1_conf,ST,ST_conf\n')
    for k in range(len(names)):
        fh.write(f"{names[k]},{Si['S1'][k]},{Si['S1_conf'][k]},{Si['ST'][k]},{Si['ST_conf'][k]}\n")
print(f"\nsaved {out}")
