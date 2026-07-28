#!/usr/bin/env python3
"""Multi-metric Sobol' analysis of the FUSE ensemble.  Usage: qoi_sobol.py [spinup_days]"""
import glob, os, sys
import numpy as np, xarray as xr
from SALib.sample import sobol as sobol_sample
from SALib.analyze import sobol as sobol_analyze
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

SPINUP = int(sys.argv[1]) if len(sys.argv) > 1 else 0
CONSTRAINTS = os.path.expanduser('~/fuse_grid_test/fuse_grid/settings/fuse_zConstraints_snow.txt')
PARAMSETS   = os.path.expanduser('~/fuse_grid_test/paramsets')
OUTPUTS     = os.path.expanduser('~/fuse_grid_test/fuse_grid/output')
FIGDIR      = os.path.expanduser('~/fuse_grid_test/figures')
QOI_CACHE   = os.path.expanduser(f'~/fuse_grid_test/qoi_table_sp{SPINUP}.csv')
IDX_OUT     = os.path.expanduser(f'~/fuse_grid_test/sobol_all_qois_sp{SPINUP}.csv')
N_BASE, SEED = 64, 20260724

QOIS = ['mean_annual', 'peak_flow', 'q10_low_flow', 'cv', 'centroid_day']
QOI_LABEL = {'mean_annual': 'mean flow', 'peak_flow': 'peak flow',
             'q10_low_flow': 'low flow (Q10)', 'cv': 'variability (CV)',
             'centroid_day': 'hydrograph centroid'}
os.makedirs(FIGDIR, exist_ok=True)
print(f"spin-up excluded: {SPINUP} days")

names, lo, hi = [], [], []
for line in open(CONSTRAINTS):
    t = line.split(chr(33))[0].split()
    if len(t) >= 16 and t[0] == 'T':
        names.append(t[-3]); lo.append(float(t[3])); hi.append(float(t[4]))
problem = {'num_vars': len(names), 'names': names, 'bounds': list(map(list, zip(lo, hi)))}

X = sobol_sample.sample(problem, N_BASE, calc_second_order=False, seed=SEED)
pfiles = sorted(glob.glob(f'{PARAMSETS}/paramset_*.nc'))
Xf = np.empty_like(X)
for i, f in enumerate(pfiles):
    with xr.open_dataset(f) as ds:
        Xf[i] = [float(np.squeeze(ds[n].values)) for n in names]
err = np.nanmax(np.abs(X - Xf))
print(f"consistency check max|regenerated - on-disk| = {err:.3e}")
if err > 1e-4: sys.exit("MISMATCH -- aborting")

if os.path.exists(QOI_CACHE):
    tab = np.genfromtxt(QOI_CACHE, delimiter=',', names=True)
    Y = {q: np.asarray(tab[q], dtype=float) for q in QOIS}
    print(f"loaded cache {QOI_CACHE}")
else:
    print(f"extracting QoIs from {len(pfiles)} outputs ...")
    Y = {q: np.empty(len(pfiles)) for q in QOIS}
    for i, f in enumerate(pfiles):
        tag = os.path.basename(f)[:-3]
        with xr.open_dataset(f'{OUTPUTS}/cesm1-cam5_902_{tag}_runs_bmi.nc') as ds:
            q = np.squeeze(ds['q_routed'].values.astype(float))
        q[q < -9000] = np.nan
        series = np.nanmean(q, axis=(1, 2))[SPINUP:]
        days = np.arange(1, series.size + 1)
        Y['mean_annual'][i]  = np.nanmean(series)
        Y['peak_flow'][i]    = np.nanmax(series)
        Y['q10_low_flow'][i] = np.nanpercentile(series, 10)
        Y['cv'][i]           = np.nanstd(series) / np.nanmean(series)
        Y['centroid_day'][i] = np.nansum(days * series) / np.nansum(series) + SPINUP
        if i % 512 == 0: print(f"  {i}/{len(pfiles)}")
    with open(QOI_CACHE, 'w') as fh:
        fh.write(','.join(QOIS) + '\n')
        for i in range(len(pfiles)):
            fh.write(','.join(f"{Y[q][i]:.6f}" for q in QOIS) + '\n')

print("\nQoI summary:")
for q in QOIS:
    v = Y[q]
    print(f"  {QOI_LABEL[q]:<22} min={np.nanmin(v):9.3f} med={np.nanmedian(v):9.3f} "
          f"max={np.nanmax(v):9.3f} var={np.nanvar(v):.4g}")

S1 = np.zeros((len(names), len(QOIS))); ST = np.zeros_like(S1)
S1c = np.zeros_like(S1); STc = np.zeros_like(S1)
usable = []
for j, qn in enumerate(QOIS):
    if np.nanvar(Y[qn]) < 1e-12:
        print(f"\n{QOI_LABEL[qn]}: variance ~ 0, skipped"); continue
    Si = sobol_analyze.analyze(problem, Y[qn], calc_second_order=False, print_to_console=False)
    S1[:, j], ST[:, j], S1c[:, j], STc[:, j] = Si['S1'], Si['ST'], Si['S1_conf'], Si['ST_conf']
    usable.append(j)
    print(f"\n{QOI_LABEL[qn]}  (top 5 by ST)")
    for k in np.argsort(Si['ST'])[::-1][:5]:
        print(f"   {names[k]:<12} S1={Si['S1'][k]:+.3f}  ST={Si['ST'][k]:.3f} +- {Si['ST_conf'][k]:.3f}")

with open(IDX_OUT, 'w') as fh:
    fh.write('qoi,parameter,S1,S1_conf,ST,ST_conf\n')
    for j, qn in enumerate(QOIS):
        for k, p in enumerate(names):
            fh.write(f"{qn},{p},{S1[k,j]},{S1c[k,j]},{ST[k,j]},{STc[k,j]}\n")
print(f"\nsaved {IDX_OUT}")

keep = np.where(ST.max(axis=1) > 0.02)[0]
keep = keep[np.argsort(ST[keep].max(axis=1))]
M = ST[keep]
fig, ax = plt.subplots(figsize=(8.2, 0.34*len(keep) + 2.6))
im = ax.imshow(M, aspect='auto', cmap='YlOrRd', vmin=0.0, vmax=min(1.0, M.max()))
ax.set_xticks(range(len(QOIS)))
ax.set_xticklabels([QOI_LABEL[q] for q in QOIS], rotation=30, ha='right', fontsize=9)
ax.set_yticks(range(len(keep)))
ax.set_yticklabels([names[k] for k in keep], fontsize=8.5, family='monospace')
for a in range(M.shape[0]):
    for b in range(M.shape[1]):
        if M[a, b] >= 0.01:
            ax.text(b, a, f"{M[a,b]:.2f}", ha='center', va='center', fontsize=7.5,
                    color='white' if M[a, b] > 0.55*M.max() else '0.15')
fig.colorbar(im, ax=ax, shrink=0.85).set_label(r"Total-order index $S_T$", fontsize=9)
ax.set_title(f"Parameter influence by quantity of interest\n"
             f"FUSE, 2048-member ensemble, {SPINUP}-day spin-up excluded", fontsize=11)
fig.tight_layout()
fig.savefig(f'{FIGDIR}/sobol_qoi_heatmap_sp{SPINUP}.png', dpi=300)
fig.savefig(f'{FIGDIR}/sobol_qoi_heatmap_sp{SPINUP}.pdf')
print(f"wrote {FIGDIR}/sobol_qoi_heatmap_sp{SPINUP}.png")
