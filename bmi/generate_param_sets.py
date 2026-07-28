import re
import numpy as np
import netCDF4 as nc
from SALib.sample import sobol as sobol_sample

CONSTRAINTS_FILE = '/home/mandana/fuse_grid_test/fuse_grid/settings/fuse_zConstraints_snow.txt'
OUTPUT_DIR = '/home/mandana/fuse_grid_test/paramsets/'
N_BASE_SAMPLES = 64  # Saltelli sampling -> N*(2D+2) total runs; start small to test

# --- Parse the constraints file ---
params = []  # list of dicts: name, fit(bool), default, lower, upper
with open(CONSTRAINTS_FILE) as f:
    for line in f:
        if line.startswith('*') or line.startswith('!'):
            continue
        parts = line.split()
        if len(parts) < 15:
            continue
        fit_flag = parts[0] == 'T'
        default  = float(parts[2])
        lower    = float(parts[3])
        upper    = float(parts[4])
        name     = parts[13]
        params.append({'name': name, 'fit': fit_flag, 'default': default,
                        'lower': lower, 'upper': upper})

fit_params = [p for p in params if p['fit']]
print(f"Total parameters: {len(params)}  |  Fitted (varied): {len(fit_params)}")

# --- Generate Saltelli samples over just the fitted parameters ---
problem = {
    'num_vars': len(fit_params),
    'names': [p['name'] for p in fit_params],
    'bounds': [[p['lower'], p['upper']] for p in fit_params]
}
samples = sobol_sample.sample(problem, N_BASE_SAMPLES, calc_second_order=False, seed=20260724)
print(f"Generated {samples.shape[0]} parameter sets")

# --- Write one NetCDF file per parameter set ---
filenames = []
for i, sample in enumerate(samples):
    fname = f"paramset_{i:05d}.nc"
    fpath = OUTPUT_DIR + fname
    ds = nc.Dataset(fpath, 'w', format='NETCDF3_CLASSIC')
    ds.createDimension('par', 1)
    fit_values = dict(zip(problem['names'], sample))
    for p in params:
        var = ds.createVariable(p['name'], 'f8', ('par',))
        var[:] = fit_values[p['name']] if p['fit'] else p['default']
    ds.close()
    filenames.append(fname)

# --- Write the file list FUSE's run_pre mode expects ---
with open(OUTPUT_DIR + 'file_para_list.txt', 'w') as f:
    for fname in filenames:
        f.write(fname + '\n')

print(f"Wrote {len(filenames)} parameter files and file_para_list.txt to {OUTPUT_DIR}")
