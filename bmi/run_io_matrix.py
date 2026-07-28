#!/usr/bin/env python3
"""
I/O isolation experiment for the FUSE ensemble.

Crosses three output levels with a set of worker counts, for two
orchestration systems, repeated and run in randomized order so that
machine drift (thermal or otherwise) is not aligned with any one
configuration.

Output levels
-------------
none    BMI wrapper writes no time-series output at all
q       streamflow only            (file manager Q_ONLY = TRUE)
full    all 71 output variables    (file manager Q_ONLY = FALSE)

Systems
-------
python  multiprocessing pool, one task dispatched at a time
miaow   MIAOW job actor, single_task_subprocess mode

Usage
-----
  python3 run_io_matrix.py --ntasks 32 --reps 3 --workers 1 2 4 6
  python3 run_io_matrix.py --ntasks 32 --reps 1 --workers 1 4 --systems python

Results are appended to io_matrix_results.csv in the working directory.
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import random
import re
import shutil
import statistics as st
import subprocess
import time

HOME    = os.path.expanduser("~")
GRID    = f"{HOME}/fuse_grid_test/fuse_grid"
PARAMS  = f"{HOME}/fuse_grid_test/paramsets"
ROOT    = f"{HOME}/fuse_grid_test/io_tasks"
EXE     = f"{HOME}/fuse-chearth/bmi/build_bmi/test_fuse_bmi.exe"
MIAOW   = f"{HOME}/miaow-framework/examples/06_fuse_bmi"
CFGDIR  = f"{MIAOW}/data/configs"
DOM     = "cesm1-cam5"
RESULTS = "io_matrix_results.csv"


def build_tasks(ntasks, level):
    """Create isolated task dirs configured for the given output level."""
    if os.path.isdir(ROOT):
        shutil.rmtree(ROOT)
    os.makedirs(ROOT)
    for f in os.listdir(CFGDIR):
        if f.endswith(".txt"):
            os.remove(os.path.join(CFGDIR, f))

    q_only = "'FALSE'" if level == "full" else "'TRUE'"
    out_line = "nooutput" if level == "none" else "output"

    for i in range(ntasks):
        tdir = f"{ROOT}/task_{i:05d}"
        out = f"{tdir}/output"
        os.makedirs(out)
        shutil.copytree(f"{GRID}/settings", f"{tdir}/settings")

        lines = open(f"{GRID}/fm_grid.txt").readlines()
        for k, l in enumerate(lines):
            if "SETNGS_PATH" in l:
                lines[k] = f"'{tdir}/settings/'   ! SETNGS_PATH\n"
            elif "OUTPUT_PATH" in l:
                lines[k] = f"'{out}/'   ! OUTPUT_PATH\n"
            elif "Q_ONLY" in l:
                lines[k] = f"{q_only}                           ! Q_ONLY\n"
        fm = f"{tdir}/fm_grid.txt"
        open(fm, "w").writelines(lines)

        cfg_body = f"{fm}\n{DOM}\n{PARAMS}/paramset_{i:05d}.nc\n{out_line}\n"
        open(f"{tdir}/fuse_bmi_config.txt", "w").write(cfg_body)
        open(f"{CFGDIR}/fuse_bmi_config_{i:05d}.txt", "w").write(cfg_body)


def _run_one(i):
    tdir = f"{ROOT}/task_{i:05d}"
    cfg = f"{tdir}/fuse_bmi_config.txt"
    t0 = time.perf_counter()
    p = subprocess.run([EXE, cfg], cwd=tdir,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return (time.perf_counter() - t0, p.returncode)


def run_python(ntasks, workers):
    t0 = time.perf_counter()
    if workers == 1:
        res = [_run_one(i) for i in range(ntasks)]
    else:
        with mp.Pool(workers) as pool:
            res = list(pool.imap_unordered(_run_one, range(ntasks), chunksize=1))
    wall = time.perf_counter() - t0
    times = [r[0] for r in res]
    fails = sum(1 for r in res if r[1] != 0)
    return wall, times, fails


def run_miaow(ntasks, workers):
    t0 = time.perf_counter()
    p = subprocess.run(
        ["./miaow_fuse_bmi", "--max_workers", str(workers),
         "--task_request_timeout", "900", "--job_request_timeout", "14400"],
        cwd=MIAOW, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    times = [float(m) for m in re.findall(r"\[task_\d+\]\s+([\d.]+)", p.stdout)]
    fails = ntasks - len(times)
    return wall, times, fails


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ntasks", type=int, default=32)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4, 6])
    ap.add_argument("--levels", nargs="+", default=["none", "q", "full"])
    ap.add_argument("--systems", nargs="+", default=["python", "miaow"])
    ap.add_argument("--seed", type=int, default=20260726)
    a = ap.parse_args()

    combos = [(lvl, w, sysname)
              for lvl in a.levels for w in a.workers for sysname in a.systems]
    new = not os.path.exists(RESULTS)
    fh = open(RESULTS, "a", newline="")
    wr = csv.writer(fh)
    if new:
        wr.writerow(["rep", "system", "output_level", "workers", "ntasks",
                     "wall_s", "sum_task_s", "utilization", "throughput",
                     "task_min", "task_med", "task_max", "failures"])

    rng = random.Random(a.seed)
    current_level = None
    for rep in range(1, a.reps + 1):
        order = combos[:]
        rng.shuffle(order)                       # break drift/configuration alignment
        for lvl, w, sysname in order:
            # rebuild every run: guarantees a clean output directory and
            # prevents one configuration's writeback from penalising the next
            build_tasks(a.ntasks, lvl)
            current_level = lvl
            subprocess.run(["sync"])
            time.sleep(5)
            if sysname == "python":
                wall, times, fails = run_python(a.ntasks, w)
            else:
                wall, times, fails = run_miaow(a.ntasks, w)
            if not times:
                print(f"rep{rep} {sysname:6s} {lvl:5s} w={w}: NO TASK TIMES (failed?)")
                continue
            row = [rep, sysname, lvl, w, a.ntasks,
                   f"{wall:.2f}", f"{sum(times):.2f}",
                   f"{sum(times)/wall:.2f}", f"{len(times)/wall:.3f}",
                   f"{min(times):.2f}", f"{st.median(times):.2f}",
                   f"{max(times):.2f}", fails]
            wr.writerow(row); fh.flush()
            subprocess.run(["sync"]); time.sleep(5)
            print(f"rep{rep} {sysname:6s} {lvl:5s} w={w}  wall={wall:7.1f}s  "
                  f"util={sum(times)/wall:4.2f}  med_task={st.median(times):5.2f}s  "
                  f"fails={fails}")
    fh.close()
    print(f"\nappended to {RESULTS}")


if __name__ == "__main__":
    main()
