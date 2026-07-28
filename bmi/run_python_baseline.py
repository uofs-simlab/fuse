#!/usr/bin/env python3
"""
Python baseline for the FUSE ensemble benchmark (matched to MIAOW).

Runs the SAME parameter sets as the MIAOW example, using the SAME BMI
executable per task (test_fuse_bmi.exe), so the only difference between
configurations is the orchestration layer.

Each task gets an isolated working directory containing its own copy of the
FUSE settings + a file manager pointing at a private output dir, which
mirrors MIAOW's subprocess isolation.

Usage:
    python3 run_python_baseline.py --workers 1  --ntasks 64 --label sequential
    python3 run_python_baseline.py --workers 6  --ntasks 64 --label parallel

Writes: bench_<label>_<workers>w_<ntasks>t.csv  (task_id, paramset, seconds, rc)
"""

import argparse
import csv
import multiprocessing as mp
import os
import shutil
import subprocess
import time

FUSE_TEST_ROOT = os.path.expanduser("~/fuse_grid_test")
GRID_DIR       = os.path.join(FUSE_TEST_ROOT, "fuse_grid")
PARAMSET_DIR   = os.path.join(FUSE_TEST_ROOT, "paramsets")
BMI_EXE        = os.path.expanduser("~/fuse-chearth/bmi/build_bmi/test_fuse_bmi.exe")
WORK_ROOT      = os.path.join(FUSE_TEST_ROOT, "python_baseline_tasks")
DOM_ID         = "cesm1-cam5"


def setup_task_dir(i):
    """Isolated settings + output dir + file manager + BMI config for task i."""
    tdir = os.path.join(WORK_ROOT, f"task_{i:05d}")
    outdir = os.path.join(tdir, "output")
    os.makedirs(outdir, exist_ok=True)

    settings_src = os.path.join(GRID_DIR, "settings")
    settings_dst = os.path.join(tdir, "settings")
    # always refresh settings: a partial copy (e.g. from a full disk) must
    # never silently persist across runs
    if os.path.isdir(settings_dst):
        shutil.rmtree(settings_dst)
    shutil.copytree(settings_src, settings_dst)

    fm_src = os.path.join(GRID_DIR, "fm_grid.txt")
    fm_dst = os.path.join(tdir, "fm_grid.txt")
    with open(fm_src) as f:
        lines = f.readlines()
    for k, line in enumerate(lines):
        if "SETNGS_PATH" in line:
            lines[k] = f"'{settings_dst}/'   ! SETNGS_PATH\n"
        elif "OUTPUT_PATH" in line:
            lines[k] = f"'{outdir}/'   ! OUTPUT_PATH\n"
        # INPUT_PATH stays shared: identical to MIAOW, and keeps the
        # forcing-file contention behaviour comparable between systems.
    with open(fm_dst, "w") as f:
        f.writelines(lines)

    cfg = os.path.join(tdir, "fuse_bmi_config.txt")
    with open(cfg, "w") as f:
        f.write(f"{fm_dst}\n{DOM_ID}\n{os.path.join(PARAMSET_DIR, f'paramset_{i:05d}.nc')}\n")
    return tdir, cfg


def run_task(i):
    tdir, cfg = setup_task_dir(i)
    t0 = time.perf_counter()
    proc = subprocess.run([BMI_EXE, cfg], cwd=tdir,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    dt = time.perf_counter() - t0
    return (i, f"paramset_{i:05d}.nc", dt, proc.returncode)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, required=True)
    ap.add_argument("--ntasks", type=int, default=64)
    ap.add_argument("--label", type=str, default="run")
    args = ap.parse_args()

    os.makedirs(WORK_ROOT, exist_ok=True)
    tasks = list(range(args.ntasks))

    print(f"[{args.label}] {args.ntasks} tasks, {args.workers} worker(s)")
    t0 = time.perf_counter()
    if args.workers == 1:
        results = [run_task(i) for i in tasks]
    else:
        with mp.Pool(args.workers) as pool:
            results = pool.map(run_task, tasks)
    wall = time.perf_counter() - t0

    cpu = sum(r[2] for r in results)
    nfail = sum(1 for r in results if r[3] != 0)
    per = [r[2] for r in results]
    out = f"bench_{args.label}_{args.workers}w_{args.ntasks}t.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["task_id", "paramset", "seconds", "returncode"])
        w.writerows(results)

    print(f"wall clock      : {wall:.2f} s")
    print(f"sum task time   : {cpu:.2f} s")
    print(f"concurrency     : {cpu/wall:.2f}  (max {args.workers})")
    print(f"throughput      : {args.ntasks/wall:.3f} tasks/s")
    print(f"per-task min/med/max: {min(per):.2f} / {sorted(per)[len(per)//2]:.2f} / {max(per):.2f} s")
    print(f"failures        : {nfail}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
