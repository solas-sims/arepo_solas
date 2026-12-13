#!/usr/bin/env python3
"""Cost and star formation summary of hydrodynamic zoom runs, for comparison with hydro_resolution_estimate.md.

Usage:  python analyse_hydro_timing.py output_hydro_L12/ [output_hydro_L12_dt001/ output_hydro_L13/ ...]

For each output directory (cpu.txt and timebins.txt are required, snapshots and memory.txt are used if present):
  - cumulative wall time, core-hours and sync points on reaching z = 20, 12, 9, 7 and 6 and at the last step;
  - the same, split by the physical length of the step: the share of wall time spent on steps shorter than 30,000 yr,
    their number and the mean wall time of one of them;
  - for each snapshot, the number and mass of star particles in the whole volume and the largest memory allocation.
Times are Arepo's own timers, summed over restarts; queue time and work repeated after a restart are not counted.
Needs numpy and h5py.
"""
import glob
import os
import re
import sys

import numpy as np

SHORT_YR = 3e4
REDSHIFTS = (20, 12, 9, 7, 6)


def cosmology(outdir):
    values = {"HubbleParam": 0.6751, "Omega0": 0.3121, "OmegaLambda": 0.6879}
    path = os.path.join(outdir, "parameters-usedvalues")
    if os.path.exists(path):
        for line in open(path):
            words = line.split()
            if len(words) == 2 and words[0] in values:
                values[words[0]] = float(words[1])
    else:
        print("  no parameters-usedvalues: assuming h = 0.6751, Omega_m = 0.3121")
    return values["HubbleParam"], values["Omega0"], values["OmegaLambda"]


def read_cpu(outdir):
    """Step number -> (scale factor, tasks, wall time of the step, cumulative wall time). Later entries replace
    earlier ones, so steps repeated after a restart count once."""
    steps, current = {}, None
    with open(os.path.join(outdir, "cpu.txt")) as f:
        for line in f:
            if line.startswith("Step "):
                m = re.match(r"Step (\d+), Time: ([\d.eE+-]+), CPUs: (\d+)", line)
                current = (int(m[1]), float(m[2]), int(m[3])) if m else None
            elif current and line.startswith("total "):
                words = line.split()
                steps[current[0]] = (current[1], current[2], float(words[1]), float(words[3]))
                current = None
    return steps


def read_dloga(outdir):
    dloga = {}
    with open(os.path.join(outdir, "timebins.txt")) as f:
        for line in f:
            if line.startswith("Sync-Point"):
                m = re.match(r"Sync-Point (\d+),.*Dloga: ([\d.eE+-]+)", line)
                if m:
                    dloga[int(m[1])] = float(m[2])
    return dloga


def report(outdir):
    print(f"\n=== {outdir}")
    h, om, ol = cosmology(outdir)
    steps, dloga = read_cpu(outdir), read_dloga(outdir)
    numbers = np.array(sorted(n for n in steps if n in dloga))
    if len(numbers) == 0:
        print("  no matching steps in cpu.txt and timebins.txt")
        return
    a = np.array([steps[n][0] for n in numbers])
    tasks = np.array([steps[n][1] for n in numbers])
    wall = np.array([steps[n][2] for n in numbers])
    cumulative = np.array([steps[n][3] for n in numbers])
    hubble_per_yr = h * 100 / 977.8e9 * np.sqrt(om / a**3 + ol)
    dt_yr = np.array([dloga[n] for n in numbers]) / hubble_per_yr
    short = (dt_yr > 0) & (dt_yr < SHORT_YR)
    core_seconds = np.cumsum(wall * tasks)
    if len(set(tasks)) != 1:
        print(f"  the task count changed during the run: {sorted(set(tasks.tolist()))}")
    print(f"  {len(numbers)} sync points in the logs, {tasks[-1]} tasks")
    print("      z   sync points   wall (h)   core-h | steps < 30,000 yr: number  share of wall  s per step  median yr")
    marks = [(z, np.searchsorted(a, 1 / (1 + z) * (1 - 1e-6))) for z in REDSHIFTS]
    marks = [(z, i) for z, i in marks if i < len(a)]
    if not marks or marks[-1][1] != len(a) - 1:
        marks.append((1 / a[-1] - 1, len(a) - 1))
    for z, i in marks:
        sel = short[: i + 1]
        w = wall[: i + 1]
        n_short = int(sel.sum())
        share = w[sel].sum() / max(w.sum(), 1e-30)
        each = w[sel].mean() if n_short else 0.0
        median = np.median(dt_yr[: i + 1][sel]) if n_short else 0.0
        print(f"  {z:5.1f}  {numbers[i]:12d}  {cumulative[i] / 3600:9.2f}  {core_seconds[i] / 3600:7.0f} | "
              f"{n_short:25d}  {share:13.0%}  {each:10.3f}  {median:9.0f}")

    memory = os.path.join(outdir, "memory.txt")
    if os.path.exists(memory):
        peaks = [float(x) for x in re.findall(r"Largest Allocation = ([\d.]+)", open(memory).read())]
        if peaks:
            print(f"  largest memory allocation per task: {max(peaks):.0f} MB")

    snaps = sorted(glob.glob(os.path.join(outdir, "snap_[0-9][0-9][0-9].hdf5")))
    if snaps:
        import h5py
        print("  snapshot      z   star particles   stellar mass (Msun)   gas cells")
    for name in snaps:
        with h5py.File(name, "r") as f:
            z = float(f["Header"].attrs["Redshift"])
            h_snap = float(f["Parameters"].attrs["HubbleParam"])
            stars = f["PartType4/Masses"][:].astype(float) if "PartType4/Masses" in f else np.zeros(0)
            gas = f["PartType0/Masses"].shape[0] if "PartType0/Masses" in f else 0
        print(f"  {os.path.basename(name)}  {z:5.1f}   {len(stars):14d}   {stars.sum() * 1e10 / h_snap:19.3g}   {gas:9d}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for directory in sys.argv[1:]:
        report(directory)
