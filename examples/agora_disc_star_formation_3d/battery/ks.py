"""Compare the AGORA battery runs: Kennicutt-Schmidt relation, star formation history, mass loading, cost.

Usage:  python ks.py <battery root>/runs [--time 0.5] [--out battery]
Needs numpy, h5py, matplotlib. Writes <out>.csv and <out>.png and prints the table.
"""
import argparse
import glob
import os

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

MSUN = 1e9                      # code mass unit of the AGORA disc
TIME_MYR = 977.8                # code time unit: kpc / (km/s)
SFR_WINDOW_MYR = 20.0           # stars younger than this count towards the SFR
ANNULUS = 0.75                  # kpc
RMAX = 15.0                     # kpc
# Kennicutt (1998), A = 2.5e-4 for a Salpeter IMF, divided by 1.6 for a Chabrier/Kroupa IMF
KS_A, KS_N = 1.6e-4, 1.4


def snapshot(run, time):
    """Latest snapshot at or before `time`."""
    best = None
    for f in sorted(glob.glob(os.path.join(run, "output", "snap_*.hdf5"))):
        with h5py.File(f, "r") as h:
            t = float(h["Header"].attrs["Time"])
        if t <= time * 1.001 and (best is None or t > best[0]):
            best = (t, f)
    return best


def core_hours(run):
    """Wall time of the latest step in cpu.txt, times the number of tasks."""
    path = os.path.join(run, "output", "cpu.txt")
    if not os.path.exists(path):
        return np.nan
    cpus, seconds = 0, np.nan
    with open(path) as f:
        for line in f:
            if line.startswith("Step "):
                cpus = int(line.split("CPUs:")[1].split(",")[0])
            elif line.startswith("total "):
                seconds = float(line.split()[3])
    return cpus * seconds / 3600


def analyse(path):
    with h5py.File(path, "r") as h:
        t = float(h["Header"].attrs["Time"])
        disc = h["PartType2/Coordinates"][:]
        centre = np.median(disc, axis=0)
        x = h["PartType0/Coordinates"][:] - centre
        m = h["PartType0/Masses"][:].astype(float) * MSUN
        vz = h["PartType0/Velocities"][:, 2].astype(float)
        if "PartType4" in h:
            xs = h["PartType4/Coordinates"][:] - centre
            ms = h["PartType4/Masses"][:].astype(float) * MSUN
            born = h["PartType4/StarFormationTime"][:].astype(float)
        else:
            xs, ms, born = np.zeros((0, 3)), np.zeros(0), np.zeros(0)

    window = min(SFR_WINDOW_MYR / TIME_MYR, t) or np.inf
    young = born > t - window
    sfr = ms[young].sum() / (window * TIME_MYR * 1e6) if np.isfinite(window) else 0.0

    edges = np.arange(0, RMAX + ANNULUS, ANNULUS)
    area_pc2 = np.pi * np.diff((edges * 1000) ** 2)
    in_disc = np.abs(x[:, 2]) < 1.0
    r = np.hypot(x[:, 0], x[:, 1])
    sigma_gas = np.histogram(r[in_disc], edges, weights=m[in_disc])[0] / area_pc2            # Msun / pc^2
    near = young & (np.abs(xs[:, 2]) < 1.0)
    rs = np.hypot(xs[near, 0], xs[near, 1])
    sfr_annulus = np.histogram(rs, edges, weights=ms[near])[0] / (SFR_WINDOW_MYR * 1e6)
    sigma_sfr = sfr_annulus / (area_pc2 / 1e6)                                               # Msun / yr / kpc^2

    use = (sigma_gas > 10) & (sigma_sfr > 0)
    offset = np.median(np.log10(sigma_sfr[use] / (KS_A * sigma_gas[use] ** KS_N))) if use.any() else np.nan

    loading = {}
    cylinder = r < RMAX
    for height, half in ((1.0, 0.25), (5.0, 0.5)):
        slab = cylinder & (np.abs(np.abs(x[:, 2]) - height) < half) & (vz * np.sign(x[:, 2]) > 0)
        # both sides of the disc; 1 km/s = 1.0227e-9 kpc/yr
        rate = (m[slab] * np.abs(vz[slab])).sum() * 1.0227e-9 / (2 * half)                   # Msun / yr
        loading[height] = rate / sfr if sfr > 0 else np.nan

    ages = (t - born) * TIME_MYR
    return dict(t=t * TIME_MYR, mstar=ms.sum(), sfr=sfr, ks_offset=offset, eta1=loading[1.0], eta5=loading[5.0],
                sigma_gas=sigma_gas, sigma_sfr=sigma_sfr, formed_at=t * TIME_MYR - ages, ms=ms)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs")
    p.add_argument("--time", type=float, default=0.5, help="code time to compare at (0.5 = 489 Myr)")
    p.add_argument("--out", default="battery")
    a = p.parse_args()

    results = {}
    for run in sorted(glob.glob(os.path.join(a.runs, "*", ""))):
        name = os.path.basename(os.path.dirname(run))
        found = snapshot(run, a.time)
        if found:
            results[name] = analyse(found[1]) | {"core_hours": core_hours(run)}
    if not results:
        raise SystemExit("no snapshots found under " + a.runs)

    keys = ["t", "mstar", "sfr", "ks_offset", "eta1", "eta5", "core_hours"]
    head = ["run", "t_Myr", "Mstar_Msun", "SFR_Msun_yr", "KS_offset_dex", "loading_1kpc", "loading_5kpc", "core_hours"]
    rows = [[n] + [f"{r[k]:.3g}" for k in keys] for n, r in results.items()]
    with open(a.out + ".csv", "w") as f:
        f.write("\n".join(",".join(row) for row in [head] + rows) + "\n")
    for row in [head] + rows:
        print("".join(f"{v:>15s}" for v in row))

    names = list(results)
    ncol = 4
    nrow = int(np.ceil((len(names) + 1) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.4 * nrow), layout="constrained", squeeze=False)
    sg = np.logspace(0, 3, 50)
    ref = results.get("box")
    for ax, name in zip(axes.flat, names):
        r = results[name]
        ax.plot(sg, KS_A * sg ** KS_N, color="black", lw=1, label="Kennicutt (1998)")
        if ref is not None and name != "box":
            ax.plot(ref["sigma_gas"], np.where(ref["sigma_sfr"] > 0, ref["sigma_sfr"], np.nan), "o", ms=4,
                    color="0.7", label="box")
        ax.plot(r["sigma_gas"], np.where(r["sigma_sfr"] > 0, r["sigma_sfr"], np.nan), "o", ms=5, color="#2a78d6",
                label="this run")
        ax.set(xscale="log", yscale="log", xlim=(1, 1e3), ylim=(1e-5, 10), title=f"{name}  (t = {r['t']:.0f} Myr)")
        ax.set_xlabel(r"$\Sigma_{\rm gas}$ [M$_\odot$ pc$^{-2}$]")
        ax.set_ylabel(r"$\Sigma_{\rm SFR}$ [M$_\odot$ yr$^{-1}$ kpc$^{-2}$]")
    axes.flat[0].legend(fontsize=8)
    for ax in axes.flat[len(names):]:
        ax.set_axis_off()
    fig.savefig(a.out + ".png", dpi=130)

    ncol = 4
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3 * nrow), layout="constrained", squeeze=False,
                             sharex=True, sharey=True)
    bins = np.arange(0, a.time * TIME_MYR + 10, 10)
    hist = {n: np.histogram(r["formed_at"], bins, weights=r["ms"])[0] / 1e7 for n, r in results.items()}
    for ax, name in zip(axes.flat, names):
        if ref is not None and name != "box":
            ax.stairs(hist["box"], bins, color="0.7", lw=2, label="box")
        ax.stairs(hist[name], bins, color="#2a78d6", lw=2, label="this run")
        ax.set(title=name, yscale="log", xlabel="time [Myr]", ylabel=r"SFR [M$_\odot$ yr$^{-1}$]")
    for ax in axes.flat[len(names):]:
        ax.set_axis_off()
    fig.savefig(a.out + "_sfh.png", dpi=130)


if __name__ == "__main__":
    main()
