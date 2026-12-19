#!/usr/bin/env python3
"""Stellar mass against halo mass for one or more calibration runs, compared with UniverseMachine.

Usage:  python smhm.py [--snap N] [--plot smhm.png] output_dir [output_dir ...]

Halo mass is the FoF group's virial mass (Group_M_TopHat200, Bryan & Norman overdensity) and stellar mass is that of its
central subhalo. UniverseMachine is Behroozi et al. (2019), Eqs. J1-J8 and Table J1, row "True | All | Cen. | Excl.".
It was fitted for halo masses 10^10.5 - 10^15 Msun: most haloes in these boxes are below that, so the curve is an
extrapolation there (marked *).
"""
import argparse
import glob
import os

import h5py
import numpy as np

UM = dict(eps0=-1.431, epsa=1.757, epslna=1.350, epsz=-0.218, M0=12.074, Ma=4.600, Mlna=4.423, Mz=-0.732,
          alpha0=1.974, alphaa=-2.468, alphalna=-1.816, alphaz=0.182, beta0=0.470, betaa=-0.875, betaz=-0.487,
          delta0=0.382, gamma0=-1.160, gammaa=-3.634, gammaz=-1.219)


def um_smhm(mhalo, z, p=UM):
    """Median stellar mass [Msun] of a central galaxy in a halo of peak mass mhalo [Msun]."""
    a = 1.0 / (1.0 + z)
    lna = np.log(a)
    logm1 = p["M0"] + p["Ma"] * (a - 1) - p["Mlna"] * lna + p["Mz"] * z
    eps = p["eps0"] + p["epsa"] * (a - 1) - p["epslna"] * lna + p["epsz"] * z
    alpha = p["alpha0"] + p["alphaa"] * (a - 1) - p["alphalna"] * lna + p["alphaz"] * z
    beta = p["beta0"] + p["betaa"] * (a - 1) + p["betaz"] * z
    gamma = 10 ** (p["gamma0"] + p["gammaa"] * (a - 1) + p["gammaz"] * z)
    x = np.log10(mhalo) - logm1
    return 10 ** (logm1 + eps - np.log10(10 ** (-alpha * x) + 10 ** (-beta * x)) + gamma * np.exp(-0.5 * (x / p["delta0"]) ** 2))


def load(outdir, snap):
    """Redshift, and halo, stellar and gas mass [Msun] per FoF group."""
    if snap is None:
        tabs = sorted(glob.glob(os.path.join(outdir, "fof_subhalo_tab_*.hdf5")))
        if not tabs:
            raise SystemExit(f"no fof_subhalo_tab_*.hdf5 in {outdir}")
        tab = tabs[-1]
    else:
        tab = os.path.join(outdir, f"fof_subhalo_tab_{snap:03d}.hdf5")
    with h5py.File(tab, "r") as f:
        z = float(f["Header"].attrs["Redshift"])
        to_msun = 1e10 / float(f["Parameters"].attrs["HubbleParam"])
        mh = f["Group/Group_M_TopHat200"][:] * to_msun
        mgas = f["Group/GroupMassType"][:, 0] * to_msun
        nsub = f["Group/GroupNsubs"][:]
        first = f["Group/GroupFirstSub"][:]
        sub = f["Subhalo/SubhaloMassType"][:, 4] * to_msun
    mstar = np.where(nsub > 0, sub[np.clip(first, 0, max(len(sub) - 1, 0))], 0.0)
    return z, mh, mstar, mgas


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdirs", nargs="+")
    ap.add_argument("--snap", type=int, help="snapshot number (default: the last)")
    ap.add_argument("--plot", help="also write a figure to this file")
    args = ap.parse_args()

    edges = np.arange(8.0, 11.51, 0.5)
    runs = []
    for d in args.outdirs:
        z, mh, mstar, mgas = load(d, args.snap)
        runs.append((d, z, mh, mstar))
        print(f"\n{d}  z = {z:.2f}")
        print(" log M_halo    N  with stars  median M*   mean M*    UM M*      mean/UM   median Mgas/M_halo")
        for lo, hi in zip(edges[:-1], edges[1:]):
            k = (mh >= 10**lo) & (mh < 10**hi)
            if not k.any():
                continue
            um = um_smhm(np.median(mh[k]), z)
            flag = "*" if hi <= 10.5 else " "
            print(f" {lo:4.1f}-{hi:4.1f} {k.sum():5d} {np.mean(mstar[k] > 0):10.2f}  {np.median(mstar[k]):9.2e} {mstar[k].mean():9.2e}"
                  f"  {um:9.2e}{flag} {mstar[k].mean() / um:8.2f}   {np.median(mgas[k] / mh[k]):.3f}")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
        for (d, z, mh, mstar), marker in zip(runs, "os^Dv<>P"):
            k = (mstar > 0) & (mh > 1e8)
            ax.scatter(mh[k], mstar[k], s=14, marker=marker, alpha=0.7, label=f"{os.path.normpath(d)} (z = {z:.1f})")
        x = np.logspace(8, 11.5, 200)
        z = runs[0][1]
        fit = x >= 10**10.5
        ax.plot(x[fit], um_smhm(x[fit], z), "k-", label=f"UniverseMachine, z = {z:.1f}")
        ax.plot(x[~fit], um_smhm(x[~fit], z), "k--", label="extrapolated")
        ax.set(xscale="log", yscale="log", xlabel=r"$M_{\rm halo}$ [M$_\odot$]", ylabel=r"$M_\star$ [M$_\odot$]")
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(args.plot, dpi=150)


if __name__ == "__main__":
    main()
