#!/usr/bin/env python3
"""Check the early gas state of a hydrodynamic dwarf zoom (Config_dwarf_hydro.sh build).

Usage:  python check_hydro_start.py output_hydro_L11_test/

Reads every snapshot in the directory and reports, for gas near the mean density, the temperature, ionised and
molecular fractions, separately for high-resolution and background cells, together with abundance and cell-mass
checks. PASS/FAIL is given for the first snapshot (it should be near z = 98) and for the checks that must hold at all
times. Expected temperature and ionised fraction come from a three-level-atom recombination calculation
(Planck-like cosmology). At z = 60 and 40 they are printed for comparison only: a small local test without the Jeans
floor ran hotter and less ionised than expected, which is not yet understood.
Needs numpy and h5py. Assumes METALS and GRACKLE_CHEMISTRY=3 (12 passive scalars).
"""
import glob
import sys

import h5py
import numpy as np

KB, MP = 1.380649e-23, 1.6726219e-27
EXPECTED = {98.1: (162.0, 2.71e-4), 60.0: (70.2, 2.45e-4), 40.0: (33.7, 2.30e-4)}   # z: (T [K], n_HII/n_H)


def main(outdir):
    snaps = sorted(glob.glob(f"{outdir}/snap_[0-9][0-9][0-9].hdf5"))
    if not snaps:
        raise SystemExit(f"no snapshots in {outdir}")
    failures = []
    first_coarse = None

    def check(ok, text):
        print(f"    {'PASS' if ok else 'FAIL'}  {text}")
        if not ok:
            failures.append(text)

    for number, name in enumerate(snaps):
        with h5py.File(name, "r") as f:
            z = float(f["Header"].attrs["Redshift"])
            par = f["Parameters"].attrs
            omega_b, omega_0 = float(par["OmegaBaryon"]), float(par["Omega0"])
            dm_mass = float(f["Header"].attrs["MassTable"][1])
            gas = f["PartType0"]
            s = gas["PassiveScalars"][:]
            u = gas["InternalEnergy"][:].astype(float)
            rho = gas["Density"][:].astype(float)
            mass = gas["Masses"][:].astype(float)
            ids = gas["ParticleIDs"][:].astype(np.int64)
        if s.shape[1] != 12:
            raise SystemExit(f"expected 12 passive scalars, found {s.shape[1]}")
        metals, hi, hii, hei, heii, heiii, h2, h2ii, hm, di, dii, hdi = s.T.astype(float)
        mu = 1 / (hi + 2 * hii + hei / 4 + heii / 2 + 3 * heiii / 4 + h2 / 2 + h2ii + hm + di / 2 + dii + hdi / 3)
        temp = (2 / 3) * u * 1e6 * mu * MP / KB
        hydrogen = hi + hii + h2 + h2ii + hm
        xe, f_h2 = hii / hydrogen, h2 / 2 / hydrogen
        # DM particles were split into gas and DM, so the high-resolution gas cell mass follows from the DM mass
        m_high = dm_mass * omega_b / (omega_0 - omega_b)
        high = mass < 4 * m_high
        mean = omega_b * 27.7537
        near_mean = np.abs(np.log(rho / mean)) < 0.2
        z_ref = min(EXPECTED, key=lambda v: abs(v - z))
        t_ref, x_ref = EXPECTED[z_ref]

        print(f"\n{name}: z = {z:.1f}, {high.sum()} high-resolution and {(~high).sum()} background cells")
        print(f"    high-resolution cell mass at start {m_high * 1e10:.3g} Msun/h")
        for label, sel in (("high-res  ", near_mean & high), ("background", near_mean & ~high)):
            print(f"    {label} T = {np.median(temp[sel]):9.1f} K   n_HII/n_H = {np.median(xe[sel]):.3e}   "
                  f"n_H2/n_H = {np.median(f_h2[sel]):.2e}   (mean-density cells: {sel.sum()})")
        print(f"    expected at z = {z_ref:g}: T = {t_ref:.0f} K, n_HII/n_H = {x_ref:.2e}")

        if number == 0:
            check(abs(z - 98.1) < 1, "first snapshot is near z = 98")
            for label, sel in (("high-resolution", near_mean & high), ("background", near_mean & ~high)):
                check(abs(np.median(temp[sel]) / t_ref - 1) < 0.2, f"{label} temperature within 20% of {t_ref:.0f} K")
            check(abs(np.median(xe[near_mean]) / x_ref - 1) < 0.1, "ionised fraction within 10% of expectation")
            check(0.5e-6 < np.median(f_h2[near_mean]) < 3e-6, "H2 fraction about 1e-6")
        check(s.min() > -1e-10, f"no negative abundances (minimum {s.min():.1e})")
        total = metals + hydrogen + hei + heii + heiii
        check(np.abs(total - 1).max() < 1e-2, f"metals + H + He = 1 (largest error {np.abs(total - 1).max():.1e})")
        check(np.abs(hydrogen / (1 - metals) - 0.76).max() < 0.01,
              f"hydrogen fraction stays at 0.76 (range {hydrogen.min():.4f} to {hydrogen.max():.4f})")
        deuterium = np.median((di + dii + 2 / 3 * hdi) / hydrogen)
        check(abs(deuterium / 6.8e-5 - 1) < 0.02, f"deuterium to hydrogen mass ratio {deuterium:.3e}")
        # Background cells must never be merged away, so every one in the first snapshot should still exist. Their masses
        # drift with the mass fluxes, so a low mass alone does not show a split; it is printed for information.
        if first_coarse is None:
            order = np.argsort(ids[~high])
            first_coarse = (ids[~high][order], mass[~high][order])
        else:
            start_ids, start_mass = first_coarse
            order = np.argsort(ids)
            where = np.clip(np.searchsorted(ids[order], start_ids), 0, len(ids) - 1)
            present = ids[order][where] == start_ids
            ratio = mass[order][where][present] / start_mass[present]
            check(present.all(), f"all {len(start_ids)} initial background cells still exist ({(~present).sum()} missing)")
            print(f"    background cell mass / initial: median {np.median(ratio):.3f}, below 0.6 in {(ratio < 0.6).sum()} cells")

    print(f"\n{'ALL CHECKS PASSED' if not failures else f'{len(failures)} CHECK(S) FAILED'}")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1].rstrip("/")))
