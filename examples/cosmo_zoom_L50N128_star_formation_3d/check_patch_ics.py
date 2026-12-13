#!/usr/bin/env python3
"""Check a level-7 patch IC file against the level-6 parent ICs.

Usage: check_patch_ics.py PARENT_IC.hdf5 PATCH_IC.hdf5

1. Total mass of the two files must agree.
2. Same random field: the displacements of the 8 fine particles that share a
   parent cell are averaged and correlated with that parent particle's
   displacement. Matching seeds give a correlation close to 1; different seeds
   give about 0. A uniform coordinate offset of whole fine cells is detected
   and reported.
"""
import sys
import h5py
import numpy as np


def load(fn):
    with h5py.File(fn, "r") as f:
        h = f["Header"].attrs
        box = float(h["BoxSize"])
        parts = {}
        for t in range(6):
            g = f"PartType{t}"
            if g not in f:
                continue
            x = f[g]["Coordinates"][:].astype(float)
            m = f[g]["Masses"][:].astype(float) if "Masses" in f[g] else np.full(len(x), h["MassTable"][t])
            parts[t] = (x, m)
    x = np.concatenate([p[0] for p in parts.values()])
    m = np.concatenate([p[1] for p in parts.values()])
    for t, p in parts.items():
        print(f"  type {t}: {len(p[0])} particles, mass {p[1].min():.5g} to {p[1].max():.5g}")
    return box, x, m


def lagrangian(x, h, box):
    """Unperturbed node, at the cell centre (i+0.5)h, and displacement.

    Valid while every displacement is below h/2.
    """
    q = (np.floor(x / h) + 0.5) * h
    d = x - q
    return q % box, d - box * np.round(d / box)


print("parent:")
box, xp, mp = load(sys.argv[1])
print("patch:")
box2, xf, mf = load(sys.argv[2])
assert np.isclose(box, box2), "box sizes differ"
print(f"total mass ratio patch/parent: {mf.sum() / mp.sum():.6f}")

n = round(len(xp) ** (1 / 3))
h = box / n
qp, dp = lagrangian(xp, h, box)
origin = qp[0] % h
ip = np.round((qp - origin) / h).astype(int) % n
parent = np.zeros((n, n, n, 3))
parent[tuple(ip.T)] = dp

fine = mf < 1.5 * mf.min()
qf, df = lagrangian(xf[fine], h / 2, box)
# integer node index of each fine particle on the grid of spacing h/2
kf = np.round((qf - qf[0] % (h / 2)) / (h / 2)).astype(int) % (2 * n)
fb = np.fft.fftn(parent, axes=(0, 1, 2))
fb2 = np.fft.fftn(parent**2, axes=(0, 1, 2))

# MUSIC re-centres zoom regions, so the two files can be offset by a whole number
# of fine cells. For each of the 8 ways of grouping fine particles into parent
# cells, find the best offset from the correlation of the displacements.
best = None
for parity in np.ndindex(2, 2, 2):
    jf = ((kf + parity) // 2) % n  # kf is shifted by parity before grouping
    flat = np.ravel_multi_index(tuple(jf.T), (n, n, n))
    count = np.bincount(flat, minlength=n**3)
    full = count == 8
    if not full.any():
        continue
    mean = np.stack([np.bincount(flat, weights=df[:, k], minlength=n**3) for k in range(3)], axis=1)[full] / 8
    # Pearson correlation of the complete cells with the parent at every shift,
    # summed over x, y, z (all shifts at once, using FFTs)
    mask = full.reshape(n, n, n).astype(float)
    fm = np.fft.fftn(mask).conj()
    score = 0.0
    for k in range(3):
        grid = np.zeros(n**3)
        grid[full] = mean[:, k] - mean[:, k].mean()
        fa = np.fft.fftn(grid.reshape(n, n, n)).conj()
        cross = np.fft.ifftn(fa * fb[..., k]).real
        s1 = np.fft.ifftn(fm * fb[..., k]).real
        s2 = np.fft.ifftn(fm * fb2[..., k]).real
        var = np.maximum(s2 - s1**2 / full.sum(), 1e-30)
        score = score + cross / np.sqrt(var * (grid**2).sum())
    shift = np.array(np.unravel_index(np.argmax(score), score.shape))
    ref = np.roll(parent, tuple(-shift), axis=(0, 1, 2)).reshape(-1, 3)[full]
    r = [np.corrcoef(mean[:, k], ref[:, k])[0, 1] for k in range(3)]
    if best is None or sum(r) > sum(best[0]):
        shift = (shift + n // 2) % n - n // 2
        offset = shift * h + np.array(parity) * h / 2
        best = (r, offset, mean, ref, full.sum())
if best is None:
    sys.exit("FAIL: no parent cell holds exactly 8 fine particles; check grid alignment")
r, offset, mean, ref, nfull = best
print(f"fine particles: {fine.sum()}  complete parent cells: {nfull}")
if offset.any():
    print(f"NOTE: coordinates are offset. patch + {offset} Mpc/h = parent frame")
else:
    print("coordinates are in the parent frame (no offset)")
for k, name in enumerate("xyz"):
    ratio = mean[:, k].std() / ref[:, k].std()
    print(f"  {name}: correlation {r[k]:.4f}  rms ratio {ratio:.3f}")
