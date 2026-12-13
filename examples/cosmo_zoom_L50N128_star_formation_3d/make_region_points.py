#!/usr/bin/env python3
"""Write a MUSIC region point file for a zoom from a rectangular-region zoom run.

The points describe the convex hull of the starting positions of all high-resolution particles that end
up within NR x R200c of a chosen halo at z = 0, each widened by PAD cells of the run's finest level.
They are written in the parent frame, in box units, so the MUSIC .conf uses

    region                = ellipsoid
    region_point_file     = <output of this script>
    region_point_shift    = 0, 0, 0
    region_point_levelmin = 6

MUSIC then refines the smallest ellipsoid that encloses the points. Give the shift and level lines even
though the shift is zero. region = convex_hull would be tighter, but in the local MUSIC 1.53 it placed no
finest-level particles, and its point-in-hull routine failed on test points spread over a sphere.

Starting positions come from the particle ID ordering of the MUSIC fine grid, which holds only
for a run with a rectangular region (the script checks the particle count). The grid position and
domain shift are read from the MUSIC log of that run.

Example:
    python make_region_points.py --run void1_g4_2lpt_L11 --log void1_g4_2lpt_L11_log.txt \
        --group 1 --out MUSIC2_conf/void1_g4_region.txt
"""
import argparse
import re

import h5py
import numpy as np
from scipy.spatial import ConvexHull, cKDTree


def read_music_log(path):
    """Return the finest level, its grid origin (shifted frame, finest cells), its size and the domain shift."""
    text = re.sub(r"\x1b\[[0-9;]*m", "", open(path, errors="replace").read())
    shift = re.search(r"Domain will be shifted by \(\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\)", text)
    levels = re.findall(
        r"Level\s+(\d+)\s*:\s*offset = \(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)\s*"
        r".*?size = \(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", text, flags=re.S)
    if not shift or not levels:
        raise SystemExit(f"{path}: domain shift or grid structure not found")
    grid = {int(v[0]): (np.array(v[1:4], int), np.array(v[4:7], int)) for v in levels}
    base, finest = min(grid), max(grid)
    origin = np.zeros(3, int)
    for level in range(base + 1, finest + 1):
        # each offset is given in cells of the level above, relative to that level's grid
        origin = 2 * (origin + grid[level][0])
    return base, finest, origin, grid[finest][1], np.array(shift.groups(), int)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="directory holding the snapshot and FoF catalogue")
    ap.add_argument("--log", required=True, help="MUSIC log of that run's initial conditions")
    ap.add_argument("--snap", type=int, default=62)
    ap.add_argument("--group", type=int, required=True, help="FoF group number of the target halo")
    ap.add_argument("--nr", type=float, default=5.0, help="radius in units of R200c (default 5)")
    ap.add_argument("--pad", type=float, default=1.0, help="margin in finest-level cells (default 1)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    base, level, origin, dims, shift = read_music_log(a.log)
    with h5py.File(f"{a.run}/snap_{a.snap:03d}.hdf5", "r") as f:
        box = float(f["Header"].attrs["BoxSize"])
        pos = f["PartType1/Coordinates"][:].astype(float)
        ids = f["PartType1/ParticleIDs"][:].astype(np.int64)
    if len(ids) != np.prod(dims) or ids.min() != 1 or ids.max() != len(ids):
        raise SystemExit(f"{len(ids)} fine particles but the level-{level} grid holds {np.prod(dims)}: "
                         "this script needs a rectangular-region run")
    with h5py.File(f"{a.run}/fof_subhalo_tab_{a.snap:03d}.hdf5", "r") as f:
        first = int(f["Group/GroupFirstSub"][a.group])
        centre = f["Subhalo/SubhaloPos"][first]
        r200 = float(f["Group/Group_R_Crit200"][a.group])
        m200 = float(f["Group/Group_M_Crit200"][a.group]) * 1e10

    cell = box / 2**level
    i, rest = np.divmod(ids - 1, dims[1] * dims[2])
    j, k = np.divmod(rest, dims[2])
    q = (origin + np.stack([i, j, k], 1) + 0.5) * cell          # output (shifted) frame
    # check the ordering: neighbours in ID along the fastest axis stay close at z = 0
    order = np.argsort(ids)
    step = np.median(np.linalg.norm((pos[order][1:] - pos[order][:-1] + box / 2) % box - box / 2, axis=1))
    if step > 20 * cell:
        raise SystemExit("particle ID ordering does not match the grid in the log")

    sel = cKDTree(pos % box, boxsize=box).query_ball_point(centre % box, a.nr * r200)
    to_parent = -shift * box / 2**base
    q = q[sel] + to_parent
    half = (0.5 + a.pad) * cell
    corners = np.array(np.meshgrid(*[[-half, half]] * 3)).reshape(3, -1).T
    pts = (q[:, None, :] + corners[None, :, :]).reshape(-1, 3)
    hull = ConvexHull(pts)
    pts = pts[hull.vertices]
    np.savetxt(a.out, (pts / box) % 1.0, fmt="%.8f")

    print(f"group {a.group}: M200c = {m200:.3e} Msun/h, R200c = {r200 * 1000:.1f} kpc/h")
    print(f"{len(sel)} fine particles within {a.nr:g} R200c; {len(pts)} hull points written to {a.out}")
    print("frame: parent = output + (%.5f, %.5f, %.5f) Mpc/h" % tuple(to_parent))
    print(f"convex hull of the points: {hull.volume:.3f} (Mpc/h)^3, extent {np.round(np.ptp(pts, axis=0), 3)} Mpc/h "
          "(MUSIC's enclosing ellipsoid is larger)")


if __name__ == "__main__":
    main()
