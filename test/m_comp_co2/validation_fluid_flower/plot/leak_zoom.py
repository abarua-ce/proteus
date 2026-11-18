"""Left-wall leak check: S_g zoom (x 0-1.1, y 0.3-1.2) for two runs at several hours,
plus the strip metrics (x < 0.3, 0.55 < y < 0.70) printed per frame.

usage: python -I leak_zoom.py <out.png> <label=run_dir> <label=run_dir> [hours, default 4.5,5,6,10]
"""
import sys
import h5py, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri

out = sys.argv[1]
runs = [a.split("=", 1) for a in sys.argv[2:4]]
HOURS = [float(h) for h in sys.argv[4].split(",")] if len(sys.argv) > 4 else [4.5, 5.0, 6.0, 10.0]
fig, axs = plt.subplots(len(HOURS), 2, figsize=(11, 3.6 * len(HOURS)), constrained_layout=True)
for j, (lab, run) in enumerate(runs):
    f = h5py.File(run + "/flow.h5", "r")
    xy = f["nodesSpatial_Domain0"][:, :2]
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1], f["elementsSpatial_Domain0"][:])
    strip = (xy[:, 0] < 0.3) & (xy[:, 1] > 0.55) & (xy[:, 1] < 0.70)
    wall = strip & (xy[:, 0] < 1e-6)
    s0 = "0" if "Sg0_t1" in f else ""
    for h in sorted(set(HOURS) | {4.2, 4.5, 4.67, 5.0, 6.0, 8.0, 10.0, 24.0}):
        k = int(round(h * 6)) + 1
        Sg = f["Sg%s_t%d" % (s0, k)][:]
        X = f["X%s_t%d" % (s0, k)][:]
        print("%-16s t=%5.2f h  strip S_g max %.3f  wall S_g max %.3f  strip X max %.2e"
              % (lab, h, Sg[strip].max(), Sg[wall].max(), X[strip].max()))
        if h in HOURS:
            ax = axs[HOURS.index(h), j]
            pc = ax.tripcolor(tri, Sg, cmap="turbo", vmin=0, vmax=0.9, shading="gouraud", rasterized=True)
            ax.add_patch(matplotlib.patches.Rectangle((0, 0.55), 0.3, 0.15, fill=False, ec="w", ls="--", lw=1))
            ax.add_patch(matplotlib.patches.Rectangle((0, 0.6), 1.1, 0.6, fill=False, ec="w", ls=":", lw=1))
            ax.set_xlim(0, 1.1); ax.set_ylim(0.3, 1.2); ax.set_aspect("equal")
            ax.set_title("%s  S_g  t = %g h" % (lab, h), loc="left", fontsize=10)
    f.close()
fig.colorbar(pc, ax=axs, shrink=0.4, pad=0.01).set_label("S_g  (dashed: strip box, dotted: Box B)")
fig.savefig(out, dpi=110)
print("wrote", out)
