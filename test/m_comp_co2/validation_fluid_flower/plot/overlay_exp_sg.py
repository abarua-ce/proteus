"""refF X (turbo) with the experiment run 2 segmentation outlines (Flemisch et al. 2024 Fig 26 style)."""
import h5py, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.lines import Line2D
import sys
R = sys.argv[1]                       # run directory
LABEL = sys.argv[2] if len(sys.argv) > 2 else "refF"
EXP = {5: "segmentation_018000s.csv", 24: "segmentation_086400s.csv", 48: "segmentation_172800s.csv"}
XC = 0.005 + 0.01 * np.arange(280); YC = 1.495 - 0.01 * np.arange(150)   # laser frame, rows top->bottom
f = h5py.File(R + "/flow.h5", "r")
xy = f["nodesSpatial_Domain0"][:, :2]
tri = mtri.Triangulation(xy[:, 0], xy[:, 1], f["elementsSpatial_Domain0"][:])
HOURS = [int(h) for h in sys.argv[3].split(",")] if len(sys.argv) > 3 else [5, 24, 48]   # partial run: 5,24
fig, axs = plt.subplots(len(HOURS), 1, figsize=(10.5, 5 * len(HOURS)), constrained_layout=True)
for ax, h in zip(axs, HOURS):
    k = int(round(h * 6)) + 1
    pc = ax.tripcolor(tri, f[("Sg0_t%d" if "Sg0_t1" in f else "Sg_t%d") % k][:], cmap="turbo", vmin=0, vmax=0.9, shading="gouraud", rasterized=True)
    s = np.loadtxt("dl_exp/seg/run2/" + EXP[h], delimiter=",", comments="#")
    ax.contour(XC, YC, (s >= 1).astype(float), levels=[0.5], colors="w", linewidths=1.6)       # CO2-rich water (incl. gas)
    ax.contour(XC, YC, (s == 2).astype(float), levels=[0.5], colors="magenta", linewidths=1.6)  # gas
    ax.add_patch(matplotlib.patches.Rectangle((0, 0.6), 1.1, 0.6, fill=False, ec="w", ls=":", lw=1))
    ax.set_title("%s  S_g,  t = %d h   |   outlines: experiment run 2" % (LABEL, h), loc="left", fontsize=11)
    ax.set_aspect("equal"); ax.set_xlim(0, 2.8); ax.set_ylim(0, 1.5)
axs[0].legend(handles=[Line2D([], [], color="w", lw=1.6, label="experiment: CO2-rich water"),
                       Line2D([], [], color="magenta", lw=1.6, label="experiment: gas"),
                       Line2D([], [], color="w", ls=":", lw=1, label="Box B")],
              loc="upper right", fontsize=9, facecolor="0.3", labelcolor="w", framealpha=0.8)
fig.colorbar(pc, ax=axs, shrink=0.5, pad=0.01).set_label("S_g (model)")
out = R + "/Sg_%s_with_experiment_outline_%sh.png" % (LABEL, "_".join(map(str, HOURS)))
fig.savefig(out, dpi=110); print("wrote", out)
