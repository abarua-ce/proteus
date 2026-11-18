"""Box B SRQs (FluidFlower benchmark, Nordbotten et al. 2022 sec 2.8.2) from m_comp_co2 flow.h5.

usage: python -I box_b_srq.py <out.png> <label=run_dir> [<label=run_dir> ...]

Categories (grams of CO2, physical rig = 2-D field x RIG_DEPTH):
  mobile    free-gas CO2 where S_g > S_gr (k_rg > 0)
  immobile  free-gas CO2 where S_g <= S_gr
  dissolved CO2 in brine
  seal      all CO2 in ESF elements (overlaps the three above)
Element integration: element area x mean of the three nodal values, element
material from elementMaterialTypes (avoids the nodal-material ambiguity at
facies interfaces).  Frame k is t = 600*(k-1) s for k >= 1 (tnList = [0, 1, 600, ...]).
"""
import os
import sys

import h5py, matplotlib.tri
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/home/abarua4/proteus/proteus/m_comp_co2")
import co2_brine_flash as flash

M_CO2 = 0.04401          # kg/mol
RIG_DEPTH = 0.025        # m, = flow_p.py RIG_DEPTH
T_C = 20.0               # = flow_p.py temperature
# flag -> (phi, S_gr); phi = thetaR + thetaSR and S_gr from flow_p.py SAND table
SAND = {"ESF": (0.435, 0.14), "C": (0.435, 0.10), "D": (0.44, 0.08),
        "E": (0.45, 0.06), "F": (0.44, 0.13), "G": (0.45, 0.06)}
FLAG = {1: "G", 2: "ESF", 3: "C", 4: "D", 5: "E", 6: "F", 7: "D", 8: "E",
        9: "C", 10: "D", 11: "ESF", 12: "F", 13: "G", 14: "G", 15: "ESF", 16: "G",
        17: "C", 18: "E", 19: "G", 20: "D"}   # 17-20: lower-left fault strips (fault-fill runs)
BOX_B = (0.0, 1.1, 0.6, 1.2)   # laser-grid frame (= mesh frame; ports at (0.9,0.3),(1.7,0.7))
# flow_p.py: 10 mL/min x RHO_CO2_STD 1.8 kg/m^3 per port; port 1 for 5 h, port 2 for 2.75 h
INJECTED_G = (10e-6 / 60.0) * 1.8 * 1e3 * (5.0 + 2.75) * 3600.0

# rho_g(p), Y(p) from the flash on the gas branch; the deck's p range is 1.0-1.2 bar
P_TAB = np.linspace(0.9e5, 1.3e5, 41)
_fs = [flash.flashPZ(p, 0.5, T_C) for p in P_TAB]
RHOG_TAB = np.array([s.rho_g for s in _fs])
Y_TAB = np.array([s.Y for s in _fs])


def box_b(run):
    f = h5py.File(os.path.join(run, "flow.h5"), "r")
    xy = f["nodesSpatial_Domain0"][:, :2]
    el = f["elementsSpatial_Domain0"][:].astype(int)
    mat = f["elementMaterialTypes_t0"][:]
    v0, v1, v2 = xy[el[:, 0]], xy[el[:, 1]], xy[el[:, 2]]
    area = 0.5 * np.abs((v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1])
                        - (v2[:, 0] - v0[:, 0]) * (v1[:, 1] - v0[:, 1]))
    vol = area * RIG_DEPTH
    phi = np.array([SAND[FLAG[m]][0] for m in mat])
    sgr = np.array([SAND[FLAG[m]][1] for m in mat])
    seal = np.array([FLAG[m] == "ESF" for m in mat])
    cen = (v0 + v1 + v2) / 3.0
    inB = ((cen[:, 0] >= BOX_B[0]) & (cen[:, 0] <= BOX_B[1])
           & (cen[:, 1] >= BOX_B[2]) & (cen[:, 1] <= BOX_B[3]))
    s0 = "0" if "Sg0_t1" in f else ""                 # 1.9.x build writes Sg0_t*, c_brine0_t*
    nfr = len([k for k in f if k.startswith("Sg%s_t" % s0)])

    def masses(k):
        Sg = f["Sg%s_t%d" % (s0, k)][:][el].mean(1)
        c = f["c_brine%s_t%d" % (s0, k)][:][el].mean(1)  # kg CO2 / m^3 brine
        p = f["p_t%d" % k][:][el].mean(1)
        gas = phi * Sg * np.interp(p, P_TAB, RHOG_TAB) * np.interp(p, P_TAB, Y_TAB) * M_CO2 * vol * 1e3
        dis = phi * (1.0 - Sg) * c * vol * 1e3
        return Sg, gas, dis

    # The IC z = 1e-5 (flow_p.py IC_z) is a uniform CO2 background (~1.1 g over the
    # domain); subtract each element's frame-1 (t = 1 s) mass so only injected CO2 counts.
    _, gas0, dis0 = masses(1)
    t, out, tot = [], [], []
    for k in range(1, nfr):
        Sg, gas, dis = masses(k)
        gas, dis = gas - gas0, dis - dis0
        mob = Sg > sgr
        t.append(600.0 * (k - 1) / 3600.0)
        out.append([gas[inB & mob].sum(), gas[inB & ~mob].sum(), dis[inB].sum(),
                    (gas + dis)[inB & seal].sum()])
        tot.append((gas + dis).sum())
    f.close()
    return np.array(t), np.array(out), np.array(tot)


# Flemisch et al. 2024 Fig 30 (left): experimental mean of dissolved CO2 in Box B,
# read off the plot by eye (log time axis) -- approximate, +-0.05 g std band.
EXP_T = np.array([3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 20.0, 40.0, 72.0, 100.0])
EXP_D = np.array([0.0, 0.05, 0.3, 0.55, 0.68, 0.72, 0.70, 0.68, 0.70, 0.75, 0.78, 0.80])

out_png = sys.argv[1]
runs = [a.split("=", 1) for a in sys.argv[2:]]
fig, axs = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
titles = ["mobile gaseous CO2", "immobile gaseous CO2", "dissolved CO2", "CO2 in the seal facies"]
axs[1, 0].fill_between(EXP_T, EXP_D - 0.05, EXP_D + 0.05, color="0.75", label="experiment (Fig 30, digitised)")
axs[1, 0].plot(EXP_T, EXP_D, "k-", lw=2)
for lab, run in runs:
    t, o, tot = box_b(run)
    i5, i72 = np.argmin(abs(t - 5.0)), np.argmin(abs(t - 72.0))
    print("%-22s total CO2 at 5 h %.2f g, 120 h %.2f g (injected %.2f g)"
          % (lab, tot[i5], tot[-1], INJECTED_G))
    print("%-22s Box B peak: mobile %.3f g @ %.1f h, immobile %.3f g, dissolved %.3f g @ %.1f h, seal %.3f g"
          % (lab, o[:, 0].max(), t[o[:, 0].argmax()], o[:, 1].max(), o[:, 2].max(),
             t[o[:, 2].argmax()], o[:, 3].max()))
    print("%-22s Box B @72 h (SRQ 4a-d): mobile %.4f  immobile %.4f  dissolved %.3f  seal %.4f g"
          % ((lab,) + tuple(o[i72])))
    for j, ax in enumerate(axs.ravel()):
        ax.plot(t, o[:, j], lw=1.8, label=lab)
for j, ax in enumerate(axs.ravel()):
    ax.set_title("Box B: " + titles[j], fontsize=10, loc="left")
    ax.set_xscale("log"); ax.set_xlim(1, 120)
    ax.set_xlabel("t [h]"); ax.set_ylabel("mass [g]")
    ax.grid(True, which="both", color="0.9", lw=0.6)
    ax.legend(fontsize=8)
fig.savefig(out_png, dpi=130)
print("wrote", out_png)
