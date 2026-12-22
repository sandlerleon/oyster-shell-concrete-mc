# R1 Figure S1: (a) carbon change vs shell haul distance (pavement draws, seed 21, n = 3000; E_gate is linear in the haul distance, so each draw is
# extrapolated exactly); (b) carbon change of the strength-matched 25% mix against the sampled k_f.  Writes shell_cal/figS1_breakeven.png.
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, calibrated as m
d = m.sample("A", 3000, 21); opc = m.evaluate("A", d, dict(path="OPC"))
dist = np.linspace(0, 3000, 61)
fig, ax = plt.subplots(1, 2, figsize=(10, 4.0))
for (r, match, col, lab) in [(0.25, False, "#1f5fa8", "25%, same w/b"), (0.25, True, "#d1495b", "25%, strength-matched"), (0.50, True, "#edae49", "50%, strength-matched")]:
    sh = m.evaluate("A", d, dict(path="P1", r=r, d_um=30.0, match=match), ref=opc); ok = sh["matched"]
    slope = sh["s"] * d["EF_tr"] / 1000.0
    E = sh["E_gate"][ok, None] + slope[ok, None] * (dist[None, :] - d["dist_sh"][ok, None])
    v = 100 * (E / opc["E_gate"][ok, None] - 1); p10, p50, p90 = np.percentile(v, [10, 50, 90], axis=0)
    ax[0].plot(dist, p50, color=col, lw=2, label=lab); ax[0].fill_between(dist, p10, p90, color=col, alpha=0.15)
    if r == 0.25 and match:
        dE = 100 * (sh["E_gate"] / opc["E_gate"] - 1)
        ax[1].scatter(d["kf"][ok], dE[ok], s=4, alpha=0.35, color=col)
ax[0].axhline(-5, ls="--", color="k", lw=1); ax[0].axhline(0, color="k", lw=0.6)
ax[0].axvspan(30, 600, color="grey", alpha=0.12); ax[0].text(40, 18, "sampled haul range\n(30–600 km)", fontsize=8)
ax[0].set_xlabel("Shell haul distance (km)"); ax[0].set_ylabel("Embodied-carbon change vs OPC (%)"); ax[0].set_title("(a) Carbon change against haul distance", fontsize=10, loc="left")
ax[0].legend(fontsize=8, loc="lower right", frameon=False)
ax[1].axhline(-5, ls="--", color="k", lw=1); ax[1].axhline(0, color="k", lw=0.6)
ax[1].set_xlabel("Filler strength efficiency k_f (sampled)"); ax[1].set_ylabel("Embodied-carbon change vs OPC (%)")
ax[1].set_title("(b) 25%, strength-matched: carbon change against k_f", fontsize=10, loc="left")
for a in ax: a.grid(alpha=0.3); a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig("shell_cal/figS1_breakeven.png", dpi=300)
