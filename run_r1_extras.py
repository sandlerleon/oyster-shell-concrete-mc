# -*- coding: utf-8 -*-
"""Revision R1 (Cambridge Materials: Circularity, CMO-2026-0020) additional analyses, on the same draws as the case tables (study(), seed 21, n = 3000):
 (1) restricted mean service life within the 100-year horizon, RMST_100 = E[min(L,100)], paired difference shell - OPC, and how often the
     non-inferiority decision rests on the damage-index tie-break (both mixes censored at 100 yr);
 (2) break-even shell haul distance: E_gate is linear in the haul distance d (only the shell term depends on it), so for each draw
     d*_0 = d + (E_OPC - E_shell)/(m_s EF_tr/1000) (no carbon advantage beyond it) and d*_5 with 0.95 E_OPC (5% cut).
Writes shell_cal/r1_extras.json."""
import json, numpy as np, calibrated as m

out = {}
q = lambda a: [float(np.percentile(a, p)) for p in (10, 50, 90)]
for case in "ABC":
    d = m.sample(case, 3000, 21); opc = m.evaluate(case, d, dict(path="OPC", sev=1, load=1)); res = {}
    for r in (0.10, 0.25, 0.50):
        for match in (False, True):
            sh = m.evaluate(case, d, dict(path="P1", r=r, d_um=30.0, match=match, sev=1, load=1), ref=opc)
            Ls, Lo = np.minimum(sh["L"], 100.0), np.minimum(opc["L"], 100.0)
            both = (sh["L"] >= 100) & (opc["L"] >= 100)
            ni = m.noninferior(sh, opc); adv = m.advantage(sh, opc, material=0.05)
            ms = sh["s"]; slope = ms * d["EF_tr"] / 1000.0          # kg CO2e per m3 per km
            ok = sh["matched"] & (ms > 0)
            d0 = d["dist_sh"] + (opc["E_gate"] - sh["E_gate"]) / slope
            d5 = d["dist_sh"] + (0.95 * opc["E_gate"] - sh["E_gate"]) / slope
            per100 = 100 * 100 * slope / opc["E_gate"]                # percentage points of OPC carbon per 100 km
            res[f"r{int(r*100)}_{'matched' if match else 'samewb'}"] = dict(
                rmst_opc=float(Lo.mean()), rmst_sh=float(Ls.mean()), d_rmst=float((Ls - Lo).mean()),
                d_rmst_ci=[float(x) for x in np.percentile([np.mean(np.random.default_rng(k).choice(Ls - Lo, len(Ls))) for k in range(400)], [2.5, 97.5])],
                p_opc_censored=float(np.mean(opc["L"] >= 100)), p_sh_censored=float(np.mean(sh["L"] >= 100)), p_both_censored=float(both.mean()),
                p_noninf=float(ni.mean()), p_noninf_via_tiebreak=float((ni & both).mean()), p_adv_mat=float(adv.mean()), p_adv_mat_via_tiebreak=float((adv & both).mean()),
                p_adv_mat_resolved=float((adv & ~both).mean()),
                dE_pct=q(100 * (sh["E_gate"] / opc["E_gate"] - 1)), haul_km=q(d["dist_sh"]),
                breakeven0_km=q(d0[ok]), breakeven5_km=q(d5[ok]), p_breakeven5_below_0=float(np.mean(d5[ok] < 0)), p_breakeven0_below_0=float(np.mean(d0[ok] < 0)),
                pp_per_100km=q(per100[ok]), matched_frac=float(np.mean(sh["matched"])))
    out[case] = res
json.dump(out, open("shell_cal/r1_extras.json", "w"), indent=1)
for c in out:
    for k, v in out[c].items():
        if k.startswith("r25") or k.startswith("r10"):
            print(c, k, {kk: (round(vv, 3) if isinstance(vv, float) else [round(x, 2) for x in vv]) for kk, vv in v.items()})
