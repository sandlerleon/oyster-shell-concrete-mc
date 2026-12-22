# R1: total-order Sobol indices of the carbon change for the STRENGTH-MATCHED design (P1, r = 25%, 30 um, pavement), to complement the
# same-w/b indices of the manuscript (Figure 13).  Writes shell_cal/r1_sobol_A_matched.json.
import json, sys, calibrated as m
n = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
s = m.sobol("A", dict(path="P1", r=0.25, d_um=30.0, match=True), n=n, chunk=3000, n_boot=60)
json.dump(s, open("shell_cal/r1_sobol_A_matched.json", "w"))
e = s["dE"]; o = sorted(zip(e["ST"], e["names"], e["ST_ci"]), reverse=True)[:8]
for st, nm, ci in o: print(nm, round(st, 3), [round(x, 3) for x in ci])
