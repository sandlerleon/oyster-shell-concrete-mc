# -*- coding: utf-8 -*-
"""Multi-study experimental benchmark dataset for shell-cement composites (revision R1).

    python export_benchmark_data.py  ->  benchmark_data/shell_strength_benchmark.csv

One row per published mix: source, role in the study, the observed 28-day compressive strength relative to the study's own control, how that value was
obtained, and the mix properties used by the model (measured or assumed, as flagged). The relative strengths are checked against the values the analysis
actually used (shell_out/validation.json, written by validate_independent.py), so the file cannot drift from the results."""
import csv
import json
import os

ROWS = [
    # study, role, source, location, shell, system, mix, r, d_um, d_basis, B, w, binder_basis, obs_MPa, control_MPa, rel, basis, note
    ("Abbas and Kudukkan 2025", "calibration", "Constr Mater 5(4):82, doi:10.3390/constrmater5040082", "text and reported moduli of elasticity",
     "scallop", "concrete", "S0F15", 50 / 350, 90.0, "reported median", 350.0, 160.0, "reported", "", "", 1.00, "read from text (\"almost the same\" as control)", ""),
    ("Abbas and Kudukkan 2025", "calibration (held out of the fit)", "Constr Mater 5(4):82, doi:10.3390/constrmater5040082", "reported moduli of elasticity",
     "scallop", "concrete", "S15F15", 95 / 350, 64.0, "reported median", 350.0, 160.0, "reported", "", "", (1 - 0.07) ** 2,
     "derived from modulus ratio via E proportional to sqrt(f_c)", "modulus about 7% below control"),
    ("Abbas and Kudukkan 2025", "calibration", "Constr Mater 5(4):82, doi:10.3390/constrmater5040082", "text",
     "scallop", "concrete", "S30F15", 140 / 350, 55.0, "reported median", 350.0, 160.0, "reported", "", "", 0.75, "read from text (\"nearly 25% reduction\")", ""),
    ("Kwon and Wang 2024", "independent test", "Buildings 14:1578, doi:10.3390/buildings14061578", "Tables 1 and 3",
     "oyster", "mortar", "OSP15", 0.15, 30.0, "assumed (not reported)", 568.16, 284.08, "reported", 32.1, 49.2, 32.1 / 49.2, "measured strengths", ""),
    ("Kwon and Wang 2024", "independent test", "Buildings 14:1578, doi:10.3390/buildings14061578", "Tables 1 and 3",
     "oyster", "mortar", "OSP30", 0.30, 30.0, "assumed (not reported)", 568.16, 284.08, "reported", 21.1, 49.2, 21.1 / 49.2, "measured strengths", ""),
] + [
    ("Abinaya et al., as transcribed by Kim and Lee 2023", "independent test (secondary source)", "Buildings 13:3078, doi:10.3390/buildings13123078", "Table A1",
     "oyster", "concrete", nm, r, 30.0, "assumed (not reported)", 400.0, 160.0, "assumed (w/b 0.40 reported)", mpa, 38.0, mpa / 38.0, "measured strengths (secondary transcription)", "")
    for nm, r, mpa in (("r2.5", 0.025, 40.0), ("r5", 0.05, 42.0), ("r7.5", 0.075, 40.0), ("r10", 0.10, 39.5))
] + [
    ("De Dios-Suarez et al. 2026", "independent test", "Materials 19(8):1656, doi:10.3390/ma19081656", "Table 2",
     "oyster (untreated CaCO3)", "mortar 1:4", nm, 0.10, d, "sieve aperture", 2100.0 / 5.68, 0.68 * 2100.0 / 5.68, "derived from mix ratio (w/c 0.68)",
     mpa, 13.6, mpa / 13.6, "measured strengths", "10 wt% of cement interpreted as replacement")
    for nm, d, mpa in (("0.14 mm", 140.0, 14.1), ("0.17 mm", 170.0, 13.3), ("0.25 mm", 250.0, 13.6), ("0.42 mm", 420.0, 13.8), ("0.84 mm", 840.0, 12.0))
]
HEAD = ["study", "role", "source", "source_location", "shell", "system", "mix", "replacement_fraction_of_binder", "particle_size_um", "particle_size_basis",
        "binder_kg_m3", "water_kg_m3", "binder_water_basis", "strength_MPa", "control_strength_MPa", "relative_strength_28d", "observation_basis", "note"]

KEY = {"Abbas": "ABBAS", "Kwon": "KWON", "Abinaya": "ABIN", "De Dios": "MEX"}

if __name__ == "__main__":
    used = json.load(open("shell_out/validation.json"))["datasets"]
    for row in ROWS:
        ds = used[[v for k, v in KEY.items() if row[0].startswith(k)][0]]
        item = [i for i in ds["items"] if i["name"] == row[6]][0]
        assert abs(item["observed"] - row[15]) < 1e-9 and abs(item["r"] - row[7]) < 1e-9 and item["d_um"] == row[8], row[6]
        assert abs(ds["B"] - row[10]) < 1e-9 and abs(ds["w"] - row[11]) < 1e-9, row[6]
    os.makedirs("benchmark_data", exist_ok=True)
    with open("benchmark_data/shell_strength_benchmark.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(HEAD)
        for row in ROWS:
            wr.writerow([("%.6g" % x) if isinstance(x, float) else x for x in row])
    print("wrote benchmark_data/shell_strength_benchmark.csv:", len(ROWS), "mixes, all equal to the values used in shell_out/validation.json")
