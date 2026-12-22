# Multi-study experimental benchmark dataset for shell-cement composites

`shell_strength_benchmark.csv` holds the 14 published mixes against which the strength model is calibrated and tested: 3 from one study used for
calibration, and 11 from three further studies used for independent testing. Each mix's value is the 28-day compressive strength relative to its own
study's control.

| Study | Role | Mixes |
|---|---|---|
| Abbas and Kudukkan (2025), scallop shell, concrete | calibration (S15F15 held out of the fit) | 3 |
| Kwon and Wang (2024), oyster-shell powder, mortar | independent test | 2 |
| Abinaya et al., as transcribed in Kim and Lee (2023), oyster shell, concrete | independent test, secondary source | 4 |
| De Dios-Suárez et al. (2026), untreated oyster-shell CaCO₃, mortar | independent test | 5 |

These are values extracted from published papers, not a standardized benchmark. The `*_basis` columns flag what each paper reported and what the study
assumed or derived:
- the Abbas values are read from the text, or derived from moduli;
- the particle sizes for Kwon and for Abinaya are assumed;
- the Abinaya binder content is assumed;
- for De Dios-Suárez the replacement is interpreted from "10 wt% of cement" and the particle size from the sieve aperture.

Cite the original studies when using the data. Regenerate and check the file with `python export_benchmark_data.py`; it asserts that every value equals the
one the analysis used (`shell_out/validation.json`).
