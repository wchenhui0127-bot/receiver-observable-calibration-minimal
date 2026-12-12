# Receiver-Observable Calibration of Cooperative Trajectory Sets

**Chenhui Wang and Jianbo Feng** · Minimal reproducibility package v1.0.0

Recompute Tables I and II from the archived study aggregates and verify the independent empirical identities in Propositions 2 and 3. This workflow runs on a CPU. It requires no model weights, raw dataset, GPU, LaTeX or online service after dependency installation.

## Run

Use Python 3.12 and the pinned packages in `requirements.txt`. From the directory containing `reproduce.py`, run the following commands on Windows in PowerShell.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On macOS or Linux, run `python3.12 -m venv .venv` and substitute `.venv/bin/python` for the Windows Python path. The reference run used Python 3.12.16 on Windows. On a second run, pass `--out outputs-second` to preserve the first output. Use `python reproduce.py --verify-only` to check every distributed file against `CHECKSUMS.csv`. The inventory uses SHA-256 after normalizing CRLF to LF, so a text checkout on Windows remains verifiable.

## Expected results

| Held-out rotation | Pooled | Count only | Count and age |
|---|---:|---:|---:|
| A · four sites | 70.8% | 77.6% | 78.1% |
| B · six sites | 82.6% | 88.5% | 88.5% |

Each entry is the minimum of six site-equal whole-path coverage rates at the matched source budget. None reaches 90%. The adjusted Table II p-values are 0.25 for both contrasts in A and 0.0625 for both in B. The two printed 88.5% entries round to the same value. Their unrounded estimates are retained in the CSV output.

A successful run prints `PASS: 6 Table I rows, 4 Table II rows, 120 P2 identities, 4 P3 identities.` See `outputs/Table_I.csv`, `outputs/Table_II.csv` and their LaTeX rows. `table_checks.csv` records numeric differences and printed agreement. `identity_checks.csv` reports the maximum residual by rotation and proposition. The numerical tolerance for tables is 2 × 10⁻¹⁰ with zero relative tolerance. The printed rows must agree exactly.

## Inputs and calculations

- `data/A` and `data/B` contain the frozen study inputs for each rotation. `frontier_cells.csv` preserves the original rows with `scale == 1`, one per site, seed, replay and policy. `endpoint_site_effects.csv` preserves the site effects used in the original resampling sequence. `p2_masses.csv` supplies cut gaps, source and test width-weighted masses and the independently accumulated physical radius difference.
- The table code reproduces the original site aggregation, bootstrap sequence, paired site sign flips and Holm correction. `expected/` holds frozen numeric values and printed rows. Both tables are computed from `data/` before their values are compared with these references.
- P2 compares the test-radius difference with the sum of the source cut gaps times the source-to-test shifts in width-weighted mass. P3 compares the difference in the minimum coverage with the minimum of the pooled margins plus the paired coverage changes across the same six replays. P2 reads mass records. P3 reads coverage cells. Each is checked independently.
- `PROVENANCE.csv` identifies the source files, their digests and the functions or rows carried over. Source paths refer to the full reproducibility bundle with SHA-256 `7e51529e379f23acc2ffe97af6125f687f5a0ccae5a16fce59fb5f824fbd8877`.
- This release starts after forecasting, calibration and site-level aggregation. It does not train models, reconstruct individual trajectories, rerun replays, regenerate all figures or compile the manuscript. The inputs above come from the historical fits. Separate deterministic retraining matched across two full runs on the tested hardware and differed from historical worst coverage by up to 4.62 percentage points. That training experiment is outside the scope of this package.

## Citation and rights

See [CITATION.cff](CITATION.cff) for attribution and [LICENSE](LICENSE) for the rights notice. No blanket open-source license or dataset redistribution rights are granted. No raw datasets, checkpoint binaries, manuscript PDFs or private records are distributed.
