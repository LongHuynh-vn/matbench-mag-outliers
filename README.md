# Matbench Discovery Consensus Outliers: Magnetic Single-Point vs. Relaxation-Path Errors

A pre-registered benchmark-hygiene audit of the **5,861 consensus outliers (2.7%)** on the WBM unique-prototype test set (215,488 structures) where all top-10 released Matbench Discovery machine-learning interatomic potentials (MLIPs) disagree with the WBM formation energy by more than `0.1 eV/atom`.

> **Pre-registered verdicts upfront:** Under the frozen rules in [`PREREGISTER.md`](PREREGISTER.md), **`H-path` is MIXED** (`48.7%` MACE-MPA-0 / `51.1%` ORB-v3 path-dominated, short of the `60%` threshold), and **`H-label` and `H-PES` are UNDETERMINED** by the pre-registered Alexandria energy-difference test because the copy check fired (`92.6%` of matched controls had `|E_Alexandria - E_WBM| < 1 meV/atom`, consistent with reuse). The spin-quenching evidence below combines a pre-specified magnetic-moment comparison with clearly labeled exploratory analyses (`E1` to `E5`). The headline `41%` median relative MAE reduction across the top ten (`43%` for the best model) comes from removing the **entire 5,861-material flagged set** (both the magnetic single-point half and the relaxation-path half).

## Summary of Findings

1. **The 5,861 consensus outliers split roughly 50/50 between two error components** (CPU float64 single-point evaluations of `MACE-MPA-0` and `ORB-v3` on 11,722 WBM DFT-relaxed structures: 5,861 outliers and 5,861 matched controls, of which `4,721` matched on Tier-1 exact chemical system, `1,125` on Tier-2 magnetic-element set, and `15` on Tier-3 nearest composition):
   - **Magnetic single-point component (`48.9%` to `51.3%` of $O_m$):** The discrepancy is already present at the WBM DFT-relaxed geometry (`|s| >= |r|`). Among magnetic-element outliers, `58.1%` to `60.3%` are single-point dominated (`median |s| = 0.122` to `0.126 eV/atom`). Among non-magnetic outliers (`n = 828` MACE / `881` ORB), only `0.0%` to `1.2%` are single-point dominated (`median |s| = 0.007` to `0.016 eV/atom`, close to controls).
   - **Relaxation-path component (`48.7%` to `51.1%` of $O_m$, `2,629` to `2,841` materials):** Model and DFT agree at the DFT geometry, but the model relaxes the unrelaxed input into a lower-energy structure. Whether DFT was trapped in a higher minimum or the MLIP found a spurious minimum remains open without new DFT runs.

2. **Pre-specified and exploratory magnetic-moment checks point toward DFT spin-state quenching in WBM** (structure-matched Alexandria PBE entries across a seeded random sample of 1,500 outliers and 1,500 matched controls):
   - **Reuse check (pre-specified):** `92.6%` of matched controls (`84.9%` of outliers) have Alexandria energies within `1 meV/atom` of WBM, consistent with reuse. Because Alexandria does not document per-entry provenance, we infer that reported magnetic moments on these energy-matched entries reflect WBM's own DFT run.
   - **Pre-specified supporting moment check:** Across matched magnetic-element entries (`n = 1,174` outliers vs. `1,233` controls), median moment per magnetic atom is **`0.05 μB`** in outliers versus **`2.74 μB`** in controls (`65.4%` vs. `18.4%` below `0.5 μB` per magnetic atom; KS = `0.49`, `p = 3e-131`).
   - **Exploratory spin-quenching checks (`E2`, `E5`):** Restricting to energy-matched (`|ΔA| < 1 meV/atom`) magnetic-element entries (`E2`), **`73.5%` of outliers have no site moment >= 0.5 μB** versus **`17.4%` of matched controls** (dropping to `13.0%` vs. `16.7%` on recomputed entries). Across `928` Tier-1 chemical-system-matched magnetic pairs (`E5`), outlier-quenched / control-magnetic occurs in **`484` pairs vs. `34` reversed** (exact McNemar `p = 5e-103`).
   - **Exploratory recomputed subset (`E1`, non-random, `|ΔA| >= 1 meV/atom`, `n = 123` MACE / `117` ORB):** Where Alexandria differs from WBM by at least `1 meV/atom`, it finds a magnetic state (`95.9%` to `97.4%` magnetic) `0.215 eV/atom` lower than WBM, closing at least half of the model-to-WBM gap in `91.9%` to `93.2%` of cases (median `|model - Alexandria| = 0.042` to `0.045 eV/atom`). Because Alexandria recomputed `15.1%` of outliers versus `7.4%` of controls for undocumented reasons, `E1` is exploratory rather than confirmatory.

3. **Leaderboard impact across all 73 released models:**
   - **Rankings barely move:** Removing all 5,861 outliers leaves the F1 order nearly unchanged (**Kendall $\tau = 0.996$**, zero top-10 swaps, max rank change 1). Removing the non-circular holdout-defined outlier set (defined by models ranked 11 to 20) gives **Kendall $\tau = 0.993$** (only #9 and #10 swap).
   - **Top-model MAE is about 1.7x higher with the flagged set included:** Removing the full 5,861-material flagged set cuts the best model's MAE by **43%** (`0.0169 -> 0.0096 eV/atom`; `0.0098 eV/atom` non-circular). The median relative MAE reduction is **41%** across models ranked 1 to 10 (`40%` non-circular) versus **11%** across models ranked 41 to 73.

| Variant (73 released models) | Removed | Kendall $\tau$ (F1) | Top-10 swaps | Best F1 | Best MAE (eV/atom) | Top-10 median relative MAE drop |
|---|---:|---:|---:|---:|---:|---:|
| (i) Full WBM unique prototypes | 0 | n/a | n/a | 0.9349 | 0.0169 | n/a |
| (ii) Minus consensus outliers $O$ (top-10 defined) | 5,861 | 0.996 | 0 | 0.9448 | **0.0096** | **41%** |
| (iii) Minus ranks 11 to 20 outliers (non-circular) | 5,660 | 0.993 | 2 (#9/#10) | 0.9467 | **0.0098** | **40%** |

## Instant Verification (Zero Dependencies)

Inspect the committed 11,722-entry flag table (`results/per_material_sp.csv.gz`), 73-model leaderboard (`results/ranking.csv`), and 5 concrete `wbm-*` examples using only Python's standard library:

```bash
python3 scripts/spot_check.py
```

## Caveats

- No new DFT calculations were run; direct energy comparisons against independent DFT cover only the non-random `E1` subset (`n = 123` / `117`).
- `max |site moment| < 0.5 μB` detects complete spin quenching, not low-spin vs. high-spin or ferro- vs. antiferromagnetic misassignments.
- The Alexandria analysis covers a seeded random sample of 1,500 outlier/control pairs, not all 5,861 outliers.
- The relaxation-path decomposition assumes the MP2020 energy correction is identical at the DFT-relaxed and model-relaxed structures.

## Repository Contents

- `PREREGISTER.md`: Hypotheses, matching tiers, copy check, and decision rules preserved verbatim from before any outcome was computed *(note: line 6 references an earlier exploratory check `failure_scouting_wave2_20261102/lanes/materials.md` from a private lab notebook)*.
- `RESULTS_REPORT.md`: Complete pre-registered verdicts, tables (`E1` to `E5`), leaderboard recomputation, deviations, and caveats.
- `VERIFY.md`: 5 concrete `wbm-*` examples and summary verification log.
- `scripts/`: Standalone Python scripts (`spot_check.py`, `build_sets.py`, `single_points.py`, `alexandria_match.py`, `analyze.py`, `exploratory.py`, plus `download_preds.py` and `discovery_headroom.py` for acquiring public inputs).
- `results/`: Compact JSON/CSV outputs (`results.json`, `exploratory.json`, `ranking.csv`, `build_sets.json`) and `per_material_sp.csv.gz` (the 11,722-structure outlier and matched-control flag table with `s`, `t`, `r`, and Alexandria moments).
- `requirements-mlip.txt`: Pinned Python 3.12 environment (`torch`, `mace-torch`, `orb-models`, `pymatgen`, `ase`).

## Full Reproduction (~20 min Compute on Apple M4 Pro CPU, After Input Acquisition)

All inputs are public (WBM summary from `janosh/matbench-discovery`, Materials Cloud record `2021.68` / `qp8qv-gry23`, Figshare model predictions, and the Alexandria PBE OPTIMADE API). No raw data files are committed. The ~20-minute CPU runtime below assumes prepared public inputs (`wbm-summary.csv.gz`, `reproduction.csv`, `inventory.csv`, downloaded model predictions in `dl_discovery/` via `scripts/download_preds.py`, and WBM CSE archives in `dl_mc_wbm/`).

```bash
python -m venv .venv-mlip && source .venv-mlip/bin/activate
pip install -r requirements-mlip.txt

# 1. Build outlier and matched-control sets (~20 s)
python -I scripts/build_sets.py wbm-summary.csv.gz reproduction.csv dl_discovery/ dl_mc_wbm/ work/

# 2. Single-point energies at DFT geometry (~7 min MACE, ~11 min ORB, CPU float64)
OMP_NUM_THREADS=3 python -I scripts/single_points.py mace cpu float64 work/structures.jsonl.gz work/sp_mace.csv
OMP_NUM_THREADS=3 python -I scripts/single_points.py orb  cpu float64 work/structures.jsonl.gz work/sp_orb.csv

# 3. Query and structure-match Alexandria PBE (~3.5 min)
OMP_NUM_THREADS=1 python -I scripts/alexandria_match.py work/sets.csv work/structures.jsonl.gz dl_alexandria/ work/alexandria.csv 3

# 4. Pre-registered analysis and exploratory checks E1 to E5 (~1 min)
python -I scripts/analyze.py wbm-summary.csv.gz reproduction.csv inventory.csv dl_discovery/ work/sets.csv work/sp_mace.csv work/sp_orb.csv work/alexandria.csv results/
python -I scripts/exploratory.py wbm-summary.csv.gz reproduction.csv dl_discovery/ results/per_material_sp.csv.gz work/alexandria.csv results/exploratory.json
```
