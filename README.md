# Matbench Discovery Consensus Outliers: Magnetic Single-Point vs. Relaxation-Path Errors

An audit of the **5,861 consensus outliers (2.7%)** on the WBM unique-prototype test set (215,488 structures) where all top-10 released Matbench Discovery machine-learning interatomic potentials (MLIPs) disagree with the WBM formation energy by more than `0.1 eV/atom`.

> **Pre-registration provenance and verdicts upfront:** The rules in [`PREREGISTER.md`](PREREGISTER.md) were frozen on 2026-11-02 before any outcome was computed; the pre-registration was kept in a private research notebook and its original commit history is not part of this public repository. Under those frozen rules, **`H-path` is MIXED** (`48.7%` MACE-MPA-0 / `51.1%` ORB-v3 path-dominated, short of the `60%` threshold), and **`H-label` and `H-PES` are UNDETERMINED** by the pre-registered Alexandria energy-difference test because the copy check fired (`92.6%` of matched controls had `|E_Alexandria - E_WBM| < 1 meV/atom`, consistent with reuse). The spin-quenching evidence below combines a pre-specified magnetic-moment comparison with clearly labeled exploratory analyses (`E1` to `E5`). Removing the **entire 5,861-material flagged set** lowers top-10 MAE by a median of `41%` (`43%` for the best model), compared against a `46%` (`48%` best-model) heavy-tail ceiling when removing each model's own top-2.7% errors.

## Summary of Findings

1. **The 5,861 consensus outliers split roughly 50/50 between two error components** (CPU float64 single-point evaluations of `MACE-MPA-0` and `ORB-v3` on 11,722 WBM DFT-relaxed structures: 5,861 outliers and 5,861 matched controls, of which `4,721` matched on Tier-1 exact chemical system, `1,125` on Tier-2 magnetic-element set, and `15` on Tier-3 nearest composition; 95% bootstrap CIs from `results/tail_control_and_cis.json`, 5,000 draws, seed `20261207`):
   - **Magnetic single-point component (`51.3%` `[49.9%, 52.6%]` MACE / `48.9%` `[47.6%, 50.2%]` ORB of $O_m$):** The discrepancy is already present at the WBM DFT-relaxed geometry (`|s| >= |r|`). Among magnetic-element outliers, `60.3%` `[58.9%, 61.8%]` (MACE) / `58.1%` `[56.7%, 59.6%]` (ORB) are single-point dominated (`median |s| = 0.126` / `0.122 eV/atom`). Among non-magnetic outliers (`n = 828` MACE / `881` ORB), only `1.2%` `[0.5%, 2.1%]` / `0.0%` are single-point dominated (`median |s| = 0.016` / `0.007 eV/atom`, close to controls).
   - **Relaxation-path component (`48.7%` `[47.4%, 50.1%]` MACE, `2,631` materials / `51.1%` `[49.8%, 52.4%]` ORB, `2,839` materials):** Model and DFT agree at the DFT geometry (`|s| < |r|`), but the model relaxes the unrelaxed input into a different structure (**lower** in predicted energy for `61.8%` `[60.0%, 63.6%]` MACE / `67.0%` `[65.3%, 68.7%]` ORB, and **higher** for the remaining `38.2%` / `33.0%`, e.g., `wbm-1-5151` with `r = +0.29 eV/atom`). Whether DFT was trapped in a higher minimum or the MLIP found a spurious minimum remains open without new DFT runs.

2. **Pre-specified and exploratory magnetic-moment checks point toward DFT spin-state quenching in WBM** (structure-matched Alexandria PBE entries across a seeded random sample of 1,500 outliers and 1,500 matched controls):
   - **Reuse check (pre-specified):** `92.6%` of matched controls (`84.9%` of outliers) have Alexandria energies within `1 meV/atom` of WBM, consistent with reuse. Because Alexandria does not document per-entry provenance, we treat reported magnetic moments on these energy-matched entries as reflecting WBM's own DFT run.
   - **Pre-specified supporting moment check:** Across matched magnetic-element entries (`n = 1,174` outliers vs. `1,233` controls), median moment per magnetic atom is **`0.05 μB`** in outliers versus **`2.74 μB`** in controls (`65.4%` `[62.7%, 68.3%]` vs. `18.4%` `[16.3%, 20.6%]` below `0.5 μB` per magnetic atom; KS = `0.49`, `p = 3e-131`).
   - **Exploratory spin-quenching checks (`E2`, `E5`):** Restricting to energy-matched (`|ΔA| < 1 meV/atom`) magnetic-element entries (`E2`), **`73.5%` `[70.7%, 76.1%]` of outliers have no site moment >= 0.5 μB** versus **`17.4%` `[15.2%, 19.7%]` of matched controls** (dropping to `13.0%` `[8.1%, 17.8%]` vs. `16.7%` on recomputed entries). Across `928` Tier-1 chemical-system-matched magnetic pairs (`E5`), outlier-quenched / control-magnetic occurs in **`484` pairs vs. `34` reversed** (exact McNemar `p = 5e-103`).
   - **Exploratory recomputed subset (`E1`, non-random, `|ΔA| >= 1 meV/atom`, `n = 123` MACE / `117` ORB):** Where Alexandria differs from WBM by at least `1 meV/atom`, it finds a magnetic state (`95.9%` `[92.7%, 99.2%]` / `97.4%` `[94.0%, 100.0%]` magnetic) `0.215 eV/atom` lower than WBM, closing at least half of the model-to-WBM gap in `91.9%` `[87.0%, 95.9%]` / `93.2%` `[88.0%, 97.4%]` of cases (median `|model - Alexandria| = 0.045` / `0.042 eV/atom`). Because Alexandria recomputed `15.1%` of outliers versus `7.4%` of controls for undocumented reasons, `E1` is exploratory rather than confirmatory.

3. **Leaderboard impact and own-tail reference control across all 73 released models:**
   - **Rankings barely move:** Removing all 5,861 outliers leaves the F1 order nearly unchanged (**Kendall $\tau = 0.996$**, zero top-10 swaps, max rank change 1). Removing the non-circular holdout-defined outlier set (defined by models ranked 11 to 20, `5,660` structures) gives **Kendall $\tau = 0.993$** (only #9 and #10 swap).
   - **MAE drop relative to a heavy-tail control (`results/tail_control_and_cis.json`):** Removing *any* heavy-tailed 2.7% subset lowers MAE substantially, so the `43%` drop alone does not prove label errors. As a reference control, removing each model's **own top 2.7% (`5,861`) largest-error structures** drops the best model's MAE by **`48.4%`** `[47.6%, 49.2%]` (`0.0169 -> 0.0087 eV/atom`) and top-10 median MAE by **`46.2%`**. What separates top models from weaker models is how strongly that tail is *shared*: for ranks 1–10, the shared consensus set $O$ overlaps **`76.6%`** of each model's own top-2.7% tail and captures **`89.2%`** of the own-tail MAE drop (`41.4%` vs. `46.2%`; best model `43.4%` `[42.5%, 44.3%]`), whereas for ranks 41–73 consensus $O$ overlaps only **`39.3%`** of each model's own top-2.7% tail (`11.1%` vs. `18.9%`).

| Variant (73 released models) | Removed | Kendall $\tau$ (F1) | Top-10 positions changed | Best F1 | Best MAE (eV/atom) | Top-10 median rel. MAE drop | Ranks 41–73 median rel. MAE drop |
|---|---:|---:|---:|---:|---:|---:|---:|
| (i) Full WBM unique prototypes | 0 | n/a | n/a | 0.9349 | 0.0169 | n/a | n/a |
| (ii) Minus consensus outliers $O$ (top-10 defined) | 5,861 | 0.996 | 0 | 0.9448 | **0.0096** (`-43.4%`) | **41.4%** | 11.1% |
| (iii) Minus ranks 11–20 outliers (non-circular) | 5,660 | 0.993 | 2 (#9/#10) | 0.9467 | **0.0098** (`-42.0%`) | **40%**\* | 11% |
| *(Control)* Minus each model's own top-2.7% `\|err\|` | 5,861 / model | n/a | n/a | n/a | 0.0087 (`-48.4%`) | 46.2% | 18.9% |

*\*`40%` uses the sign-agnostic ranks 11–20 set in `results/ranking.csv` (`n = 5,660`); requiring all 10 models to err in the same direction (`n = 5,528` in `results/tail_control_and_cis.json`) gives `38.9%` top-10 median (`40.9%` `[40.0%, 41.8%]` best model).*

## Exploratory Follow-Up: Prioritized Rerun Manifest & MACE-MPA-0 Rattle Test

*All analyses in this section were added after `PREREGISTER.md` in response to discussion on [`janosh/matbench-discovery#430`](https://github.com/janosh/matbench-discovery/issues/430) and are strictly exploratory.*

1. **3-bucket starter manifest (`results/rerun_starter_manifest.csv.gz`, `results/manifest_summary.json`, `scripts/build_starter_manifest.py`):**
   Using an **all-10-models same-sign** counting rule across the 5,861 consensus outliers (`4,622` with all 10 top models `< -0.1 eV/atom`, `1,168` with all 10 `> +0.1`, `71` mixed sign; top-10 mean sign gives `4,669 / 1,192`, median gives `4,666 / 1,195`):
   - **Bucket A (`A_spin_quench_sp`, `n = 2,649`):** Magnetic single-point-lower candidates (`both MACE & ORB |s| >= |r|, s < 0`) for DFT rerun with careful spin initialization. Checked without any magnetic-element filter, all `2,649 / 2,649` fall inside the 15-element `MAG_15` set (`0` outside, including `0` among `Pr..Tm` / `Yb`, matching `MPRelaxSet.yaml`'s `_3` / `Yb_2` PAWs vs. full-valence `Ce, Eu, Gd, U, Np, Pu`). Among the `505` Bucket-A actinide (`U/Np/Pu`) outliers lacking any of `VASPIncarBase.yaml`'s 10 neutral `MAGMOM` keys (thus starting from `pymatgen`'s `0.6 μB` default in `sets.py`), energy-matched Alexandria entries (`|dA| < 1 meV/atom`) are `93.9%` (`124/132`) quenched (`< 0.5 μB`, median `0.059 μB`) vs. `5.1%` (`7/138`, median `4.97 μB`) in matched controls, and `15/17` (`88.2%`) recomputed `E1` cases recover a magnetic state closing `>= 50%` of the MACE gap (though training sparsity remains a caveat outside the Alexandria sample).
   - **Bucket B (`B_dft_suspect_relax_path`, `n = 1,973`: `1,589` mag, `384` non-mag):** DFT-suspect relaxation-path candidates (`priority_rank` `2,650..4,622`). Across the `311` non-magnetic `both_path r < 0` consensus outliers (`294` in Bucket B, `17` mixed-sign), two classes separate cleanly:
     - *WBM Step-5 expanded-volume cell blowups (`150/311 = 48.2%` vs. `6.4%` background; Step 5 = 5th iterative substitution round in Wang, Botti & Marques, npj Comput. Mater. 2021):* Initial unrelaxed structures (`2024-08-04-wbm-initial-atoms.extxyz.zip`) confirm these cells expanded during VASP relaxation (median `vol_init 25.1 -> vol_final 33.5 Å³/atom`; `78.7%` contain `Pb` [`4.24x`, `OR=7.65`, `p_bonf=6.3e-27`] or `In` [`4.64x`, `OR=7.35`, `p_bonf=7.0e-22`], Bonferroni over 85 elements). Including magnetic cases, `121` expanded-volume outliers (`sub_bucket = B1_expanded_vol_path_neg`) have median `vol_init 25.6 -> vol_final 39.3 Å³/atom` (e.g. `wbm-5-10448` `InNp2Pb`: `35.3 -> 695.9 Å³/atom`, `19.7x`), consistent with cell-relaxation / Pulay-stress blowups.
     - *Steps 1 to 4 non-magnetic `r < 0` (`161/311`):* Volumes stay normal (`19.2 -> 19.3 Å³/atom`), `Pb`/`In` vanish (`0.57x`/`0.56x`), and anion-rich compounds dominate over pure intermetallics (`0.36x`): oxides (`42.2%` vs. `13.0%`, `3.25x`, `OR=4.92`, `p_bonf=5.8e-19`), chalcogenides (`27.3%`, `1.98x`, `p_bonf=8.6e-5`), and halides (`26.7%`, `1.99x`, `p_bonf=1.1e-4`, Bonferroni over 15 families). Without new DFT, this subset could reflect either trapped VASP minima or spurious low-energy basins in the MLIP PES.
   - **Bucket C (`C_mlip_relax_failure`, `n = 1,168`: `557` mag, `611` non-mag; plus `71` in `D_mixed_sign`):** Skip DFT rerun. Both MACE (`median |s| = 0.016`) and ORB (`0.008 eV/atom`) confirm VASP's relaxed energy (`91.0%` both `|s| < 0.05`), while `91.5%` changed prototype and `80.4%` lowered space group during VASP relaxation (vs. `9.5%`/`6.1%` background) with low `e_above_hull` (median `0.146 eV/atom`).
   - **Comparison vs. rerunning all magnetic-element structures (cost & overlap):** Rerun-all-magnetic covers `101,899` structures (`47.3%` of WBM) under the 15-element set (`75,911` / `35.2%` under `VASPIncarBase.yaml`'s 10 neutral `MAGMOM` keys). On `87.1%` (`86.2%`) of those structures, all 10 top models already agree with WBM within `50 meV/atom` (committee agreement does not guarantee WBM DFT is correct given shared training data, but separates where models and WBM diverge). Buckets A + B cover `2.1%` of WBM (`4,622` structures) while catching `384` non-magnetic DFT-suspect structures (`1,378` missed by the 10-key set).

2. **Causal 3-seed rattle test on Bucket C (`results/rattle_test_results.csv.gz`, `results/rattle_test_summary.json`, `scripts/rattle_test.py`):**
   Scoped strictly to **`MACE-MPA-0`** (`ORB-v3` and other models were not tested), using the evaluation settings in `janosh/matbench-discovery` (`c70947f7fd176b8914b72c4ec9a974adfa3b4d50`, `models/mace/mace-mpa-0.yml`: `FIRE`, `FrechetCellFilter`, `max_force=0.05 eV/Å`, `max_steps=500`, `float64`) on `100` seeded Bucket-C structures (`50` non-mag + `50` mag from the `872` cases with `both |s| < 0.05` and `mace_r > 0.10`) plus `100` matched normal controls (`50 + 50`, `|mace_s|, |mace_r| < 0.05`, 3 seeds each):
   - Un-rattled baseline: `96%` converged early (median `24.5` steps) and `96%` stayed in the initial space group.
   - Tighter/longer un-rattled control (`fmax=0.01, steps=1000`): only **`10%`** `[5%, 16%]` drop `>= 0.10 eV/atom` (`11%` `[5%, 18%]` close `>= 50%` of `mace_r`; `11%` lower space group).
   - Atom rattle `0.05 Å` (3 seeds): **`50.0%`** `[41.3%, 58.7%]` mean single-draw drop `>= 0.10 eV/atom` (`50.3%` close `>= 50%` of `mace_r`; best-of-3: **`60%`** / **`61%`**).
   - Atom `0.05 Å` + `1%` cell strain (3 seeds): **`65.3%`** `[57.0%, 73.3%]` mean single-draw drop `>= 0.10 eV/atom` (`64.7%` `[56.3%, 73.0%]` close `>= 50%` of `mace_r`, `86.3%` lower space group, `0.67%` single-draw / `0%` best-of-3 rise `> 0.02`; best-of-3: **`73%`** `[64%, 81%]` drop `>= 0.10`, **`72%`** `[63%, 81%]` close `>= 50%`, `67%` close `>= 80%`). Magnetic and non-magnetic cases behave similarly (`66.7%` vs. `62.7%` single-draw closing `>= 50%`; `68.7%` vs. `62.0%` dropping `>= 0.10 eV/atom`). The remaining **`~35%`** single-draw (`28%` best-of-3) were not fixed by a small rattle.
   - Normal controls (`100` structures, `300` single draws): `88.7%` stay within `5 meV/atom` (`90.0%` within `20 meV/atom`), `0 / 300` rise by `> 20 meV/atom` (max increase `+4.5 meV/atom`), while `5.0%` of draws (`6 / 100` controls on best-of-3) drop `> 0.10 eV/atom` by breaking out of an unstable high-symmetry prototype (`spg 225` or `129`) where both WBM VASP and un-rattled MACE had remained stuck (e.g. `wbm-4-34595`, `wbm-2-27104`). Thus rattling fixes a majority of Bucket C but can also increase apparent error vs. WBM on symmetry-trapped WBM references.

## Related Work

- **Matbench Discovery error-consensus observation:** Riebesell et al. (*Nature Machine Intelligence* 2025, [doi:10.1038/s42256-025-01055-1](https://doi.org/10.1038/s42256-025-01055-1), [arXiv:2308.14920](https://arxiv.org/abs/2308.14920), Note S1.7 *"Largest Errors vs. DFT Hull Distance"*, Fig. S7) already observed on the 200 largest-error WBM structures that high-error points where models agree strongly may reflect failed DFT relaxations and suggested that ML model committees could cheaply screen databases for DFT errors. This audit extends that observation across all 215,488 unique-prototype structures and 73 released models, decomposing the consensus tail into magnetic single-point discrepancies and relaxation-path differences.
- **Cross-setting DFT mismatch:** Rosen et al. (Sept 2026, [arXiv:2609.33823](https://arxiv.org/abs/2609.33823), *Democratizing Atomistic Simulation Workflows for the AI Era with the Quantum Accelerator*) show on 100 WBM high-energy MD structures that evaluating foundation MLIPs against WBM's `MPRelaxSet` DFT settings rather than each MLIP's own training DFT settings (pseudopotentials, Hubbard U) inflates energy MAE substantially (e.g., `69.4 -> 19.8 meV/atom` for `PET-OMat-XL`). Our audit examines a complementary, within-setting source of error on relaxed WBM `unique_prototypes`.

## Instant Verification (Zero Dependencies)

Inspect the committed 11,722-entry flag table (`results/per_material_sp.csv.gz`), 73-model leaderboard (`results/ranking.csv`), tail-control JSON (`results/tail_control_and_cis.json`), and 5 concrete `wbm-*` examples using only Python's standard library:

```bash
python3 scripts/spot_check.py
```

## Caveats

- No new DFT calculations were run; direct energy comparisons against independent DFT cover only the non-random `E1` subset (`n = 123` / `117`).
- `max |site moment| < 0.5 μB` detects complete spin quenching, not low-spin vs. high-spin or ferro- vs. antiferromagnetic misassignments.
- The Alexandria analysis covers a seeded random sample of 1,500 outlier/control pairs, not all 5,861 outliers.
- The relaxation-path decomposition assumes the MP2020 energy correction is identical at the DFT-relaxed and model-relaxed structures.
- The `2023-12-13-wbm-summary.csv.gz` snapshot (Figshare file `64706751`) and `janosh/matbench-discovery` commit `c70947f7fd176b8914b72c4ec9a974adfa3b4d50` (2026-11-01) were used (matching the Matbench Discovery leaderboard snapshot at pre-registration time).

## Repository Contents

- `PREREGISTER.md`: Hypotheses, matching tiers, copy check, and decision rules preserved verbatim from 2026-11-02 *(note: line 6 references a private exploratory notebook entry prior to this public repository)*.
- `RESULTS_REPORT.md`: Complete pre-registered verdicts, tables (`E1` to `E5`), leaderboard and own-tail reference recomputation, deviations, and caveats.
- `VERIFY.md`: 5 concrete `wbm-*` examples and summary verification log.
- `scripts/`: Standalone Python scripts (`spot_check.py`, `tail_control_and_cis.py`, `build_inventory.py`, `download_preds.py`, `discovery_headroom.py`, `build_sets.py`, `single_points.py`, `alexandria_match.py`, `analyze.py`, `exploratory.py`, `build_starter_manifest.py`, `rattle_test.py`).
- `results/`: Compact JSON/CSV outputs (`results.json`, `exploratory.json`, `tail_control_and_cis.json`, `ranking.csv`, `build_sets.json`, `manifest_summary.json`, `rattle_test_summary.json`), `per_material_sp.csv.gz` (the 11,722-structure outlier and matched-control flag table), `rerun_starter_manifest.csv.gz` (the 3-bucket 5,861-row rerun manifest), and `rattle_test_results.csv.gz` (200-structure 3-seed MACE-MPA-0 rattle results).
- `requirements-mlip.txt`: Pinned Python 3.12 environment (`torch`, `mace-torch`, `orb-models`, `pymatgen`, `ase`).

## Full Reproduction (~20 min Compute on Apple M4 Pro CPU, After Input Acquisition)

All inputs are public: WBM summary `2023-12-13-wbm-summary.csv.gz` (Figshare `64706751`), `janosh/matbench-discovery` model YAMLs pinned at commit `c70947f7fd176b8914b72c4ec9a974adfa3b4d50` (2026-11-01), Materials Cloud WBM step archives (`2021.68` / `qp8qv-gry23`, 5 `.json.bz2` step files placed in `dl_mc_wbm/`), Figshare model predictions, and the Alexandria PBE OPTIMADE API. No raw data files are committed.

To recompute only the offline proportion bootstrap 95% CIs (requires only `numpy`; preserves the committed `tail_control` block in `results/tail_control_and_cis.json`):

```bash
python3 scripts/tail_control_and_cis.py
```

For the full end-to-end rebuild:

```bash
python3.12 -m venv .venv-mlip && source .venv-mlip/bin/activate
pip install -r requirements-mlip.txt

# 0. Acquire pinned Matbench Discovery YAMLs, WBM summary, 73 model predictions, and baseline reproduction table
mkdir -p work dl_discovery dl_mc_wbm
curl -sL -o wbm-summary.csv.gz https://api.figshare.com/v2/file/download/64706751
git clone --filter=blob:none --no-checkout https://github.com/janosh/matbench-discovery.git work/mbd
git -C work/mbd sparse-checkout set --no-cone 'models/**'
git -C work/mbd fetch --depth 1 origin c70947f7fd176b8914b72c4ec9a974adfa3b4d50
git -C work/mbd checkout FETCH_HEAD
python -I scripts/build_inventory.py work/mbd/models work/inventory.csv
python -I scripts/download_preds.py work/inventory.csv disc_url disc_size dl_discovery/
python -I scripts/discovery_headroom.py wbm-summary.csv.gz work/inventory.csv dl_discovery/ work/
# Also place the 5 Materials Cloud WBM step archives (record 2021.68 / qp8qv-gry23) into dl_mc_wbm/.

# 1. Build outlier and matched-control sets (~20 s)
python -I scripts/build_sets.py wbm-summary.csv.gz work/reproduction.csv dl_discovery/ dl_mc_wbm/ work/

# 2. Single-point energies at DFT geometry (~7 min MACE, ~11 min ORB, CPU float64)
OMP_NUM_THREADS=3 python -I scripts/single_points.py mace cpu float64 work/structures.jsonl.gz work/sp_mace.csv
OMP_NUM_THREADS=3 python -I scripts/single_points.py orb  cpu float64 work/structures.jsonl.gz work/sp_orb.csv

# 3. Query and structure-match Alexandria PBE (~3.5 min)
OMP_NUM_THREADS=1 python -I scripts/alexandria_match.py work/sets.csv work/structures.jsonl.gz dl_alexandria/ work/alexandria.csv 3

# 4. Pre-registered analysis, exploratory checks E1-E5, and own-tail control + CIs (~2 min)
python -I scripts/analyze.py wbm-summary.csv.gz work/reproduction.csv work/inventory.csv dl_discovery/ work/sets.csv work/sp_mace.csv work/sp_orb.csv work/alexandria.csv results/
python -I scripts/exploratory.py wbm-summary.csv.gz work/reproduction.csv dl_discovery/ results/per_material_sp.csv.gz work/alexandria.csv results/exploratory.json
python -I scripts/tail_control_and_cis.py --wbm wbm-summary.csv.gz --models-dir work/mbd/models --preds-dir dl_discovery/
```
