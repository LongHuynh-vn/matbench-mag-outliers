# Pre-registration: Matbench Discovery magnetic consensus outliers

Frozen 2026-11-02, before any outcome below was computed. Any later change is listed in `RESULTS_REPORT.md` under
"Deviations".

## Background (already known; from `failure_scouting_wave2_20261102/lanes/materials.md`, CHECKED there)

- **Consensus outliers.** On the WBM test set (215,488 unique prototypes), 5,861 materials (2.7%) are missed by
  *every* one of the top-10 released models by more than 0.1 eV/atom in formation energy.
  - They carry 45% of the best model's absolute error.
  - 82% contain a magnetic element, against 46% of the rest.
  - In 80% of cases the models predict an energy *below* DFT.
- **Structures often agree.** 35% of the outliers have a model-relaxed structure within 0.02 RMSD of the DFT
  structure.

**Expectation:** a benchmark-hygiene finding, not a method.

## Frozen definitions

- **Label and set.** The label is `e_form_per_atom_mp2020_corrected` from `2023-12-13-wbm-summary.csv.gz`, rounded to
  3 decimals as the leaderboard does. The set is `unique_prototype == True`.
- **Top-10.** The first 10 rows of the scout's `reproduction.csv`, i.e. the leaderboard F1 order of the 73 released
  models.
- **Outlier set O.** Materials where all 10 top models have |pred − label| > 0.1 eV/atom. Expected n = 5,861.
- **Magnetic elements** (as in the scout): V Cr Mn Fe Co Ni Cu Mo W Ce Eu Gd U Np Pu.
- **Matched controls C.** Each outlier gets one non-outlier unique-prototype control, drawn without replacement with
  `numpy` seed 0. The matching tiers are tried in order:
  1. the same chemical system (element set);
  2. the same set of magnetic elements and the same number of elements;
  3. the nearest remaining material by L1 distance in element-fraction space.

  The tier of each match is reported.
- **DFT-relaxed structures and energies.** These come from the original WBM `ComputedStructureEntry` files on Materials
  Cloud (record 2021.68, `records/qp8qv-gry23`, md5-checked).
  - Entry `k` of `step_s.json.bz2` maps to `wbm-s-(k+1)`, as in matbench-discovery's `compile_wbm_test_set.py`.
  - An entry is used only if its composition equals the summary formula and its energy equals
    `uncorrected_energy_from_cse` within 1e-3 eV. Failures are dropped and counted.

## Data availability for test (a)

**This was checked before freezing.** The public WBM release has no magnetic moments.

- The five Materials Cloud step files have empty `data` and empty site `properties`. Step 5 was checked exhaustively;
  steps 1–4 are checked in the analysis script.
- `summary.txt.bz2` holds only composition, n_sites, volume, energy, e_form, e_hull and gap.
- The matbench-discovery figshare CSEs also have no magmoms (scout, CHECKED).

So **test (a) cannot run as written.** It is replaced by a pre-specified proxy, **(a′)**, which uses the per-site
magnetic moments of *structure-matched* entries in Alexandria (PBE, MP-compatible settings, from the same group as WBM).

**Limit of the proxy:** Alexandria moments describe Alexandria's DFT run, not WBM's. (a′) can therefore show whether a
lower-energy DFT state *exists* for the same structure, and whether that state is magnetic. It cannot read WBM's own
spin state. **Exception:** if Alexandria turns out to be a copy of WBM (see the copy check under (c)), then its moments
*are* WBM's moments, and (a′) becomes test (a).

## Hypotheses

- **H-label.** The WBM DFT label is not the ground state of that structure. The prime suspect is a metastable spin
  state; other DFT convergence artifacts also count. The models are closer to the true PBE(+U) energy.
- **H-path.** DFT and the models agree on the energy of the DFT-relaxed structure. The models' error comes from relaxing
  the unrelaxed input into a *different* (lower) structure.
- **H-PES.** The models' potential-energy surface is wrong for these compounds: they disagree with converged DFT on the
  *same* structure.

## Tests

### (b) Single points at the DFT geometry

**Models and setup**

| Model | Checkpoint | Notes |
|---|---|---|
| MACE-MPA-0 | `mace_mp(model="medium-mpa-0")`, the checkpoint behind the `mace-mpa-0` leaderboard entry | float32 on MPS; float64 on CPU for a 200-structure precision check |
| ORB-v3 | `orb_v3_conservative_inf_mpa`, the checkpoint in the leaderboard's `orb-v3.yml` | float32-high |

- **Structures:** all outliers O and all controls C, on the DFT-relaxed WBM structures.
- **Precision check:** a 200-structure CPU float64 run. If the median |Δ| exceeds 2 meV/atom, MPS results are replaced
  by CPU.

**Per-material quantities** for model m (eV/atom, N = number of atoms):

| Quantity | Formula | Meaning |
|---|---|---|
| s_i | (E_sp − E_DFT) / N | Error at the DFT geometry. Equals e_form_sp − e_form_DFT, because the MP2020 correction and elemental references are identical for the same structure |
| t_i | e_form_pred_released − label | The released total error |
| r_i | t_i − s_i | The relaxation-path part. It assumes the MP2020 correction is unchanged between the model-relaxed and DFT structures, which holds for composition-based corrections |

**Pipeline check:** the median |s| on controls must be ≤ 0.03 eV/atom. Otherwise the energy scale is incompatible and
(b) is reported as uninformative.

**Analysis set O_m:** outliers on which model m is itself wrong by more than 0.1 eV/atom, with the same sign as the
top-10 mean error. Its coverage of O is reported.

- An outlier is **SP-dominated** if |s_i| ≥ |r_i|.
- Otherwise it is **path-dominated**.

### (c) and (a′) Alexandria cross-check

**Sample:** a random 1,500 outliers (seed 0) and their 1,500 matched controls. The sample size is fixed by the cost of
OPTIMADE requests.

**Matching**

- Query `https://alexandria.icams.rub.de/pbe/v1/structures` by `chemical_formula_reduced`.
- Match the WBM DFT-relaxed structure against every Alexandria entry with pymatgen
  `StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5, primitive_cell=True, scale=True)`.
- If several entries match, keep the lowest-energy one.

**Quantities**

- ΔA_i = E_alex/N_alex − E_WBM/N, using uncorrected energies (`_alexandria_energy`, `uncorrected_energy_from_cse`).
- Model vs Alexandria: s_i − ΔA_i.
- Alexandria per-site moments: max |moment|, and total |moment| per magnetic-element atom.

**Copy check:** if ≥ 90% of matched controls have |ΔA| < 1e-3 eV/atom, Alexandria is treated as a *copy* of WBM.
Then ΔA is uninformative for H-label vs H-PES, and the moments are WBM's own, so (a′) becomes test (a).

**Secondary:** the lowest Alexandria energy at the same reduced formula, any structure.

**MP is skipped** (no API key in this environment).

## Decision rules (frozen)

### H-path, from (b)

H-path is judged across both models.

- **SUPPORTED** if, for **both** models, ≥ 60% of O_m are path-dominated **and** the median |s_i| on O_m is
  < 0.05 eV/atom.
- **REFUTED** if, for **both** models:
  - ≥ 60% of O_m are SP-dominated;
  - the median |s_i| on O_m is ≥ 0.1 eV/atom; and
  - the median |s_i| on controls is < 0.02 eV/atom.
- **Otherwise MIXED.** The path-dominated and SP-dominated shares are then reported, and the remaining two rules are
  applied to the SP-dominated part.

### H-label vs H-PES, from (c)/(a′)

**Analysis set:** SP-dominated outliers (under MACE-MPA-0, with ORB-v3 reported alongside) that have a
structure-matched Alexandria entry.

**Control baseline:** ΔA is measured relative to the control median, ΔA* = ΔA − median_C(ΔA). The controls' median
|ΔA| and IQR are reported.

The rules need at least 50 matched SP-dominated outliers. Below that, H-label vs H-PES is **UNDETERMINED** by (c),
and the report states only the indirect evidence, marked INFERRED.

| Verdict | Condition |
|---|---|
| **H-label SUPPORTED** | The median ΔA* ≤ −0.05 eV/atom **and** ≥ 50% satisfy ΔA*_i ≤ 0.5·s_i. The second condition means Alexandria's independent DFT closes at least half of the model–WBM gap, given s_i < 0 |
| **H-PES SUPPORTED** | The median \|ΔA*\| ≤ 0.02 eV/atom **and** ≥ 70% satisfy \|ΔA*_i\| < 0.5·\|s_i\|. This means a second DFT run reproduces WBM and the models are still off |
| **Otherwise** | Both are reported as **PARTIAL**, with the shares |

If the copy check fires, both H-label and H-PES are UNDETERMINED by ΔA.

**Spin sub-claim (only if H-label is SUPPORTED or PARTIAL).** Take the label-consistent outliers
(ΔA*_i ≤ 0.5·s_i and ΔA*_i ≤ −0.05).

- The artifact is called **spin-related** if ≥ 70% of them contain a magnetic element **and** have an Alexandria site
  with |moment| ≥ 0.5 μB, while the matched controls show that combination at a rate at least 20 pp lower.
- Otherwise it is called **not spin-specific**.

### Supporting checks (reported, not decisive)

- s_i on outliers without magnetic elements (about 18% of O). A similar gap there argues against spin as the whole
  explanation.
- Distribution of moments, outliers vs controls, among matched entries containing magnetic elements: a KS test, and the
  median difference in moment per magnetic atom.

## Ranking analysis (pre-specified)

For all 73 models, F1, MAE and their leaderboard rank are computed on four sets:

| Set | What is removed | Status |
|---|---|---|
| (i) | Nothing: the full unique-prototype set (reproduces the leaderboard) | Primary |
| (ii) | The consensus outliers O (defined by the top-10) | Primary |
| (iii) | Outliers defined instead by models ranked 11–20 (all 10 off by > 0.1) | Non-circular variant |
| (iv) | Nothing; Alexandria-matched outliers get the label + ΔA* (e_form) and e_hull + ΔA* (fixed MP hull) | Exploratory "relabel" variant, only if (c) finds systematic ΔA* < 0; covers only the matched sample |

Removing O is partly circular: O is defined by the top-10, so removing it favours them.

**Reported:** Kendall τ between the F1 rankings of (i) and each other set, and the number of top-10 positions that
change.

## Resource rules

- At most 4 CPU threads, under `nice -n 10`.
- One MPS process at a time.
- Check `uptime` before heavy steps, and wait if the 1-minute load is above 16.
- No Quantum ESPRESSO runs.
- Downloads go into fresh directories, and Python that reads them runs with `-I`.
