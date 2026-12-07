# Results: Matbench Discovery magnetic consensus outliers

Rules: [`PREREGISTER.md`](PREREGISTER.md), frozen and committed (be21ca3) before any outcome was computed.
Every number below is in `results/results.json` (pre-registered) or `results/exploratory.json` (EXPLORATORY).

## Bottom line

This is a **benchmark-hygiene finding, not a research lead.** The 5,861 consensus outliers split into two halves of
roughly equal size.

1. **The magnetic half carries the error at the DFT geometry.** In these materials the models disagree with the WBM
   energy even at the DFT-relaxed structure. All the evidence points to a **DFT spin-state label artifact**:
   - **WBM's own DFT run is spin-quenched far more often.** 73.5% of the magnetic outliers have no site moment above
     0.5 μB, against 17.4% of matched controls.
   - **Matched pairs agree.** In the same chemical system, the outlier is quenched and its control is not in 484 pairs;
     the reverse happens in 34.
   - **Independent recomputations find the lower energy.** Where Alexandria recomputed an outlier itself, it finds a
     *magnetic* state 0.21 eV/atom lower than WBM, within 0.04 eV/atom of what MACE-MPA-0 and ORB-v3 predict.
2. **The other half are relaxation-path cases.** Model and DFT agree at the DFT geometry, but the model relaxes the
   unrelaxed input to a lower structure. This half includes essentially all outliers without magnetic elements. I did
   not test whether DFT got stuck or the model has a spurious minimum.

**The frozen verdicts are weaker than this story,** because Alexandria turned out to be a copy of WBM for most entries:

- H-path is **MIXED**.
- H-label and H-PES are **UNDETERMINED** by the pre-registered energy test.

The spin-artifact reading rests on the pre-specified supporting moment check plus exploratory analyses (E1–E5).

**The leaderboard ranking is robust; the absolute numbers are not.**
- Removing the outliers leaves the F1 ranking of all 73 models almost unchanged: Kendall τ = 0.996, the top-10 is
  unchanged, and no model moves more than one place. The non-circular variant gives the same picture.
- But the best model's MAE drops by 43%, from 0.0169 to 0.0096 eV/atom.
- The outliers make up 41% of the MAE of top-10 models, against 11% for models ranked 41 and below.

## Verdicts (frozen rules)

| Hypothesis | Verdict | Deciding numbers |
|---|---|---|
| H-path (relaxation path) | **MIXED** | Path-dominated share of O_m: 48.7% (MACE-MPA-0) / 51.1% (ORB-v3), short of the 60% needed for SUPPORTED. The median \|s\| on O_m is 0.101 / 0.095, not below 0.05. The SP-dominated share is 51.3% / 48.9%, short of the 60% needed for REFUTED |
| H-label (DFT label artifact) | **UNDETERMINED** by ΔA | Copy check fired: 92.6% of matched controls have \|E_Alexandria − E_WBM\| < 1 meV/atom (threshold 90%) |
| H-PES (model energy-surface error) | **UNDETERMINED** by ΔA | Same reason |
| Spin sub-claim | Not applicable | It needs H-label SUPPORTED or PARTIAL |

**Why the copy check matters.** Without it, the frozen H-PES rule would have *fired spuriously*. 84% of the
SP-dominated matched outliers satisfy |ΔA*| < 0.5|s|, but only because ΔA ≡ 0 for copied entries. This is exactly the
failure the check was written to catch.

**What the copy check buys.** Once it fires, the pre-registration turns proxy (a′) into test (a): the Alexandria moments
of copied entries are WBM's own. I infer this from the identical energies; Alexandria does not document it.

## Test (b): single points at the DFT geometry

Both models were run on the CPU in float64, on 11,722 WBM DFT-relaxed structures (5,861 outliers + 5,861 controls).

**Quantities** (eV/atom):

| Symbol | Meaning |
|---|---|
| s | (E_sp − E_DFT)/N, the error at the DFT geometry |
| t | The released total error |
| r | t − s, the relaxation-path part |

**Analysis set.** O_m is the set of outliers on which the model itself is off by more than 0.1 eV/atom, in the
consensus direction.

| | MACE-MPA-0 | ORB-v3 |
|---|---|---|
| Pipeline check: median \|s\| on controls (≤ 0.03 required) | 0.0138 ✓ | 0.0082 ✓ |
| O_m size (coverage of O) | 5,398 (92.1%) | 5,559 (94.9%) |
| Median t on O_m | −0.195 | −0.196 |
| Median s on O_m / median \|s\| | −0.098 / 0.101 | −0.094 / 0.095 |
| Median r on O_m / median \|r\| | −0.043 / 0.097 | −0.046 / 0.105 |
| Share SP-dominated (\|s\| ≥ \|r\|) | 51.3% | 48.9% |
| Share of O_m's absolute error present at the DFT geometry | 48.6% | 45.7% |
| **Magnetic-element outliers**: SP-dominated share, median \|s\| | **60.3%, 0.126** | **58.1%, 0.122** |
| **Non-magnetic outliers** (n = 828 / 881): SP-dominated share, median \|s\| | **1.2%, 0.016** | **0.0%, 0.007** |
| Median max force at the DFT structure, outliers vs controls (eV/Å) | 0.23 vs 0.10 | 0.16 vs 0.06 |

**What this shows**

- The two models agree closely.
- About half of the outlier error is already present at the DFT geometry, and that half is **entirely in compounds
  with magnetic elements**.
- In non-magnetic outliers, the models reproduce the WBM energy at the DFT structure: median |s| is 7–16 meV/atom, close
  to the controls. Their error comes entirely from relaxing into a different, lower structure.

## Test (a)/(a′) and (c): Alexandria (1,500 outliers + 1,500 matched controls)

**Matching**

- 93.4% of the sampled outliers and 98.7% of the controls have a structure-matched Alexandria PBE entry.
- Matching used `StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)` on the reduced formula, through OPTIMADE.

**Energy difference ΔA = E_Alexandria − E_WBM** (eV/atom, uncorrected)

| | Controls (n = 1,480) | Outliers (n = 1,401) |
|---|---|---|
| \|ΔA\| < 1 meV (copy of WBM) | 92.6% | 84.9% |
| Median ΔA | 0.000 | 0.000 |
| ΔA ≤ −0.05 | 1.1% | 11.8% |
| Secondary: lowest Alexandria polymorph at the same formula, minus WBM: median | 0.000 | −0.163 |
| Secondary: the same, share ≤ −0.05 | 26.2% | 61.3% |

**WBM's DFT magnetic state.** The pre-specified supporting check uses the Alexandria moments of matched entries
containing magnetic elements.

| | Outliers (n = 1,174) | Controls (n = 1,233) |
|---|---|---|
| Median moment per magnetic-element atom (μB) | **0.05** | **2.74** |
| Share with < 0.5 μB per magnetic atom | 65.4% | 18.4% |
| KS statistic, p | 0.49, p = 3e-131 | |

## Exploratory follow-ups (not pre-registered; added after the copy check fired)

Script: `scripts/exploratory.py`. A material is called **quenched** if no site in its matched Alexandria entry has
|moment| ≥ 0.5 μB.

### E1. Applying the frozen ΔA rule only where Alexandria is an independent recomputation (|ΔA| ≥ 1 meV)

| SP-dominated outliers with a recomputed Alexandria entry | MACE-MPA-0 (n = 123) | ORB-v3 (n = 117) |
|---|---|---|
| Median ΔA* (Alexandria − WBM) | **−0.215** | **−0.215** |
| Median s (model − WBM) | −0.166 | −0.160 |
| Share where Alexandria closes ≥ half the model–WBM gap (frozen H-label criterion; ≥ 50% needed) | **91.9%** | **93.2%** |
| Share "PES-like" (frozen H-PES criterion; ≥ 70% needed) | 8.1% | 6.8% |
| Median model − Alexandria / median \|·\| | +0.036 / 0.045 | +0.033 / 0.042 |
| Share where the Alexandria entry is magnetic (max moment ≥ 0.5 μB) | 95.9% | 97.4% |

**Reading.** On this subset, the frozen rule would give **H-label SUPPORTED**, and the recomputed state is almost always
magnetic.

**Caveats**

- **The subset is not random.** Alexandria recomputed 15.1% of the matched outliers but only 7.4% of the controls, for
  reasons it does not document.
- **The models are not exactly right either.** They sit slightly *above* the recomputed DFT.

### E2. WBM's own DFT state is quenched far more often in outliers

Restricted to magnetic-element materials with a copied entry:

| | Quenched outliers | Quenched controls |
|---|---|---|
| Copied entries (WBM's own state) | **73.5%** | **17.4%** |
| Entries Alexandria recomputed | 13.0% | 16.7% |

So when the calculation is redone, the quenching disappears.

**By element** (quenched share, outliers vs controls):

| Element | Outliers | Controls |
|---|---|---|
| Pu | 75% | 5% |
| Co | 65% | 11% |
| Mn | 67% | 17% |
| Cr | 67% | 18% |
| Fe | 58% | 17% |
| Np | 58% | 12% |
| Cu | 87% | 25% |
| Ni | 70% | 39% |
| Ce | 79% | 37% |
| V | 47% | 33% |
| U | 29% | 22% |
| Eu | 0% | 0% |

### E3. Single-point error s by DFT magnetic state (MACE-MPA-0; ORB-v3 within 0.006)

| Group | Outliers: n, median s, share s < −0.1 | Controls: n, median s, share s < −0.1 |
|---|---|---|
| No magnetic element | 227, +0.005, 1% | 247, +0.002, 0% |
| Magnetic element, DFT quenched | 751, **−0.139**, 63% | 214, −0.000, 1% |
| Magnetic element, DFT spin-polarised | 423, **−0.105**, 52% | 1,019, +0.006, 1% |

- **Quenching alone does not cause the model error.** Quenched *controls* are reproduced perfectly, so they are
  presumably genuinely non-magnetic.
- **Spin-polarised outliers show the gap too.** That fits a wrong magnetic configuration, such as low-spin or
  ferrimagnetic. Max |moment| cannot tell these apart. INFERRED.

### E4. Where the best model's error sits

On the sampled matched outliers, the best model's (dpa-4.1-max-oam-pft) absolute error splits as follows:

| Group | Share of the best model's absolute error |
|---|---|
| Quenched magnetic outliers (53.6% of the count) | 55% |
| Spin-polarised magnetic outliers | 28% |
| Outliers without a magnetic element | 16% |

### E5. Chemical-system-matched pairs (tier 1, magnetic, both matched; n = 928)

| | Pairs |
|---|---|
| Outlier quenched, control not | 484 |
| Control quenched, outlier not | 34 |
| Both quenched | 128 |
| Neither | 282 |

Exact McNemar p = 5e-103.

## What it means for Matbench Discovery rankings

F1 and MAE are recomputed for all 73 released models using the leaderboard conventions:
- unique prototypes only;
- |err| > 5 eV/atom masked;
- predictions rounded to 3 decimals;
- a missing prediction counted as unstable.

Variant (i) reproduces the leaderboard. Full table: `results/ranking.csv`.

| Variant | n removed | Kendall τ of F1 rank vs (i) | Top-10 positions changed | Max rank change | Best F1 / MAE |
|---|---|---|---|---|---|
| (i) Full | 0 | — | — | — | 0.9349 / 0.0169 |
| (ii) Minus O (top-10-defined, partly circular) | 5,861 | 0.996 | 0 | 1 | 0.9448 / 0.0096 |
| (iii) Minus the outliers defined by models ranked 11–20 (non-circular) | 5,660, of which 4,777 are in O | 0.993 | 2 (#9 ↔ #10) | 1 | 0.9467 / 0.0098 |
| (iv) Alexandria relabel | — | not run: the frozen trigger (systematic ΔA* < 0) was not met, since the median ΔA = 0 because of copies | | | |

Median relative MAE reduction when O is removed, by leaderboard band:

| Ranks | (ii) | (iii) | F1 gain in (ii) |
|---|---|---|---|
| 1–10 | 41% | 40% | +0.010 |
| 11–20 | 36% | 36% | +0.010 |
| 21–40 | 25% | 26% | +0.009 |
| 41–73 | 11% | 11% | +0.004 |

**Interpretation**

1. **Rankings are safe.** The outliers hurt all strong models almost equally, so the order does not change.
2. **Absolute MAE at the top is inflated by about 1.7×.** It is mostly inflated by materials whose DFT label is
   probably in the wrong spin state. That makes the top of the board look closer to the label-noise floor than it is,
   and it explains most of the WBM step-5 degradation (scout, CHECKED).
3. **This is a recommendation for the benchmark, not a method.**
   - Publish an outlier flag list: the material IDs and pairs are in `results/per_material_sp.csv.gz`.
   - Or recompute these entries with high-spin ferromagnetic initialisation.
   - A model that *learned* to reproduce WBM's quenched states would be rewarded, so training on WBM-like data with
     these labels is a mild hazard. INFERRED.

## For the research-lead question

**Dead as a "learnable failure".** The signal in the error is the labels' spin state, not a model deficiency.

The open remainder is the path-dominated half, about 2,600–2,800 materials (2,629 under MACE-MPA-0, 2,841 under
ORB-v3). There, model and DFT agree at the DFT geometry
but every model relaxes to a lower structure. Telling "DFT stuck in a high-energy minimum" apart from "spurious model
minimum" needs DFT on the model-relaxed structures, which is out of this study's budget. Note that these materials do
not reduce leaderboard ranking validity either.

## Deviations from the pre-registration

1. **Single points ran on the CPU in float64** with 3 threads, instead of MPS float32.
   - MACE's float64 checkpoint cannot load on MPS. ORB's MPS path raised "Invalid device, must be cuda device".
   - The CPU was faster anyway: 37 ms per structure for MACE, about 55 ms for ORB.
   - float64 matches the leaderboard precision, so the MPS-vs-CPU precision check became moot.
2. **"Closes ≥ half of the gap" was implemented sign-generally**, as ΔA*/s ≥ 0.5. For s < 0, the case written in the
   pre-registration, this is identical.
3. **`analyze.py` computes the spin sub-claim numbers regardless** (`spin_related: false`, with 99% vs 92% of
   label-consistent outliers vs their controls magnetic). By the frozen rule the sub-claim is **not applicable**, so it
   is not reported as a verdict.
4. **A separate venv was used** (`requirements-mlip.txt`). `orb-models` 0.7 cannot coexist with the shared env's torch
   2.15 `filelock` pin, and the shared env was left untouched.
5. **E1–E5 are exploratory.** They were added after seeing that the copy check fired, and after a first look at the raw
   ΔA and moment distributions.

## Caveats

- **Moments are Alexandria-reported.** For copied entries, I infer they are WBM's own run because the energies are
  identical to < 1 meV/atom. Alexandria does not document provenance per entry.
- **Max |site moment| < 0.5 μB is a crude quenching flag.** It cannot detect wrong ferro/antiferro or intermediate-spin
  configurations.
- **The Alexandria analyses use a random 1,500-pair sample** (seed 0), not all 5,861 outliers.
- **The ORB-v3 relaxation part assumes the MP2020 correction is the same** on the model-relaxed and DFT structures.
  This holds for composition-based corrections, and oxidation-state assignment can rarely differ.
- **No DFT was run.** The claim that the magnetic state is lower is direct evidence only for the 123 recomputed entries
  (E1). For the rest it is inferred from the moments and the model consensus.
