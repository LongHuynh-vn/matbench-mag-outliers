# Verification Log (`matbench-mag-outliers`)

## 1. Five Concrete WBM Examples (Verified via `python3 scripts/spot_check.py`)

All values read directly from `results/per_material_sp.csv.gz` (`11,722` rows: `5,861` consensus outliers + `5,861` matched controls; `s` = single-point MLIP minus WBM at WBM DFT geometry, `r` = relaxation part, `dA` = Alexandria minus WBM in eV/atom):

1. **`wbm-2-35298` (`E1` recomputed magnetic entry):**
   - `MACE-MPA-0` `s = -0.4847 eV/atom`, `ORB-v3` `s = -0.4799 eV/atom`, `mace_r` small.
   - Alexandria recomputed DFT finds a magnetic state (`max |moment| = 6.191 μB`) at `dA = -0.4780 eV/atom` below WBM — matching both MLIPs within `2–7 meV/atom`.
2. **`wbm-1-1942` (`E1` recomputed magnetic entry):**
   - `MACE-MPA-0` `s = -0.2689 eV/atom`, `ORB-v3` `s = -0.2639 eV/atom`.
   - Alexandria recomputed DFT finds a magnetic state (`max |moment| = 3.291 μB`) at `dA = -0.2712 eV/atom` below WBM — matching both MLIPs within `2–7 meV/atom`.
3. **`wbm-1-24577` vs. Tier-1 chemical-system control `wbm-2-24113` (`E2` energy-matched `dA = 0.0`):**
   - Outlier `wbm-1-24577`: `MACE s = -0.5859`, `r = -0.0058`, `ORB s = -0.5729`, `dA = 0.0`, `max |moment| = 0.046 μB` (spin-quenched).
   - Same-chemsys control `wbm-2-24113`: `MACE s = +0.0116`, `dA = 0.0`, `max |moment| = 5.522 μB`.
4. **`wbm-1-22312` vs. Tier-1 chemical-system control `wbm-4-17143` (`E2` energy-matched `dA = 0.0`):**
   - Outlier `wbm-1-22312`: `MACE s = -0.4787`, `r = -0.0101`, `ORB s = -0.4857`, `dA = 0.0`, `max |moment| = 0.032 μB` (spin-quenched).
   - Same-chemsys control `wbm-4-17143`: `MACE s = +0.0162`, `dA = 0.0`, `max |moment| = 5.277 μB`.
5. **`wbm-1-5151` (relaxation-path outlier):**
   - Both `MACE` (`s = +0.0047`) and `ORB` (`s = +0.0044`) agree with WBM within `5 meV/atom` at the DFT geometry, then relax to a different basin (`mace_r = +0.2915`, `orb_r = +0.2909 eV/atom`).

## 2. Pre-Registered Verdicts & Honest Limits
- **`H-path` = MIXED** (`48.7%` MACE / `51.1%` ORB path-dominated, short of the pre-registered `60%` threshold).
- **`H-label` / `H-PES` = UNDETERMINED** by the pre-registered Alexandria energy test because `92.6%` of matched controls had `|dA| < 1 meV/atom` (consistent with reuse).
- **Exploratory spin-quenching checks (`E1`–`E5`)** are explicitly labeled exploratory; no fresh DFT runs were performed, and the `41%` top-10 median relative MAE reduction (`43%` for the best model) removes the full `5,861`-structure flagged set (both halves).
