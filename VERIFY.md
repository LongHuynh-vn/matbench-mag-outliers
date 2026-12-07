# Verification Log (`matbench-mag-outliers`)

## 1. Five Concrete WBM Examples (Verified via `python3 scripts/spot_check.py`)

All values read directly from `results/per_material_sp.csv.gz` (`11,722` rows: `5,861` consensus outliers + `5,861` matched controls; `s` = single-point MLIP minus WBM at WBM DFT geometry, `r` = relaxation part, `dA` = Alexandria minus WBM in eV/atom):

1. **`wbm-2-35298` (`E1` recomputed magnetic entry):**
   - `MACE-MPA-0` `s = -0.4847 eV/atom`, `ORB-v3` `s = -0.4799 eV/atom`, `mace_r` small.
   - Alexandria recomputed DFT finds a magnetic state (`max |moment| = 6.191 μB`) at `dA = -0.4780 eV/atom` below WBM — matching both MLIPs within `2–7 meV/atom`.
2. **`wbm-1-1942` (`E1` recomputed magnetic entry):**
   - `MACE-MPA-0` `s = -0.2689 eV/atom`, `ORB-v3` `s = -0.2639 eV/atom`.
   - Alexandria recomputed DFT finds a magnetic state (`max |moment| = 3.291 μB`) at `dA = -0.2712 eV/atom` below WBM — matching both MLIPs within `2–8 meV/atom`.
3. **`wbm-1-24577` vs. Tier-1 chemical-system control `wbm-2-24113` (`E2` energy-matched `dA = 0.0`):**
   - Outlier `wbm-1-24577`: `MACE s = -0.5859`, `r = -0.0058`, `ORB s = -0.5729`, `dA = 0.0`, `max |moment| = 0.046 μB` (spin-quenched).
   - Same-chemsys control `wbm-2-24113`: `MACE s = +0.0116`, `dA = 0.0`, `max |moment| = 5.522 μB`.
4. **`wbm-1-22312` vs. Tier-1 chemical-system control `wbm-4-17143` (`E2` energy-matched `dA = 0.0`):**
   - Outlier `wbm-1-22312`: `MACE s = -0.4787`, `r = -0.0101`, `ORB s = -0.4857`, `dA = 0.0`, `max |moment| = 0.032 μB` (spin-quenched).
   - Same-chemsys control `wbm-4-17143`: `MACE s = +0.0162`, `dA = 0.0`, `max |moment| = 5.277 μB`.
5. **`wbm-1-5151` (relaxation-path outlier):**
   - Both `MACE` (`s = +0.0047`) and `ORB` (`s = +0.0044`) agree with WBM within `5 meV/atom` at the DFT geometry, then relax to a different basin (`mace_r = +0.2915`, `orb_r = +0.2909 eV/atom`).

## 2. Pre-Registered Verdicts, Own-Tail Control & Honest Limits
- **Pre-registration provenance:** `PREREGISTER.md` was frozen on 2026-11-02 before computing outcomes in a private notebook; its original commit history is not part of this fresh public repository.
- **`H-path` = MIXED** (`48.7%` `[47.4%, 50.1%]` MACE, `2,631` materials / `51.1%` `[49.8%, 52.4%]` ORB, `2,839` materials path-dominated, short of the `60%` threshold; `61.8%` / `67.0%` of path-dominated outliers have `r < 0`, while `38.2%` / `33.0%` relax to higher energy).
- **`H-label` / `H-PES` = UNDETERMINED** by the pre-registered Alexandria energy test because `92.6%` of matched controls had `|dA| < 1 meV/atom` (consistent with reuse).
- **Own-tail heavy-tail control (`results/tail_control_and_cis.json`):** Removing each model's own top 2.7% (`5,861`) largest-error structures cuts the best model's MAE by `48.4%` `[47.6%, 49.2%]` (`0.0169 -> 0.0087`) and top-10 median MAE by `46.2%`, vs. `43.4%` `[42.5%, 44.3%]` and `41.4%` when removing the shared consensus set `O` (overlapping `76.6%` of top-10 own tails vs. `39.3%` for ranks 41–73).
- **Exploratory spin-quenching checks (`E1`–`E5`)** are explicitly labeled exploratory; no fresh DFT runs were performed.
