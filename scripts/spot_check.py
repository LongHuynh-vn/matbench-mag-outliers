"""Zero-dependency verification of headline tables and 5 concrete WBM outlier examples.

Reads only the committed files under `results/` (`per_material_sp.csv.gz`, `ranking.csv`,
`results.json`, `exploratory.json`, `tail_control_and_cis.json`) using Python's standard library.
"""

import csv
import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"

SPOT_IDS = [
    ("E1 recomputed magnetic (Alexandria matches MLIPs within 7 meV/atom)", "wbm-2-35298"),
    ("E1 recomputed magnetic (Alexandria matches MLIPs within 8 meV/atom)", "wbm-1-1942"),
    ("E2 energy-matched spin-quenched outlier vs Tier-1 magnetic control", "wbm-1-24577"),
    ("E2 energy-matched spin-quenched outlier vs Tier-1 magnetic control", "wbm-1-22312"),
    ("Relaxation-path outlier (MLIPs agree at DFT geometry, diverge on relax)", "wbm-1-5151"),
]


def main():
    with gzip.open(RES / "per_material_sp.csv.gz", "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    res = json.loads((RES / "results.json").read_text(encoding="utf-8"))
    exp = json.loads((RES / "exploratory.json").read_text(encoding="utf-8"))
    tc = json.loads((RES / "tail_control_and_cis.json").read_text(encoding="utf-8"))
    with (RES / "ranking.csv").open("r", encoding="utf-8") as f:
        ranks = list(csv.DictReader(f))

    outliers = [r for r in rows if r["group"] == "outlier"]
    controls = [r for r in rows if r["group"] == "control"]
    assert len(rows) == 11722 and len(outliers) == 5861 and len(controls) == 5861
    assert len(ranks) == 73

    print(f"Verified per_material_sp.csv.gz: {len(rows):,} rows ({len(outliers):,} outliers, {len(controls):,} matched controls)")
    print(f"Verified ranking.csv          : {len(ranks)} released models")
    print(f"Pre-registered verdicts       : H-path={res['verdict_H_path']}, H-label={res['verdict_H_label']}, H-PES={res['verdict_H_PES']}")
    rk = res["ranking"]
    bm = tc["tail_control"]["best_model"]
    b10 = tc["tail_control"]["by_rank_band"]["1-10"]
    print(
        f"Leaderboard (minus 5,861)     : Kendall tau={rk['ii_minus_O']['kendall_tau_F1_rank_vs_full']:.4f}, "
        f"best MAE {rk['i_full']['best_MAE']:.4f} -> {rk['ii_minus_O']['best_MAE']:.4f} eV/atom "
        f"(own top-2.7% tail control: {bm['mae_no_own_top2p7']:.4f}, top-10 median drop {b10['median_rel_drop_O']*100:.1f}% vs {b10['median_rel_drop_own_top2p7']*100:.1f}%)"
    )
    e2c = exp["E2_quenched_share_magnetic_materials_copy_only"]
    e5 = exp["E5_tier1_pairs_both_matched_magnetic"]
    print(
        f"Exploratory E2 (|dA|<1 meV)   : quenched outliers={e2c['outlier']*100:.1f}% vs controls={e2c['control']*100:.1f}% "
        f"| E5 Tier-1 pairs: {e5['outlier_quenched_control_not']} vs {e5['control_quenched_outlier_not']} (McNemar p={e5['exact_mcnemar_p']:.1e})"
    )

    by_id = {r["material_id"]: r for r in rows}
    by_pair_ctrl = {r["pair"]: r for r in controls}

    print("\n--- 5 Concrete WBM Examples (eV/atom and mu_B) ---")
    for label, mid in SPOT_IDS:
        r = by_id[mid]
        ctrl = by_pair_ctrl.get(r["pair"])
        print(f"\n[{mid}] {label}")
        print(
            f"  Outlier : has_mag={r['has_mag']} tier={r['tier']} | "
            f"MACE s={r['mace_s']} r={r['mace_r']} | ORB s={r['orb_s']} r={r['orb_r']} | "
            f"dA(Alex-WBM)={r['dA'] or 'n/a'} | max|m|={r['alex_max_abs_moment'] or 'n/a'} mu_B"
        )
        if ctrl and label.startswith("E2"):
            print(
                f"  Control : {ctrl['material_id']} | MACE s={ctrl['mace_s']} | "
                f"dA(Alex-WBM)={ctrl['dA'] or 'n/a'} | max|m|={ctrl['alex_max_abs_moment'] or 'n/a'} mu_B"
            )


if __name__ == "__main__":
    main()
