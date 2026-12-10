"""Build a clean 3-bucket prioritized DFT rerun starter manifest (exploratory, post-PREREGISTER.md)
and compare committee ranking against magnetic-element heuristics across all 215,488 WBM unique prototypes.

Usage:
    python3 scripts/build_starter_manifest.py \
        <wbm-summary.csv.gz> <wbm-init-atoms.extxyz.zip> <dl_top10_dir> \
        <out_manifest.csv.gz> <out_summary.json>

Reads committed results/per_material_sp.csv.gz and results/ranking.csv from this repo.
Writes:
    - <out_manifest.csv.gz>: all 5,861 consensus outliers with clean 3-bucket labels
      (A_spin_quench_sp, B_dft_suspect_relax_path, C_mlip_relax_failure, plus D_mixed_sign),
      priority_rank (1..4,622), committee stats, MACE/ORB s/r decomposition, and WBM initial/final
      volumes & symmetry metadata.
    - <out_summary.json>: exact non-circular cost/overlap comparisons, unconstrained single-point
      checks, actinide Alexandria checks, initial-vs-final volume checks, and Bonferroni-adjusted
      exploratory chemical-class enrichments.
"""

import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from ase.io import read as ase_read
from scipy.stats import fisher_exact

REPO = Path(__file__).resolve().parent.parent
E_FORM = "e_form_per_atom_mp2020_corrected"

# 15-element set used in build_sets.py (MP mag/f-block + Cu + actinides U, Np, Pu)
MAG_15 = {"V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Mo", "W", "Ce", "Eu", "Gd", "U", "Np", "Pu"}
# 10 neutral-element keys in pymatgen VASPIncarBase.yaml MAGMOM (commit bf2cd24b647a33);
# elements outside this table start from pymatgen's 0.6 mu_B default (sets.py).
MAG_MP_NEUTRAL = {"Ce", "Co", "Cr", "Eu", "Fe", "Mn", "Mo", "Ni", "V", "W"}
OPEN_4F = {"Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"}
ACTINIDES = {"Ac", "Th", "Pa", "U", "Np", "Pu"}
TM_3D_MAG = {"Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu"}
TM_4D5D_OPEN = {"Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ta", "W", "Re", "Os", "Ir", "Pt"}
MAG_BROAD_F = MAG_15 | OPEN_4F | ACTINIDES
MAG_ALL_DF = TM_3D_MAG | OPEN_4F | ACTINIDES | TM_4D5D_OPEN

SUB_BUCKET_ORDER = [
    "A_spin_quench_sp",
    "B1_expanded_vol_path_neg",
    "B2_mag_relax_path_neg",
    "B3_nonmag_relax_path_neg",
    "B4_other_consensus_neg",
    "D_mixed_sign",
    "C_mlip_relax_failure",
]


def get_elems(formula: str) -> set[str]:
    return set(re.findall(r"([A-Z][a-z]?)", str(formula)))


def parse_proto(s) -> str:
    if pd.isna(s):
        return "unk"
    return str(s).split(":")[0]


def parse_spg(s) -> int:
    if pd.isna(s):
        return -1
    try:
        return int(str(s).split("_")[2])
    except Exception:
        return -1


def init_vol_per_atom(zf: zipfile.ZipFile, mid: str) -> float:
    txt = zf.read(f"{mid}.extxyz").decode("utf-8")
    atoms = ase_read(io.StringIO(txt), format="extxyz")
    return float(atoms.get_volume() / len(atoms))


def main() -> None:
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    wbm_path, init_zip_path, top10_dir, out_csv, out_json = sys.argv[1:6]

    wbm = pd.read_csv(wbm_path).set_index("material_id")
    wbm = wbm[wbm["unique_prototype"].astype(bool)].copy()
    U = wbm.index
    n_wbm = len(U)

    rank = pd.read_csv(REPO / "results/ranking.csv")
    top10 = list(rank["model"].iloc[:10])
    y = wbm[E_FORM].round(3).to_numpy()
    P = pd.DataFrame(
        {k: pd.read_csv(Path(top10_dir) / k / "pred.gz", index_col="material_id").iloc[:, 0].reindex(U) for k in top10}
    )
    E = P.to_numpy() - y[:, None]
    absE = np.abs(E)
    is_out = (absE > 0.1).all(axis=1)

    sp = pd.read_csv(REPO / "results/per_material_sp.csv.gz")
    sp_out = sp[sp["group"] == "outlier"].set_index("material_id")
    sp_ctrl = sp[sp["group"] == "control"].set_index("material_id")
    assert set(U[is_out]) == set(sp_out.index), "Consensus outlier ID mismatch!"
    for d in (sp_out, sp_ctrl):
        for c in ["mace_s", "mace_t", "mace_r", "orb_s", "orb_t", "orb_r", "dA", "alex_max_abs_moment", "alex_moment_per_mag_atom"]:
            d[c] = pd.to_numeric(d[c], errors="coerce")

    wbm["elems"] = wbm["formula"].map(get_elems)
    wbm["has_mag_15"] = wbm["elems"].map(lambda s: bool(s & MAG_15))
    wbm["has_mag_mp_neutral"] = wbm["elems"].map(lambda s: bool(s & MAG_MP_NEUTRAL))
    wbm["has_mag_broad_f"] = wbm["elems"].map(lambda s: bool(s & MAG_BROAD_F))
    wbm["has_mag_all_df"] = wbm["elems"].map(lambda s: bool(s & MAG_ALL_DF))
    wbm["step"] = wbm.index.map(lambda m: int(m.split("-")[1]))
    wbm["vol_per_atom"] = wbm["volume"] / wbm["n_sites"]
    wbm["proto_init"] = wbm["protostructure_spglib_initial_structure"].map(parse_proto)
    wbm["proto_final"] = wbm["protostructure_spglib"].map(parse_proto)
    wbm["spg_init"] = wbm["protostructure_spglib_initial_structure"].map(parse_spg)
    wbm["spg_final"] = wbm["protostructure_spglib"].map(parse_spg)
    wbm["proto_changed"] = wbm["proto_init"] != wbm["proto_final"]
    wbm["spg_lowered"] = wbm["spg_final"] < wbm["spg_init"]

    wbm["top10_min_abs_e"] = absE.min(axis=1)
    wbm["top10_med_e"] = np.median(E, axis=1)
    wbm["top10_mean_e"] = E.mean(axis=1)
    wbm["top10_std_e"] = E.std(axis=1)
    wbm["top10_max_abs_e"] = absE.max(axis=1)
    wbm["top10_all_neg"] = (E < -0.1).all(axis=1)
    wbm["top10_all_pos"] = (E > 0.1).all(axis=1)

    # Counting-rule sensitivity check (all-10 vs mean vs median sign inside O)
    out_E = E[is_out]
    counting_rules = dict(
        primary_all10_same_sign=dict(
            neg=int((out_E < -0.1).all(axis=1).sum()),
            pos=int((out_E > 0.1).all(axis=1).sum()),
            mixed=int((~(out_E < -0.1).all(axis=1) & ~(out_E > 0.1).all(axis=1)).sum()),
        ),
        mean_top10_sign=dict(
            neg=int((out_E.mean(axis=1) < 0).sum()),
            pos=int((out_E.mean(axis=1) > 0).sum()),
        ),
        median_top10_sign=dict(
            neg=int((np.median(out_E, axis=1) < 0).sum()),
            pos=int((np.median(out_E, axis=1) > 0).sum()),
        ),
    )

    # 1. Non-circular cost & committee-agreement comparison vs magnetic-element heuristics
    # Note: top-10 agreement (< 0.05 eV/atom) does NOT prove WBM DFT is correct (shared training data).
    mag_heuristics = {}
    for col, label in [
        ("has_mag_mp_neutral", "MPRelaxSet 10 neutral MAGMOM keys (Ce,Co,Cr,Eu,Fe,Mn,Mo,Ni,V,W)"),
        ("has_mag_15", "15 pre-registered mag/f-block elements (+ Cu,Gd,U,Np,Pu)"),
        ("has_mag_broad_f", "Broad (+ all open 4f & Ac/Th/Pa)"),
        ("has_mag_all_df", "All open 3d/4d/5d/4f/5f"),
    ]:
        m = wbm[col].to_numpy()
        n_m = int(m.sum())
        agree_02 = int((m & (wbm["top10_max_abs_e"].to_numpy() < 0.02)).sum())
        agree_05 = int((m & (wbm["top10_max_abs_e"].to_numpy() < 0.05)).sum())
        neg_cap = int((m & wbm["top10_all_neg"].to_numpy()).sum())
        neg_miss = int((~m & wbm["top10_all_neg"].to_numpy()).sum())
        all_cap = int((m & is_out).sum())
        all_miss = int((~m & is_out).sum())
        mag_heuristics[col] = dict(
            label=label,
            n_wbm=n_m,
            frac_wbm=round(n_m / n_wbm, 4),
            n_top10_agree_lt_002=agree_02,
            frac_top10_agree_lt_002=round(agree_02 / n_m, 4),
            n_top10_agree_lt_005=agree_05,
            frac_top10_agree_lt_005=round(agree_05 / n_m, 4),
            captures_all_O=all_cap,
            misses_all_O=all_miss,
            captures_dft_suspect_all10_neg=neg_cap,
            misses_dft_suspect_all10_neg=neg_miss,
        )

    # 2. Merge outliers with WBM metadata + matched-control volume + initial unrelaxed volume
    wbm_extra = wbm.drop(columns=[c for c in wbm.columns if c in sp_out.columns])
    df = sp_out.join(wbm_extra, how="left")
    dfc = sp_ctrl.join(wbm_extra, how="left")
    df["ctrl_vol_per_atom"] = df.index.map(dfc.set_index("pair")["vol_per_atom"])
    df["vol_ratio_to_ctrl"] = df["vol_per_atom"] / df["ctrl_vol_per_atom"]

    print("Reading initial unrelaxed volumes for 5,861 consensus outliers...", flush=True)
    with zipfile.ZipFile(init_zip_path) as zf:
        df["vol_init_per_atom"] = [init_vol_per_atom(zf, mid) for mid in df.index]
    df["vol_relax_ratio"] = df["vol_per_atom"] / df["vol_init_per_atom"]

    # Unconstrained MACE+ORB decomposition (BEFORE applying any has_mag filter)
    both_sp_neg_unconstrained = (
        (df["mace_s"].abs() >= df["mace_r"].abs())
        & (df["orb_s"].abs() >= df["orb_r"].abs())
        & (df["mace_s"] < 0)
        & (df["orb_s"] < 0)
    )
    unconstrained_sp_neg_check = dict(
        n_total=int(both_sp_neg_unconstrained.sum()),
        n_in_mag_15=int((both_sp_neg_unconstrained & df["has_mag_15"]).sum()),
        n_outside_mag_15=int((both_sp_neg_unconstrained & (~df["has_mag_15"])).sum()),
        n_in_other_4f_or_AcThPa=int(
            (both_sp_neg_unconstrained & (~df["has_mag_15"]) & df["elems"].map(lambda s: bool(s & (OPEN_4F | ACTINIDES)))).sum()
        ),
        n_in_mag_mp_neutral=int((both_sp_neg_unconstrained & df["has_mag_mp_neutral"]).sum()),
        n_actinide_only_outside_mp_neutral=int(
            (both_sp_neg_unconstrained & (~df["has_mag_mp_neutral"]) & df["elems"].map(lambda s: bool(s & {"U", "Np", "Pu"}))).sum()
        ),
    )

    def assign_buckets(r) -> tuple[str, str]:
        if r["top10_all_pos"]:
            return "C_mlip_relax_failure", "C_mlip_relax_failure"
        if not r["top10_all_neg"]:
            return "D_mixed_sign", "D_mixed_sign"
        m_sp = abs(r["mace_s"]) >= abs(r["mace_r"])
        o_sp = abs(r["orb_s"]) >= abs(r["orb_r"])
        if m_sp and o_sp and r["mace_s"] < 0 and r["orb_s"] < 0:
            # Empirically 100% of unconstrained both_sp_neg lie inside MAG_15 (checked above)
            return "A_spin_quench_sp", "A_spin_quench_sp"
        if (not m_sp) and (not o_sp) and r["mace_r"] < 0 and r["orb_r"] < 0:
            if (r["vol_ratio_to_ctrl"] > 1.5 and r["vol_per_atom"] > 28.0) or (r["vol_relax_ratio"] > 1.5 and r["vol_per_atom"] > 28.0):
                return "B_dft_suspect_relax_path", "B1_expanded_vol_path_neg"
            if r["has_mag_15"]:
                return "B_dft_suspect_relax_path", "B2_mag_relax_path_neg"
            return "B_dft_suspect_relax_path", "B3_nonmag_relax_path_neg"
        return "B_dft_suspect_relax_path", "B4_other_consensus_neg"

    buckets = df.apply(assign_buckets, axis=1)
    df["bucket"] = [b[0] for b in buckets]
    df["sub_bucket"] = [b[1] for b in buckets]
    sub_rank_map = {s: i for i, s in enumerate(SUB_BUCKET_ORDER)}
    df["_sub_ord"] = df["sub_bucket"].map(sub_rank_map)
    df = df.sort_values(["_sub_ord", "top10_min_abs_e"], ascending=[True, False])

    is_dft_suspect = df["top10_all_neg"].to_numpy()
    ranks = np.full(len(df), np.nan)
    ranks[is_dft_suspect] = np.arange(1, int(is_dft_suspect.sum()) + 1)
    df["priority_rank"] = pd.array([int(x) if not np.isnan(x) else pd.NA for x in ranks], dtype="Int64")

    cols_out = [
        "priority_rank",
        "bucket",
        "sub_bucket",
        "formula",
        "step",
        "n_sites",
        "has_mag_15",
        "has_mag_mp_neutral",
        "has_mag_broad_f",
        "top10_min_abs_e",
        "top10_mean_e",
        "top10_std_e",
        "mace_s",
        "mace_r",
        "orb_s",
        "orb_r",
        "e_above_hull_mp2020_corrected_ppd_mp",
        "vol_init_per_atom",
        "vol_per_atom",
        "vol_relax_ratio",
        "ctrl_vol_per_atom",
        "vol_ratio_to_ctrl",
        "site_stats_fingerprint_init_final_norm_diff",
        "spg_init",
        "spg_final",
        "proto_changed",
        "matched",
        "dA",
        "alex_max_abs_moment",
    ]
    out_df = df[cols_out].copy()
    out_df.index.name = "material_id"
    out_df = out_df.rename(
        columns={
            "e_above_hull_mp2020_corrected_ppd_mp": "e_above_hull",
            "site_stats_fingerprint_init_final_norm_diff": "fp_init_final",
            "vol_per_atom": "vol_final_per_atom",
        }
    )
    for c in [
        "top10_min_abs_e",
        "top10_mean_e",
        "top10_std_e",
        "mace_s",
        "mace_r",
        "orb_s",
        "orb_r",
        "e_above_hull",
        "vol_init_per_atom",
        "vol_final_per_atom",
        "vol_relax_ratio",
        "ctrl_vol_per_atom",
        "vol_ratio_to_ctrl",
        "fp_init_final",
        "dA",
        "alex_max_abs_moment",
    ]:
        out_df[c] = out_df[c].round(5)
    out_df.to_csv(out_csv, compression="gzip")

    # 3. Bucket & sub-bucket summaries
    def summarize_group(g: pd.DataFrame) -> dict:
        fp = g["site_stats_fingerprint_init_final_norm_diff"]
        return dict(
            n=int(len(g)),
            n_mag_15=int(g["has_mag_15"].sum()),
            n_nonmag_15=int((~g["has_mag_15"]).sum()),
            median_min_abs_e=round(float(g["top10_min_abs_e"].median()), 4),
            median_e_above_hull=round(float(g["e_above_hull_mp2020_corrected_ppd_mp"].median()), 4),
            median_vol_init=round(float(g["vol_init_per_atom"].median()), 2),
            median_vol_final=round(float(g["vol_per_atom"].median()), 2),
            median_vol_relax_ratio=round(float(g["vol_relax_ratio"].median()), 3),
            frac_vol_relax_gt_150=round(float((g["vol_relax_ratio"] > 1.5).mean()), 4),
            frac_proto_changed=round(float(g["proto_changed"].mean()), 4),
            frac_spg_lowered=round(float(g["spg_lowered"].mean()), 4),
            median_fp_init_final=round(float(fp.median()), 4),
            frac_step5=round(float((g["step"] == 5).mean()), 4),
        )

    bucket_summaries = {
        b: summarize_group(df[df["bucket"] == b])
        for b in ["A_spin_quench_sp", "B_dft_suspect_relax_path", "C_mlip_relax_failure", "D_mixed_sign"]
    }
    sub_bucket_summaries = {s: summarize_group(df[df["sub_bucket"] == s]) for s in SUB_BUCKET_ORDER}

    # 4. Actinide-only Alexandria E1/E2 check (outliers vs matched controls)
    a_ids = set(df[df["bucket"] == "A_spin_quench_sp"].index)
    sp["formula"] = sp["material_id"].map(wbm["formula"])
    sp["elems"] = sp["formula"].map(get_elems)
    sp["act_only"] = sp["elems"].map(lambda s: bool(s & {"U", "Np", "Pu"}) and not bool(s & MAG_MP_NEUTRAL))
    for c in ["dA", "alex_max_abs_moment", "mace_s"]:
        sp[c] = pd.to_numeric(sp[c], errors="coerce")

    act_check = {}
    for grp in ["outlier", "control"]:
        e2 = sp[(sp["group"] == grp) & sp["pair"].isin(a_ids) & sp["act_only"] & (sp["matched"] == True) & (sp["dA"].abs() < 0.001)]
        act_check[f"E2_{grp}"] = dict(
            n=int(len(e2)),
            n_quenched_lt_05=int((e2["alex_max_abs_moment"] < 0.5).sum()),
            frac_quenched_lt_05=round(float((e2["alex_max_abs_moment"] < 0.5).mean()), 4),
            median_max_moment=round(float(e2["alex_max_abs_moment"].median()), 4),
        )
    e1_act = sp[(sp["group"] == "outlier") & sp["pair"].isin(a_ids) & sp["act_only"] & (sp["matched"] == True) & (sp["dA"].abs() >= 0.001)]
    act_check["E1_outlier_recomputed"] = dict(
        n=int(len(e1_act)),
        n_magnetic_ge_05=int((e1_act["alex_max_abs_moment"] >= 0.5).sum()),
        frac_magnetic_ge_05=round(float((e1_act["alex_max_abs_moment"] >= 0.5).mean()), 4),
        frac_closes_ge_50pct=round(float(((e1_act["mace_s"] - e1_act["dA"]).abs() <= 0.5 * e1_act["mace_s"].abs()).mean()), 4),
    )

    # 5. Exploratory non-magnetic path-lower (r<0) enrichments with Bonferroni correction & odds ratios
    both_path_neg = (
        (df["mace_r"].abs() > df["mace_s"].abs())
        & (df["orb_r"].abs() > df["orb_s"].abs())
        & (df["mace_r"] < 0)
        & (df["orb_r"] < 0)
    )
    nm_path_neg = df[(~df["has_mag_15"]) & both_path_neg]
    nm_s5 = nm_path_neg[nm_path_neg["step"] == 5]
    nm_s14 = nm_path_neg[nm_path_neg["step"] < 5]
    bg_nm_s5 = wbm[(~wbm["has_mag_15"]) & (wbm["step"] == 5)]
    bg_nm_s14 = wbm[(~wbm["has_mag_15"]) & (wbm["step"] < 5)]

    all_els = sorted({e for s in wbm["elems"] for e in s})
    n_el_tests = len(all_els)

    def enrich_with_bonf(sub, bg, tests, n_bonf):
        out = {}
        n_s, n_b = len(sub), len(bg)
        for name, fn in tests.items():
            a = int(sub["elems"].map(fn).sum())
            b_tot = int(bg["elems"].map(fn).sum())
            odds, p = fisher_exact([[a, n_s - a], [b_tot - a, (n_b - n_s) - (b_tot - a)]])
            enr = (a / n_s) / (b_tot / n_b) if b_tot > 0 else None
            out[name] = dict(
                n=a,
                frac=round(a / n_s, 4),
                bg_frac=round(b_tot / n_b, 4),
                enrich=round(enr, 2),
                odds_ratio=round(float(odds), 2),
                p_raw=float(f"{p:.2e}"),
                p_bonf=float(f"{min(1.0, p * n_bonf):.2e}"),
                n_bonf_tests=n_bonf,
            )
        return out

    # Bucket C single-point agreement check
    pos = df[df["bucket"] == "C_mlip_relax_failure"]
    bucket_c_sp = dict(
        n=int(len(pos)),
        median_abs_mace_s=round(float(pos["mace_s"].abs().median()), 4),
        median_abs_orb_s=round(float(pos["orb_s"].abs().median()), 4),
        frac_both_abs_s_lt_005=round(float(((pos["mace_s"].abs() < 0.05) & (pos["orb_s"].abs() < 0.05)).mean()), 4),
        frac_both_abs_s_lt_010=round(float(((pos["mace_s"].abs() < 0.10) & (pos["orb_s"].abs() < 0.10)).mean()), 4),
        n_both_s_gt_pos_010=int(((pos["mace_s"] > 0.10) & (pos["orb_s"] > 0.10)).sum()),
        frac_proto_changed=round(float(pos["proto_changed"].mean()), 4),
        frac_spg_lowered=round(float(pos["spg_lowered"].mean()), 4),
    )

    # MAE removing only Bucket A+B (4,622)
    mae_best_full = float(absE[:, 0].mean())
    mae_best_no_ab = float(absE[~wbm["top10_all_neg"].to_numpy(), 0].mean())
    mae_med_full = float(np.median(absE.mean(axis=0)))
    mae_med_no_ab = float(np.median(absE[~wbm["top10_all_neg"].to_numpy()].mean(axis=0)))

    summary = dict(
        status="EXPLORATORY (post-PREREGISTER.md follow-up)",
        counting_rules=counting_rules,
        n_wbm_unique=n_wbm,
        n_consensus_O=int(len(df)),
        n_dft_suspect_A_plus_B=int(df["top10_all_neg"].sum()),
        frac_wbm_A_plus_B=round(float(df["top10_all_neg"].sum()) / n_wbm, 4),
        mae_removing_only_A_plus_B=dict(
            best_full=round(mae_best_full, 5),
            best_after=round(mae_best_no_ab, 5),
            best_rel_drop=round(1.0 - mae_best_no_ab / mae_best_full, 4),
            top10_med_full=round(mae_med_full, 5),
            top10_med_after=round(mae_med_no_ab, 5),
            top10_med_rel_drop=round(1.0 - mae_med_no_ab / mae_med_full, 4),
        ),
        mag_heuristics=mag_heuristics,
        unconstrained_both_sp_neg_check=unconstrained_sp_neg_check,
        mprelaxset_lanthanide_actinide_paws="Ce,Eu,Gd,U,Np,Pu use full valence f-PAWs; Yb uses Yb_2; Pr..Tm,Lu use _3 f-in-core PAWs (MPRelaxSet.yaml bf2cd24b647a33)",
        actinide_only_alexandria_check=act_check,
        bucket_summaries=bucket_summaries,
        sub_bucket_summaries=sub_bucket_summaries,
        bucket_c_single_point_check=bucket_c_sp,
        exploratory_nonmag_path_neg=dict(
            n_total=int(len(nm_path_neg)),
            n_step5=int(len(nm_s5)),
            frac_step5=round(len(nm_s5) / len(nm_path_neg), 4),
            bg_nonmag_frac_step5=round(len(bg_nm_s5) / len(wbm[~wbm["has_mag_15"]]), 4),
            step5_vol_init_median=round(float(nm_s5["vol_init_per_atom"].median()), 2),
            step5_vol_final_median=round(float(nm_s5["vol_per_atom"].median()), 2),
            step5_vol_relax_ratio_median=round(float(nm_s5["vol_relax_ratio"].median()), 3),
            step5_frac_vol_relax_gt_150=round(float((nm_s5["vol_relax_ratio"] > 1.5).mean()), 4),
            step5_element_enrichments_bonf=enrich_with_bonf(
                nm_s5,
                bg_nm_s5,
                {"Pb": lambda s: "Pb" in s, "In": lambda s: "In" in s, "Pb_or_In": lambda s: bool(s & {"Pb", "In"})},
                n_bonf=n_el_tests,
            ),
            n_steps1_4=int(len(nm_s14)),
            steps1_4_vol_init_median=round(float(nm_s14["vol_init_per_atom"].median()), 2),
            steps1_4_vol_final_median=round(float(nm_s14["vol_per_atom"].median()), 2),
            steps1_4_family_enrichments_bonf15=enrich_with_bonf(
                nm_s14,
                bg_nm_s14,
                {
                    "Oxides_O": lambda s: "O" in s,
                    "Chalcogenides_S_Se_Te": lambda s: bool(s & {"S", "Se", "Te"}),
                    "Halides_F_Cl_Br_I": lambda s: bool(s & {"F", "Cl", "Br", "I"}),
                    "Pure_intermetallic": lambda s: not bool(
                        s & {"H", "B", "C", "N", "O", "F", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}
                    ),
                    "Pb": lambda s: "Pb" in s,
                    "In": lambda s: "In" in s,
                },
                n_bonf=15,
            ),
        ),
    )

    Path(out_json).write_text(json.dumps(summary, indent=2) + "\n")
    print("Wrote", out_csv, "and", out_json, flush=True)


if __name__ == "__main__":
    main()
