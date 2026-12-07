"""Apply the frozen decision rules of ../PREREGISTER.md and recompute leaderboard F1/MAE with and without the outliers.

Usage: python -I analyze.py <wbm-summary.csv.gz> <reproduction.csv> <inventory.csv> <dl_discovery_dir> <sets.csv>
                            <sp_mace.csv> <sp_orb.csv> <alexandria.csv> <out_dir>
Writes <out_dir>/results.json, <out_dir>/ranking.csv, <out_dir>/per_material_sp.csv.gz (no raw data, derived numbers).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, ks_2samp

(wbm_path, rep_path, inv_path, dl_dir, sets_path, sp_mace, sp_orb, alex_path, out_dir) = sys.argv[1:10]
out = Path(out_dir)
out.mkdir(parents=True, exist_ok=True)
E_FORM, EACH = "e_form_per_atom_mp2020_corrected", "e_above_hull_mp2020_corrected_ppd_mp"
wbm = pd.read_csv(wbm_path).set_index("material_id")
ref = wbm[[EACH, E_FORM]].round(3)
U = wbm.index[wbm["unique_prototype"].astype(bool)]
sets = pd.read_csv(sets_path).set_index("material_id")
R = {"_note": "eV/atom unless stated; s = SP error at DFT geometry, r = relaxation part, t = released total error"}


def r4(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 4)


def load_pred(key):
    return pd.read_csv(Path(dl_dir) / key / "pred.gz", index_col="material_id").iloc[:, 0]


# ---------------------------------------------------------------- test (b): single points at the DFT geometry
SP = {}
for name, key, path in [("mace-mpa-0", "mace-mpa-0", sp_mace), ("orb-v3", "orb-v3", sp_orb)]:
    sp = pd.read_csv(path).drop_duplicates("material_id").set_index("material_id")
    d = sets.loc[sets.index.intersection(sp.index)].copy()
    assert (sp.loc[d.index, "n_atoms"] == wbm.loc[d.index, "n_sites"]).all(), "atom count mismatch"
    d["s"] = (sp.loc[d.index, "e_sp"] - wbm.loc[d.index, "uncorrected_energy_from_cse"]) / d.index.map(sp.n_atoms)
    d["t"] = pd.to_numeric(load_pred(key).reindex(d.index), errors="coerce") - ref.loc[d.index, E_FORM]
    d["r"] = d.t - d.s
    d["fmax"] = sp.loc[d.index, "fmax"]
    SP[name] = d
    O, C = d[d.group == "outlier"], d[d.group == "control"]
    Om = O[(O.t.abs() > 0.1) & (np.sign(O.t) == np.sign(O.top10_mean_err))]
    spdom = Om.s.abs() >= Om.r.abs()
    R[f"b_{name}"] = dict(
        n_outliers=len(O), n_controls=len(C), n_O_m=len(Om), coverage_O_m=r4(len(Om) / len(O)),
        pipeline_check_median_abs_s_controls=r4(C.s.abs().median()),
        pipeline_ok=bool(C.s.abs().median() <= 0.03),
        median_abs_s_controls=r4(C.s.abs().median()),
        median_abs_t_controls=r4(C.t.abs().median()),
        median_abs_s_O_m=r4(Om.s.abs().median()), median_s_O_m=r4(Om.s.median()),
        median_abs_r_O_m=r4(Om.r.abs().median()), median_r_O_m=r4(Om.r.median()),
        median_t_O_m=r4(Om.t.median()),
        share_SP_dominated=r4(spdom.mean()), share_path_dominated=r4((~spdom).mean()),
        share_O_m_abs_s_gt_0p1=r4((Om.s.abs() > 0.1).mean()),
        share_O_m_s_same_sign_as_t=r4((np.sign(Om.s) == np.sign(Om.t)).mean()),
        frac_of_total_abs_err_at_dft_geometry=r4(np.minimum(Om.s.abs(), Om.t.abs()).sum() / Om.t.abs().sum()),
        median_abs_s_O_m_magnetic=r4(Om[Om.has_mag].s.abs().median()),
        median_abs_s_O_m_nonmagnetic=r4(Om[~Om.has_mag].s.abs().median()),
        share_SP_dominated_magnetic=r4(spdom[Om.has_mag].mean()),
        share_SP_dominated_nonmagnetic=r4(spdom[~Om.has_mag].mean()),
        n_O_m_nonmagnetic=int((~Om.has_mag).sum()),
        median_fmax_dft_struct=[r4(O.fmax.median()), r4(C.fmax.median())],
    )
    SP[name]["O_m"] = d.index.isin(Om.index)
    SP[name]["sp_dominated"] = False
    SP[name].loc[Om.index[spdom.to_numpy()], "sp_dominated"] = True
    print(name, json.dumps(R[f"b_{name}"], indent=1), flush=True)

bm, bo = R["b_mace-mpa-0"], R["b_orb-v3"]
both = [bm, bo]
if all(b["share_path_dominated"] >= 0.6 and b["median_abs_s_O_m"] < 0.05 for b in both):
    h_path = "SUPPORTED"
elif all(b["share_SP_dominated"] >= 0.6 and b["median_abs_s_O_m"] >= 0.1 and b["median_abs_s_controls"] < 0.02 for b in both):
    h_path = "REFUTED"
else:
    h_path = "MIXED"
if not all(b["pipeline_ok"] for b in both):
    h_path = "UNINFORMATIVE (pipeline check failed)"
R["verdict_H_path"] = h_path

# ---------------------------------------------------------------- test (c)/(a'): Alexandria
A = pd.read_csv(alex_path).set_index("material_id")
R["c_match_rate"] = {g: r4(A[A.group == g].matched.mean()) for g in ["outlier", "control"]}
R["c_n_queried"] = {g: int((A.group == g).sum()) for g in ["outlier", "control"]}
M = A[A.matched].copy()
Mc, Mo = M[M.group == "control"], M[M.group == "outlier"]
copy_frac = float((Mc.dA.abs() < 1e-3).mean())
med_c = float(Mc.dA.median())
R["c_copy_check_frac_controls_abs_dA_lt_1meV"] = r4(copy_frac)
R["c_alexandria_is_copy"] = bool(copy_frac >= 0.9)
R["c_controls_dA"] = dict(median=r4(med_c), median_abs=r4(Mc.dA.abs().median()), q25=r4(Mc.dA.quantile(0.25)),
                          q75=r4(Mc.dA.quantile(0.75)), frac_le_m0p05=r4((Mc.dA <= -0.05).mean()), n=len(Mc))
R["c_outliers_dA_all_matched"] = dict(median=r4(Mo.dA.median()), q25=r4(Mo.dA.quantile(0.25)),
                                      q75=r4(Mo.dA.quantile(0.75)), frac_le_m0p05=r4((Mo.dA <= -0.05).mean()),
                                      n=len(Mo))
A["dA_any"] = A.alex_min_e_pa_any - A.e_wbm_pa
R["c_secondary_lowest_any_polymorph_minus_wbm"] = {
    g: dict(median=r4(A[A.group == g].dA_any.median()), frac_le_m0p05=r4((A[A.group == g].dA_any <= -0.05).mean()),
            n=int(A[A.group == g].dA_any.notna().sum())) for g in ["outlier", "control"]}
M["dA_star"] = M.dA - med_c

for name in ["mace-mpa-0", "orb-v3"]:
    d = SP[name]
    X = M[M.group == "outlier"].join(d[["s", "t", "r", "sp_dominated", "O_m"]], how="inner")
    X = X[X.sp_dominated]
    closes = (X.dA_star / X.s) >= 0.5  # same sign and closes >= half of the model-WBM gap (= dA* <= 0.5 s for s < 0)
    pes_like = X.dA_star.abs() < 0.5 * X.s.abs()
    res = dict(n=len(X), median_dA_star=r4(X.dA_star.median()), median_abs_dA_star=r4(X.dA_star.abs().median()),
               share_alex_closes_half_gap=r4(closes.mean()), share_pes_like=r4(pes_like.mean()),
               median_s=r4(X.s.median()), median_model_minus_alex=r4((X.s - X.dA_star).median()),
               median_abs_model_minus_alex=r4((X.s - X.dA_star).abs().median()))
    if R["c_alexandria_is_copy"] or len(X) < 50:
        v = "UNDETERMINED"
        res.update(H_label=v, H_PES=v)
    else:
        lab = res["median_dA_star"] <= -0.05 and res["share_alex_closes_half_gap"] >= 0.5
        pes = res["median_abs_dA_star"] <= 0.02 and res["share_pes_like"] >= 0.7
        res["H_label"] = "SUPPORTED" if lab else ("PARTIAL" if not pes else "NOT SUPPORTED")
        res["H_PES"] = "SUPPORTED" if pes else ("PARTIAL" if not lab else "NOT SUPPORTED")
    # spin sub-claim
    lc = X[closes & (X.dA_star <= -0.05)]
    spin_o = (lc.has_mag & (lc.alex_max_abs_moment >= 0.5)).mean() if len(lc) else np.nan
    ctrl_ids = sets.loc[sets.pair.isin(lc.index) & (sets.group == "control")].index
    mc = M.loc[M.index.intersection(ctrl_ids)]
    spin_c = (mc.has_mag & (mc.alex_max_abs_moment >= 0.5)).mean() if len(mc) else np.nan
    res.update(n_label_consistent=len(lc), spin_rate_label_consistent=r4(spin_o), spin_rate_their_matched_controls=r4(spin_c),
               n_their_matched_controls=len(mc),
               spin_related=bool(len(lc) > 0 and spin_o >= 0.7 and (spin_c <= spin_o - 0.2)),
               share_label_consistent_nonmagnetic=r4((~lc.has_mag).mean()) if len(lc) else None,
               share_label_consistent_alex_moment_zero=r4((lc.alex_max_abs_moment < 0.5).mean()) if len(lc) else None)
    R[f"c_{name}"] = res
    print(name, json.dumps(res, indent=1), flush=True)

# supporting: moment distributions among matched, magnetic-element-containing entries
mo, mcn = Mo[Mo.has_mag].alex_moment_per_mag_atom.dropna(), Mc[Mc.has_mag].alex_moment_per_mag_atom.dropna()
ks = ks_2samp(mo, mcn) if len(mo) and len(mcn) else None
R["a_prime_moment_per_mag_atom"] = dict(
    n=[len(mo), len(mcn)], median=[r4(mo.median()), r4(mcn.median())],
    frac_lt_0p5=[r4((mo < 0.5).mean()), r4((mcn < 0.5).mean())],
    ks_stat=r4(ks.statistic) if ks else None, ks_p=float(ks.pvalue) if ks else None,
    _note="[outliers, controls]; Alexandria's moments for its own (lowest-energy matched) run")
R["verdict_H_label"] = R["c_mace-mpa-0"]["H_label"]
R["verdict_H_PES"] = R["c_mace-mpa-0"]["H_PES"]

# ---------------------------------------------------------------- ranking analysis
inv = pd.read_csv(inv_path).set_index("key")
keys = [k for k in inv.index[inv.disc_url.notna()] if (Path(dl_dir) / k / "pred.gz").exists()]
Pall = {}
for k in keys:
    p = pd.to_numeric(load_pred(k).reindex(wbm.index), errors="coerce")
    Pall[k] = p.mask((p - ref[E_FORM]).abs() > 5.0).round(3)
Pall = pd.DataFrame(Pall)


def metrics(e_pred, idx, lab_e=None, lab_h=None):
    lab_e = ref.loc[idx, E_FORM] if lab_e is None else lab_e.loc[idx]
    t = ref.loc[idx, EACH] if lab_h is None else lab_h.loc[idx]
    each_pred = e_pred.loc[idx] + t - lab_e
    pos, ppos = t <= 0, each_pred <= 0
    tp, fp, fn = (pos & ppos).sum(), (~pos & ppos).sum(), (pos & ~ppos).sum()
    ok = each_pred.notna()
    return 2 * tp / (2 * tp + fp + fn), (t[ok] - each_pred[ok]).abs().mean()


rep = pd.read_csv(rep_path, index_col=0)
top10, nxt10 = rep.index[:10], rep.index[10:20]
raw = pd.DataFrame({k: pd.to_numeric(load_pred(k).reindex(U), errors="coerce") for k in nxt10})
alt_out = U[((raw.sub(ref.loc[U, E_FORM].to_numpy(), axis=0)).abs() > 0.1).all(axis=1).to_numpy()]
O_ids = sets[sets.group == "outlier"].index
lab_e, lab_h = ref[E_FORM].copy(), ref[EACH].copy()
relab = M[M.group == "outlier"].dA_star
apply_iv = bool(R["c_outliers_dA_all_matched"]["median"] is not None and Mo.dA.median() - med_c < 0)
lab_e.loc[relab.index] += relab
lab_h.loc[relab.index] += relab
variants = {"i_full": (U, None, None), "ii_minus_O": (U.difference(O_ids), None, None),
            "iii_minus_O_next10": (U.difference(alt_out), None, None)}
if apply_iv:
    variants["iv_relabel_alex"] = (U, lab_e, lab_h)
rows = []
for k in keys:
    row = {"model": k}
    for v, (idx, le, lh) in variants.items():
        f1, mae = metrics(Pall[k], idx, le, lh)
        row[f"F1_{v}"], row[f"MAE_{v}"] = f1, mae
    rows.append(row)
rk = pd.DataFrame(rows).set_index("model").sort_values("F1_i_full", ascending=False)
for v in variants:
    rk[f"rank_{v}"] = rk[f"F1_{v}"].rank(ascending=False, method="min").astype(int)
rk.round(4).to_csv(out / "ranking.csv")
R["ranking"] = dict(n_models=len(rk), n_O=len(O_ids), n_alt_outliers_next10=len(alt_out),
                    overlap_alt_with_O=int(len(alt_out.intersection(O_ids))), relabel_iv_applied=apply_iv,
                    n_relabelled=int(len(relab)))
for v in list(variants)[1:]:
    tau = kendalltau(rk.rank_i_full, rk[f"rank_{v}"]).statistic
    top_full = list(rk.sort_values("rank_i_full").index[:10])
    top_v = list(rk.sort_values(f"rank_{v}").index[:10])
    R["ranking"][v] = dict(kendall_tau_F1_rank_vs_full=r4(tau),
                           n_top10_positions_changed=int(sum(a != b for a, b in zip(top_full, top_v))),
                           n_top10_membership_changed=len(set(top_full) - set(top_v)),
                           max_abs_rank_change=int((rk.rank_i_full - rk[f"rank_{v}"]).abs().max()),
                           best_model=top_v[0], best_F1=r4(rk[f"F1_{v}"].max()),
                           best_MAE=r4(rk.loc[top_v[0], f"MAE_{v}"]))
R["ranking"]["i_full"] = dict(best_model=rk.index[0], best_F1=r4(rk.F1_i_full.iloc[0]), best_MAE=r4(rk.MAE_i_full.iloc[0]))
keep_cols = ["group", "pair", "tier", "has_mag", "top10_mean_err"]
pm = sets[keep_cols].join(SP["mace-mpa-0"][["s", "t", "r"]].add_prefix("mace_")).join(
    SP["orb-v3"][["s", "t", "r"]].add_prefix("orb_")).join(A[["matched", "dA", "alex_max_abs_moment", "alex_moment_per_mag_atom"]])
pm.round(5).to_csv(out / "per_material_sp.csv.gz")
(out / "results.json").write_text(json.dumps(R, indent=1, default=str))
print(json.dumps({k: v for k, v in R.items() if k.startswith(("verdict", "ranking", "c_match", "c_copy", "c_controls", "c_outliers", "a_prime"))}, indent=1, default=str))
