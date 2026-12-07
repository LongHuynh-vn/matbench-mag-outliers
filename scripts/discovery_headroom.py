"""Matbench Discovery (WBM) headroom analysis over released per-material formation-energy predictions.

1. Reproduce official uniq-proto F1/MAE for every model (leaderboard convention: mask |err|>5 eV/atom, round 3 dp).
2. Ensembles: top-k mean/median (k from leaderboard order), chemsys-grouped CV ridge stacking over all models,
   per-material oracle (closest model; optimistic upper bound).
3. Residual learnability on UNSEEN chemical systems: GroupKFold(chemsys) HistGBDT / ridge on composition
   (element fractions) + model prediction -> residual of the best model and of the stack.
4. Near-hull concentration of classification errors.

Usage: python -I discovery_headroom.py <wbm-summary.csv.gz> <inventory.csv> <dl_discovery_dir> <out_dir>
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold

wbm_path, inv_path, dl_dir, out_dir = sys.argv[1:5]
out_dir = Path(out_dir)
out_dir.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(0)

wbm = pd.read_csv(wbm_path).set_index("material_id")
E_FORM, EACH = "e_form_per_atom_mp2020_corrected", "e_above_hull_mp2020_corrected_ppd_mp"
ref = wbm[[EACH, E_FORM]].round(3)
uniq = wbm["unique_prototype"].astype(bool)
inv = pd.read_csv(inv_path).set_index("key")

preds = {}
for key in inv.index[inv.disc_url.notna()]:
    f = Path(dl_dir) / key / "pred.gz"
    p = pd.read_csv(f, index_col="material_id").iloc[:, 0]
    p = pd.to_numeric(p.reindex(wbm.index), errors="coerce")
    p = p.mask((p - ref[E_FORM]).abs() > 5.0).round(3)
    preds[key] = p
P = pd.DataFrame(preds)


def metrics(e_form_pred, idx):
    each_pred = e_form_pred.loc[idx] + ref.loc[idx, EACH] - ref.loc[idx, E_FORM]
    t = ref.loc[idx, EACH]
    pos, ppos = t <= 0, each_pred <= 0  # NaN -> predicted unstable
    tp, fp = (pos & ppos).sum(), (~pos & ppos).sum()
    fn = (pos & ~ppos).sum()
    prec, rec = tp / (tp + fp), tp / (tp + fn)
    ok = each_pred.notna()
    return dict(
        F1=2 * prec * rec / (prec + rec),
        Prec=prec,
        Rec=rec,
        MAE=(t[ok] - each_pred[ok]).abs().mean(),
        FP=int(fp),
        FN=int(fn),
    )


U = wbm.index[uniq]
rep = []
for k in P:
    m = metrics(P[k], U)
    rep.append(dict(key=k, F1=m["F1"], MAE=m["MAE"], F1_yaml=inv.loc[k, "F1_uniq"], MAE_yaml=inv.loc[k, "MAE_uniq"]))
rep = pd.DataFrame(rep).set_index("key").sort_values("F1", ascending=False)
rep["dF1"] = (rep.F1.round(3) - rep.F1_yaml).abs()
rep["dMAE"] = (rep.MAE.round(3) - rep.MAE_yaml).abs()
print("Reproduction: max |dF1| =", rep.dF1.max(), " max |dMAE| =", rep.dMAE.max(), " n models", len(rep))
print(rep.head(8).round(4).to_string())
rep.to_csv(out_dir / "reproduction.csv")

order = rep.index.tolist()
best = order[0]
res = {"best_single": best, "best_single_metrics": metrics(P[best], U)}

# ---- composition features + chemsys groups (uniq-proto subset only)
def parse(formula):
    return {el: float(n) for el, n in re.findall(r"([A-Z][a-z]?)([\d.]+)", formula)}

comp = wbm.loc[U, "formula"].map(parse)
els = sorted({e for c in comp for e in c})
X_comp = np.zeros((len(U), len(els)))
eidx = {e: i for i, e in enumerate(els)}
for r, c in enumerate(comp):
    tot = sum(c.values())
    for e, n in c.items():
        X_comp[r, eidx[e]] = n / tot
chemsys = comp.map(lambda c: "-".join(sorted(c))).to_numpy()
step = np.array([int(i.split("-")[1]) for i in U])
y = ref.loc[U, E_FORM].to_numpy()
each_t = ref.loc[U, EACH].to_numpy()
shift = (ref.loc[U, EACH] - ref.loc[U, E_FORM]).to_numpy()

PU = P.loc[U]
gkf = GroupKFold(n_splits=5)
folds = list(gkf.split(X_comp, y, chemsys))


def m_from_eform(pred_arr):
    return metrics(pd.Series(pred_arr, index=U), U)


# ---- top-k ensembles (leaderboard order)
for k in [1, 2, 3, 5, 8, 12, 20]:
    top = order[:k]
    res[f"mean_top{k}"] = m_from_eform(PU[top].mean(axis=1).to_numpy())
    res[f"median_top{k}"] = m_from_eform(PU[top].median(axis=1).to_numpy())

# ---- stacking with chemsys-grouped CV (fill NaN by row mean of available top models)
def stack(cols, model="ridge"):
    Xs = PU[cols].to_numpy(dtype=float)
    rowmean = np.nan_to_num(np.nanmean(Xs, axis=1))
    Xs = np.where(np.isnan(Xs), rowmean[:, None], Xs)
    out = np.zeros(len(U))
    for tr, te in folds:
        if model == "ridge":
            reg = Ridge(alpha=1e-3).fit(Xs[tr], y[tr])
        else:
            reg = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.1, random_state=0).fit(Xs[tr], y[tr])
        out[te] = reg.predict(Xs[te])
    return out


st_all = stack(order)
res["ridge_stack_all73"] = m_from_eform(st_all)
st_top20 = stack(order[:20])
res["ridge_stack_top20"] = m_from_eform(st_top20)

# ---- per-material oracle over top-20 (closest prediction); optimistic
A = PU[order[:20]].to_numpy()
err = np.abs(A - y[:, None])
orc = A[np.arange(len(U)), np.nanargmin(np.where(np.isnan(err), np.inf, err), axis=1)]
res["oracle_top20"] = m_from_eform(orc)

# ---- residual learnability on unseen chemsys: composition (+pred) -> residual
def residual_fit(base, label):
    r = y - base
    ok = ~np.isnan(base)
    Xr = np.column_stack([X_comp, np.nan_to_num(base)])
    corr_g = np.full(len(U), np.nan)
    corr_r = np.full(len(U), np.nan)
    for tr, te in folds:
        tr = tr[ok[tr]]
        g = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.08, random_state=0).fit(Xr[tr], r[tr])
        corr_g[te] = g.predict(Xr[te])
        lr = Ridge(alpha=1.0).fit(Xr[tr], r[tr])
        corr_r[te] = lr.predict(Xr[te])
    out = {}
    for nm, c in [("gbdt_comp", corr_g), ("ridge_comp", corr_r)]:
        out[f"{label}+{nm}"] = m_from_eform(base + c)
        out[f"{label}+{nm}_R2_resid"] = float(1 - np.nanmean((r - c) ** 2) / np.nanvar(r))
    return out


res.update(residual_fit(P.loc[U, best].to_numpy(), "best"))
res.update(residual_fit(st_top20, "stack20"))

# ---- global linear (softening-style) recalibration of best model, grouped CV
b = P.loc[U, best].to_numpy()
lin = np.zeros(len(U))
okb = ~np.isnan(b)
for tr, te in folds:
    tr = tr[okb[tr]]
    reg = Ridge(alpha=1e-6).fit(b[tr, None], y[tr])
    lin[te] = reg.predict(np.nan_to_num(b[te, None]))
res["best+global_linear"] = m_from_eform(np.where(okb, lin, np.nan))

# ---- near-hull concentration of errors for best single + stack
for nm, e in [("best", b), ("stack20", st_top20)]:
    ep = e + shift
    wrong = ((each_t <= 0) != (ep <= 0)) & ~np.isnan(ep)
    for w in [0.01, 0.02, 0.05]:
        res[f"{nm}_frac_errors_within_{int(w*1000)}meV_of_hull"] = float((np.abs(each_t[wrong]) < w).mean())
    res[f"{nm}_n_class_errors"] = int(wrong.sum())
res["frac_all_uniq_within_20meV_of_hull"] = float((np.abs(each_t) < 0.02).mean())

# ---- by WBM substitution step (distance from MP seeds)
bystep = []
for s in sorted(set(step)):
    m = step == s
    idx = U[m]
    bystep.append(dict(step=int(s), n=int(m.sum()), **{f"{k}_{nm}": v for nm in ["best"] for k, v in metrics(P[best], idx).items() if k in ("F1", "MAE")},
                       stack_MAE=float(np.nanmean(np.abs(st_top20[m] - y[m])))))
res["by_step"] = bystep

def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return round(float(o), 4)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o

res = clean(res)
(out_dir / "discovery_headroom.json").write_text(json.dumps(res, indent=1))
for k, v in res.items():
    if isinstance(v, dict) and "F1" in v:
        print(f"{k:32s} F1={v['F1']:.4f} MAE={v['MAE']:.4f} FP={v['FP']} FN={v['FN']}")
    elif k != "by_step":
        print(k, v)
print(pd.DataFrame(res["by_step"]).to_string())
