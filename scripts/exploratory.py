"""EXPLORATORY follow-ups (not pre-registered; added after the Alexandria copy check fired). See RESULTS_REPORT.md.

E1  Pre-registered H-label/H-PES rule applied to the outliers whose Alexandria entry is an independent recomputation
    (|dA| >= 1 meV/atom), with the copy-dominated control median as baseline.
E2  WBM's own DFT magnetic state (Alexandria copies carry WBM's moments): share of magnetic-element-containing materials
    whose DFT run is spin-quenched (max |site moment| < 0.5 muB), outliers vs matched controls, overall and per element.
E3  Single-point error at the DFT geometry by DFT magnetic state.
E4  Share of the best model's absolute error on the Alexandria sample carried by spin-quenched magnetic outliers.
E5  Per-pair (chemsys-matched, tier 1) comparison of quench rates: outlier quenched & control not, and vice versa.

Usage: python -I exploratory.py <wbm-summary.csv.gz> <reproduction.csv> <dl_discovery_dir> <per_material_sp.csv.gz>
                                <alexandria.csv> <out.json>
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

wbm_path, rep_path, dl_dir, pm_path, alex_path, out = sys.argv[1:7]
MAG = ["V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Mo", "W", "Ce", "Eu", "Gd", "U", "Np", "Pu"]
wbm = pd.read_csv(wbm_path).set_index("material_id")
E_FORM = "e_form_per_atom_mp2020_corrected"
pm = pd.read_csv(pm_path, index_col=0)
A = pd.read_csv(alex_path).set_index("material_id")
best = pd.read_csv(rep_path, index_col=0).index[0]
pb = pd.read_csv(Path(dl_dir) / best / "pred.gz", index_col="material_id").iloc[:, 0]
X = A.join(pm[["mace_s", "orb_s", "top10_mean_err"]], how="left")
X["best_abs_err"] = (pd.to_numeric(pb.reindex(X.index), errors="coerce") - wbm.loc[X.index, E_FORM].round(3)).abs()
X["els"] = wbm.loc[X.index, "formula"].map(lambda f: set(re.findall(r"[A-Z][a-z]?", f)))
M = X[X.matched].copy()
M["quenched"] = M.alex_max_abs_moment < 0.5
M["is_copy"] = M.dA.abs() < 1e-3
R = {"_note": "EXPLORATORY; eV/atom; quenched = max |site moment| < 0.5 muB in the matched Alexandria entry"}


def r4(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 4)


# E1
med_c = M[M.group == "control"].dA.median()
for name in ["mace", "orb"]:
    s, t = M[f"{name}_s"], pm.reindex(M.index)[f"{name}_t"]
    # outliers with an independent Alexandria run, model itself off by > 0.1, SP-dominated (|s| >= |r|)
    Y = M[(M.group == "outlier") & ~M.is_copy & (t.abs() > 0.1) & (s.abs() >= (t - s).abs())]
    dA = Y.dA - med_c
    R[f"E1_{name}_noncopy_sp_dominated"] = dict(
        n=len(Y), median_dA_star=r4(dA.median()), median_s=r4(Y[f"{name}_s"].median()),
        share_alex_closes_half_gap=r4(((dA / Y[f"{name}_s"]) >= 0.5).mean()),
        share_pes_like=r4((dA.abs() < 0.5 * Y[f"{name}_s"].abs()).mean()),
        median_model_minus_alex=r4((Y[f"{name}_s"] - dA).median()),
        median_abs_model_minus_alex=r4((Y[f"{name}_s"] - dA).abs().median()),
        share_alex_entry_magnetic=r4((~Y.quenched).mean()))
R["E1_noncopy_share"] = {g: r4((~M[M.group == g].is_copy).mean()) for g in ["outlier", "control"]}

# E2
mg = M[M.has_mag]
R["E2_quenched_share_magnetic_materials"] = {g: dict(n=int((mg.group == g).sum()), quenched=r4(mg[mg.group == g].quenched.mean()))
                                             for g in ["outlier", "control"]}
R["E2_quenched_share_magnetic_materials_copy_only"] = {
    g: r4(mg[(mg.group == g) & mg.is_copy].quenched.mean()) for g in ["outlier", "control"]}
R["E2_quenched_share_magnetic_materials_noncopy_only"] = {
    g: r4(mg[(mg.group == g) & ~mg.is_copy].quenched.mean()) for g in ["outlier", "control"]}
per_el = {}
for el in MAG:
    sub = mg[mg.els.map(lambda e: el in e)]
    o, c = sub[sub.group == "outlier"], sub[sub.group == "control"]
    if len(o) >= 20 and len(c) >= 20:
        per_el[el] = dict(n=[len(o), len(c)], quenched=[r4(o.quenched.mean()), r4(c.quenched.mean())])
R["E2_per_element_[outlier,control]"] = per_el

# E3
for name in ["mace", "orb"]:
    tab = {}
    for g in ["outlier", "control"]:
        for lab, q in [("nonmag_elements", ~M.has_mag), ("mag_quenched", M.has_mag & M.quenched),
                       ("mag_spin_polarised", M.has_mag & ~M.quenched)]:
            z = M[(M.group == g) & q][f"{name}_s"].dropna()
            tab[f"{g}:{lab}"] = dict(n=len(z), median_s=r4(z.median()), share_s_lt_m0p1=r4((z < -0.1).mean()))
    R[f"E3_{name}_s_by_dft_magnetic_state"] = tab

# E4
o = M[M.group == "outlier"]
R["E4_share_of_best_abs_err_on_sampled_outliers"] = dict(
    mag_quenched=r4(o[o.has_mag & o.quenched].best_abs_err.sum() / o.best_abs_err.sum()),
    mag_spin_polarised=r4(o[o.has_mag & ~o.quenched].best_abs_err.sum() / o.best_abs_err.sum()),
    nonmag_elements=r4(o[~o.has_mag].best_abs_err.sum() / o.best_abs_err.sum()),
    share_count_mag_quenched=r4((o.has_mag & o.quenched).mean()))

# E5
t1 = M[(M.tier == 1) & M.has_mag]
pairs = t1.groupby("pair").filter(lambda g: set(g.group) == {"outlier", "control"})
w = pairs.pivot_table(index="pair", columns="group", values="quenched", aggfunc="first").astype(bool)
R["E5_tier1_pairs_both_matched_magnetic"] = dict(
    n_pairs=len(w), outlier_quenched_control_not=int((w.outlier & ~w.control).sum()),
    control_quenched_outlier_not=int((~w.outlier & w.control).sum()), both=int((w.outlier & w.control).sum()),
    neither=int((~w.outlier & ~w.control).sum()))
b, c = R["E5_tier1_pairs_both_matched_magnetic"]["outlier_quenched_control_not"], R["E5_tier1_pairs_both_matched_magnetic"]["control_quenched_outlier_not"]
R["E5_tier1_pairs_both_matched_magnetic"]["exact_mcnemar_p"] = float(binomtest(b, b + c, 0.5).pvalue)
print(json.dumps(R, indent=1))
Path(out).write_text(json.dumps(R, indent=1))
