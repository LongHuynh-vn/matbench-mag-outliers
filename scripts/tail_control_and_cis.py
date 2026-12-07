"""Compute per-model own-top-2.7% tail control and bootstrap 95% CIs.

Offline mode (no external downloads, requires only numpy): computes 5,000-draw
bootstrap 95% CIs (seed 20261207) for all headline proportions from
`results/per_material_sp.csv.gz`, preserving any existing `tail_control` block in
the output JSON.

Full mode (`--wbm`, `--models-dir`, and `--preds-dir`): also evaluates removing
each model's own top 5,861 (2.7%) largest-|err| unique-prototype structures across
all 73 models in `results/ranking.csv` (using 5,000 Poisson bootstrap draws for
best-model relative MAE drops) as a heavy-tail reference control alongside the
shared consensus set O and non-circular ranks 11-20 set.
"""

import argparse
import concurrent.futures
import csv
import gzip
import json
import subprocess
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
SEED = 20261207
N_BOOT = 5000


def boot_prop(flags, rng, n_boot=N_BOOT):
    x = np.asarray(flags, dtype=np.float64)
    n = len(x)
    bs = []
    for _ in range(n_boot // 100):
        idx = rng.integers(0, n, size=(100, n))
        bs.append(x[idx].mean(axis=1))
    arr = np.concatenate(bs)
    return {
        "n": int(n),
        "count": int(x.sum()),
        "mean": round(float(x.mean()), 4),
        "ci95": [round(float(np.quantile(arr, 0.025)), 4), round(float(np.quantile(arr, 0.975)), 4)],
    }


def compute_proportion_cis():
    rng = np.random.default_rng(SEED)
    with gzip.open(RES / "per_material_sp.csv.gz", "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    outs = [r for r in rows if r["group"] == "outlier"]
    ctrls = [r for r in rows if r["group"] == "control"]

    out = {}
    for name, sc, tc, rc in [("mace", "mace_s", "mace_t", "mace_r"), ("orb", "orb_s", "orb_t", "orb_r")]:
        om = [
            r for r in outs
            if r[sc] and r[tc] and r[rc]
            and abs(float(r[tc])) > 0.1
            and float(r[tc]) * float(r["top10_mean_err"]) > 0
        ]
        sp_flags = [abs(float(r[sc])) >= abs(float(r[rc])) for r in om]
        path_rows = [r for r in om if abs(float(r[sc])) < abs(float(r[rc]))]
        path_r_neg = [float(r[rc]) < 0 for r in path_rows]
        mag_om = [r for r in om if r["has_mag"] == "True"]
        mag_sp = [abs(float(r[sc])) >= abs(float(r[rc])) for r in mag_om]
        nonmag_om = [r for r in om if r["has_mag"] != "True"]
        nonmag_sp = [abs(float(r[sc])) >= abs(float(r[rc])) for r in nonmag_om]

        # E1 recomputed SP-dominated outliers (|dA| >= 1 meV/atom)
        e1_rows = [
            r for r in om
            if abs(float(r[sc])) >= abs(float(r[rc]))
            and r["matched"] == "True" and r["dA"]
            and abs(float(r["dA"])) >= 0.001
        ]
        e1_closes = [(float(r["dA"]) / float(r[sc])) >= 0.5 for r in e1_rows]
        e1_mag = [float(r["alex_max_abs_moment"]) >= 0.5 for r in e1_rows]

        out[name] = {
            "sp_dominated_O_m": boot_prop(sp_flags, rng),
            "path_dominated_O_m": boot_prop([not v for v in sp_flags], rng),
            "path_r_lt_0": boot_prop(path_r_neg, rng),
            "sp_dominated_magnetic": boot_prop(mag_sp, rng),
            "sp_dominated_nonmagnetic": boot_prop(nonmag_sp, rng),
            "E1_closes_half_gap": boot_prop(e1_closes, rng),
            "E1_recomputed_magnetic": boot_prop(e1_mag, rng),
        }

    # Pre-specified moment check + E2 copy-only quenched rates
    mag_o = [r for r in outs if r["has_mag"] == "True" and r["matched"] == "True" and r["alex_moment_per_mag_atom"]]
    mag_c = [r for r in ctrls if r["has_mag"] == "True" and r["matched"] == "True" and r["alex_moment_per_mag_atom"]]
    copy_o = [r for r in mag_o if abs(float(r["dA"])) < 0.001]
    copy_c = [r for r in mag_c if abs(float(r["dA"])) < 0.001]
    noncopy_o = [r for r in mag_o if abs(float(r["dA"])) >= 0.001]
    noncopy_c = [r for r in mag_c if abs(float(r["dA"])) >= 0.001]

    out["moments"] = {
        "prespec_outlier_lt_0p5_per_mag_atom": boot_prop([float(r["alex_moment_per_mag_atom"]) < 0.5 for r in mag_o], rng),
        "prespec_control_lt_0p5_per_mag_atom": boot_prop([float(r["alex_moment_per_mag_atom"]) < 0.5 for r in mag_c], rng),
        "E2_copy_outlier_quenched": boot_prop([float(r["alex_max_abs_moment"]) < 0.5 for r in copy_o], rng),
        "E2_copy_control_quenched": boot_prop([float(r["alex_max_abs_moment"]) < 0.5 for r in copy_c], rng),
        "E2_noncopy_outlier_quenched": boot_prop([float(r["alex_max_abs_moment"]) < 0.5 for r in noncopy_o], rng),
        "E2_noncopy_control_quenched": boot_prop([float(r["alex_max_abs_moment"]) < 0.5 for r in noncopy_c], rng),
    }
    return out


def load_model_urls(models_dir: Path, wanted: set[str]) -> dict[str, tuple[str, int]]:
    import yaml

    urls = {}
    for yml in sorted(models_dir.glob("*/*.yml")):
        d = yaml.safe_load(yml.read_text(encoding="utf-8"))
        if not isinstance(d, dict) or d.get("model_key") not in wanted:
            continue
        pf = (d.get("metrics") or {}).get("discovery", {}).get("pred_file", {}) or {}
        if pf.get("url"):
            fid = str(pf["url"]).rstrip("/").split("/")[-1]
            urls[d["model_key"]] = (fid, int(pf.get("size") or 0))
    return urls


def download_one(item, preds_dir: Path):
    key, (fid, size) = item
    d = preds_dir / key
    d.mkdir(parents=True, exist_ok=True)
    f = d / "pred.gz"
    if not (f.exists() and (size == 0 or f.stat().st_size == size)):
        subprocess.run(
            ["curl", "-sL", "-o", str(f), f"https://api.figshare.com/v2/file/download/{fid}"],
            check=True,
        )
    return key, f


def compute_tail_control(wbm_path: Path, models_dir: Path, preds_dir: Path):
    import pandas as pd

    ranking = pd.read_csv(RES / "ranking.csv")
    models = ranking["model"].tolist()
    urls = load_model_urls(models_dir, set(models))
    missing = set(models) - set(urls)
    if missing:
        print(f"Warning: {len(missing)} models missing from YAML: {sorted(missing)[:5]}")

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        files = dict(ex.map(lambda it: download_one(it, preds_dir), urls.items()))

    wbm = pd.read_csv(wbm_path).set_index("material_id")
    E_FORM = "e_form_per_atom_mp2020_corrected"
    uniq_idx = wbm.index[wbm["unique_prototype"].astype(bool)]
    y = wbm.loc[uniq_idx, E_FORM].round(3)

    # Load exact 5,861 consensus outlier IDs from per_material_sp.csv.gz
    sp = pd.read_csv(RES / "per_material_sp.csv.gz")
    O_ids = set(sp.loc[sp["group"] == "outlier", "material_id"])
    assert len(O_ids) == 5861
    in_O = np.array([m in O_ids for m in uniq_idx], dtype=bool)
    n_O = int(in_O.sum())

    # Same-sign ranks 11-20 consensus set (n=5,528; results/ranking.csv uses sign-agnostic |err|>0.1, n=5,660)
    # First load errors for all models in ranking.csv
    errs = {}
    for m in models:
        if m not in files:
            continue
        p = pd.read_csv(files[m], index_col="material_id").iloc[:, 0]
        p = pd.to_numeric(p.reindex(uniq_idx), errors="coerce")
        p = p.mask((p - y).abs() > 5.0).round(3)
        errs[m] = (p - y).to_numpy(dtype=np.float64)

    next10 = [m for m in models[10:20] if m in errs]
    E_n10 = np.column_stack([errs[m] for m in next10])
    in_O_n10 = (np.all(E_n10 > 0.1, axis=1) | np.all(E_n10 < -0.1, axis=1))

    per_model = []
    max_mae_diff = 0.0
    for idx_m, row in ranking.iterrows():
        m = row["model"]
        if m not in errs:
            continue
        e = errs[m]
        ok = ~np.isnan(e)
        ae = np.abs(e)
        mae_full = float(ae[ok].mean())
        mae_no_O = float(ae[ok & ~in_O].mean())
        mae_no_n10 = float(ae[ok & ~in_O_n10].mean())

        # Remove this model's OWN top-5,861 (2.7%) largest |err| among valid predictions
        valid_pos = np.flatnonzero(ok)
        k_drop = min(n_O, len(valid_pos) - 1)
        # Partition to find exact k_drop largest |err|
        part = np.argpartition(ae[valid_pos], -k_drop)
        own_top_idx = valid_pos[part[-k_drop:]]
        own_top_mask = np.zeros(len(uniq_idx), dtype=bool)
        own_top_mask[own_top_idx] = True
        mae_no_own = float(ae[ok & ~own_top_mask].mean())

        rel_O = 1.0 - mae_no_O / mae_full
        rel_n10 = 1.0 - mae_no_n10 / mae_full
        rel_own = 1.0 - mae_no_own / mae_full
        ov_O = float((own_top_mask & in_O).sum() / n_O)
        ov_n10 = float((own_top_mask & in_O_n10).sum() / int(in_O_n10.sum()))

        max_mae_diff = max(max_mae_diff, abs(round(mae_full, 4) - float(row["MAE_i_full"])))
        per_model.append({
            "rank": int(row["rank_i_full"]),
            "model": m,
            "mae_full": round(mae_full, 4),
            "mae_no_O": round(mae_no_O, 4),
            "mae_no_next10": round(mae_no_n10, 4),
            "mae_no_own_top2p7": round(mae_no_own, 4),
            "rel_drop_O": round(rel_O, 4),
            "rel_drop_next10": round(rel_n10, 4),
            "rel_drop_own_top2p7": round(rel_own, 4),
            "share_of_own_tail_drop_captured_by_O": round(rel_O / rel_own, 4),
            "share_of_own_tail_drop_captured_by_next10": round(rel_n10 / rel_own, 4),
            "overlap_own_top2p7_with_O": round(ov_O, 4),
            "overlap_own_top2p7_with_next10": round(ov_n10, 4),
        })

    # Material-level bootstrap 95% CIs on best model relative MAE drops (seed 20261207)
    best_m = models[0]
    ae_best = np.abs(errs[best_m])
    ok_best = ~np.isnan(ae_best)
    rng = np.random.default_rng(SEED)
    # Compute own top 2.7% mask for best model
    vp = np.flatnonzero(ok_best)
    own_best = np.zeros(len(uniq_idx), dtype=bool)
    own_best[vp[np.argpartition(ae_best[vp], -n_O)[-n_O:]]] = True

    # Poisson bootstrap over valid materials (N_BOOT = 5,000 draws; asymptotically exact for n=215,488)
    a_v = ae_best[ok_best]
    m_O_v = (~in_O[ok_best]).astype(np.float64)
    m_n10_v = (~in_O_n10[ok_best]).astype(np.float64)
    m_own_v = (~own_best[ok_best]).astype(np.float64)
    n_v = len(a_v)
    d_O, d_n10, d_own = [], [], []
    for _ in range(N_BOOT):
        w = rng.poisson(1.0, size=n_v)
        wa = w * a_v
        full_b = wa.sum() / w.sum()
        no_O_b = (wa * m_O_v).sum() / (w * m_O_v).sum()
        no_n10_b = (wa * m_n10_v).sum() / (w * m_n10_v).sum()
        no_own_b = (wa * m_own_v).sum() / (w * m_own_v).sum()
        d_O.append(1.0 - no_O_b / full_b)
        d_n10.append(1.0 - no_n10_b / full_b)
        d_own.append(1.0 - no_own_b / full_b)

    def ci_pack(arr, pt):
        return {
            "point": round(float(pt), 4),
            "ci95": [round(float(np.quantile(arr, 0.025)), 4), round(float(np.quantile(arr, 0.975)), 4)],
        }

    bands = {}
    for bname, lo, hi in [("1-10", 1, 10), ("11-20", 11, 20), ("21-40", 21, 40), ("41-73", 41, 73)]:
        sub = [r for r in per_model if lo <= r["rank"] <= hi]
        if not sub:
            continue
        bands[bname] = {
            "n_models": len(sub),
            "median_rel_drop_O": round(float(np.median([r["rel_drop_O"] for r in sub])), 4),
            "median_rel_drop_next10": round(float(np.median([r["rel_drop_next10"] for r in sub])), 4),
            "median_rel_drop_own_top2p7": round(float(np.median([r["rel_drop_own_top2p7"] for r in sub])), 4),
            "median_share_of_own_tail_captured_by_O": round(float(np.median([r["share_of_own_tail_drop_captured_by_O"] for r in sub])), 4),
            "median_share_of_own_tail_captured_by_next10": round(float(np.median([r["share_of_own_tail_drop_captured_by_next10"] for r in sub])), 4),
            "median_overlap_with_O": round(float(np.median([r["overlap_own_top2p7_with_O"] for r in sub])), 4),
            "median_overlap_with_next10": round(float(np.median([r["overlap_own_top2p7_with_next10"] for r in sub])), 4),
        }

    b0 = per_model[0]
    return {
        "n_models_evaluated": len(per_model),
        "n_unique_prototypes": int(len(uniq_idx)),
        "n_O": n_O,
        "n_O_next10": int(in_O_n10.sum()),
        "max_abs_mae_diff_vs_ranking_csv": round(max_mae_diff, 4),
        "best_model": {
            "model": best_m,
            "mae_full": b0["mae_full"],
            "mae_no_O": b0["mae_no_O"],
            "mae_no_next10": b0["mae_no_next10"],
            "mae_no_own_top2p7": b0["mae_no_own_top2p7"],
            "rel_drop_O": ci_pack(d_O, b0["rel_drop_O"]),
            "rel_drop_next10": ci_pack(d_n10, b0["rel_drop_next10"]),
            "rel_drop_own_top2p7": ci_pack(d_own, b0["rel_drop_own_top2p7"]),
            "overlap_own_top2p7_with_O": b0["overlap_own_top2p7_with_O"],
            "overlap_own_top2p7_with_next10": b0["overlap_own_top2p7_with_next10"],
        },
        "by_rank_band": bands,
        "per_model": per_model,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wbm", type=Path, default=None)
    p.add_argument("--models-dir", type=Path, default=None)
    p.add_argument("--preds-dir", type=Path, default=None)
    p.add_argument("--out", type=Path, default=RES / "tail_control_and_cis.json")
    args = p.parse_args()

    full_args = (args.wbm, args.models_dir, args.preds_dir)
    if any(full_args) and not all(full_args):
        p.error("Full mode requires all three of --wbm, --models-dir, and --preds-dir.")

    dest = args.out
    out = {"seed": SEED, "n_boot": N_BOOT, "proportion_cis": compute_proportion_cis()}
    if all(full_args):
        out["tail_control"] = compute_tail_control(args.wbm, args.models_dir, args.preds_dir)
    elif dest.exists():
        existing = json.loads(dest.read_text(encoding="utf-8"))
        if "tail_control" in existing:
            out["tail_control"] = existing["tail_control"]

    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("Wrote", dest)
    if "tail_control" in out:
        tc = out["tail_control"]
        mode = "Recomputed" if all(full_args) else "Preserved existing"
        print(f"{mode} tail_control: {tc['n_models_evaluated']}/73 models (max |MAE diff vs ranking.csv| = {tc['max_abs_mae_diff_vs_ranking_csv']})")
        print("Best model:", json.dumps(tc["best_model"], indent=2))
        print("By rank band:", json.dumps(tc["by_rank_band"], indent=2))


if __name__ == "__main__":
    main()
