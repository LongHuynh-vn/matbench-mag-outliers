"""Causal multi-seed rattle experiment on Bucket C (MLIP relaxation failures where all top-10 MLIPs
exceed WBM by > 0.1 eV/atom and both MACE-MPA-0 and ORB-v3 confirm WBM's relaxed energy within
50 meV/atom).

Tests whether symmetry-breaking perturbation (3 independent seeds of 0.05 A atomic rattle, and
3 independent seeds of 0.05 A atomic rattle + 1% symmetric cell strain) escapes high-symmetry
saddle points under MACE-MPA-0's Matbench Discovery evaluation settings
(janosh/matbench-discovery commit c70947f7fd176b8914b72c4ec9a974adfa3b4d50,
models/mace/mace-mpa-0.yml hyperparams.evaluation: FIRE, FrechetCellFilter, max_force=0.05 eV/A,
max_steps=500, float64), compared against an un-rattled tighter/longer control (fmax=0.01,
steps=1000) and a 100-structure matched normal-control set (50 non-mag + 50 mag).

Scope: tests MACE-MPA-0 only (ORB-v3 and other models are not tested here).

Usage:
    python3 scripts/rattle_test.py \
        <wbm-init-atoms.extxyz.zip> <wbm-summary.csv.gz> <mace_model_path> \
        <out_csv.gz> <out_summary.json> [n_workers]
"""

import io
import json
import os
import sys
import time
import warnings
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import spglib
from ase.filters import FrechetCellFilter
from ase.io import read as ase_read
from ase.optimize import FIRE

warnings.filterwarnings("ignore")

REPO = Path(__file__).resolve().parent.parent
SEED = 20261210
ATOM_SEEDS = [42, 43, 44]
CELL_SEEDS = [101, 102, 103]

# Worker-local globals
_CALC = None
_ZF = None


def _init_worker(init_zip_path: str, model_path: str) -> None:
    os.environ["OMP_NUM_THREADS"] = "2"
    os.environ["MKL_NUM_THREADS"] = "2"
    import torch

    torch.set_num_threads(2)
    warnings.filterwarnings("ignore")
    from mace.calculators import MACECalculator

    global _CALC, _ZF
    _CALC = MACECalculator(model_paths=model_path, device="cpu", default_dtype="float64")
    _ZF = zipfile.ZipFile(init_zip_path)


def get_spg(atoms, symprec: float = 0.1) -> int:
    cell = (atoms.get_cell().array, atoms.get_scaled_positions(), atoms.get_atomic_numbers())
    ds = spglib.get_symmetry_dataset(cell, symprec=symprec)
    return int(ds.number) if ds is not None else -1


def relax_atoms(atoms, fmax: float = 0.05, steps: int = 500) -> dict:
    a = atoms.copy()
    a.calc = _CALC
    f0 = float(np.max(np.linalg.norm(a.get_forces(), axis=1)))
    fcf = FrechetCellFilter(a)
    opt = FIRE(fcf, logfile=None)
    opt.run(fmax=fmax, steps=steps)
    e = float(a.get_potential_energy()) / len(a)
    ff = float(np.max(np.linalg.norm(a.get_forces(), axis=1)))
    return dict(
        e=e,
        nsteps=int(opt.nsteps),
        converged=bool(opt.nsteps < steps and ff <= fmax + 1e-6),
        f0=f0,
        ff=ff,
        spg=get_spg(a, 0.1),
        vol_per_atom=float(a.get_volume() / len(a)),
    )


def perturb_atom(atoms, stdev: float, seed: int):
    a = atoms.copy()
    a.rattle(stdev=stdev, seed=seed)
    return a


def perturb_atom_and_cell(atoms, stdev: float, strain_std: float, seed: int):
    a = atoms.copy()
    rng = np.random.default_rng(seed)
    strain = rng.normal(0.0, strain_std, size=(3, 3))
    strain = 0.5 * (strain + strain.T)
    a.set_cell(a.get_cell().array @ (np.eye(3) + strain), scale_atoms=True)
    a.rattle(stdev=stdev, seed=seed)
    return a


def run_item(task: dict) -> dict:
    mid = task["material_id"]
    atoms = ase_read(io.StringIO(_ZF.read(f"{mid}.extxyz").decode("utf-8")), format="extxyz")
    a0 = relax_atoms(atoms, fmax=0.05, steps=500)
    out = dict(
        material_id=mid,
        sample_group=task["sample_group"],
        has_mag_15=task["has_mag_15"],
        formula=task["formula"],
        n_sites=len(atoms),
        wbm_spg_init=task["wbm_spg_init"],
        wbm_spg_final=task["wbm_spg_final"],
        wbm_proto_changed=task["wbm_proto_changed"],
        wbm_e_above_hull=task["wbm_e_above_hull"],
        wbm_vol_final=task["wbm_vol_final"],
        top10_mean_e=task["top10_mean_e"],
        mace_s=task["mace_s"],
        mace_r=task["mace_r"],
        e0=a0["e"],
        nsteps_0=a0["nsteps"],
        conv_0=a0["converged"],
        f0=a0["f0"],
        ff0=a0["ff"],
        spg_0=a0["spg"],
        vol_0=a0["vol_per_atom"],
    )

    if task["sample_group"] == "bucket_c":
        a1 = relax_atoms(atoms, fmax=0.01, steps=1000)
        mr = task["mace_r"]
        out.update(
            e1_tight=a1["e"],
            dE_tight=a1["e"] - a0["e"],
            frac_closed_tight=-(a1["e"] - a0["e"]) / mr,
            nsteps_1=a1["nsteps"],
            spg_1=a1["spg"],
        )
        for idx, sd in enumerate(ATOM_SEEDS):
            ar = relax_atoms(perturb_atom(atoms, 0.05, seed=sd), fmax=0.05, steps=500)
            de = ar["e"] - a0["e"]
            out[f"dE_atom_s{idx}"] = de
            out[f"fc_atom_s{idx}"] = -de / mr
            out[f"spg_atom_s{idx}"] = ar["spg"]
            out[f"nsteps_atom_s{idx}"] = ar["nsteps"]
        for idx, sd in enumerate(CELL_SEEDS):
            ar = relax_atoms(perturb_atom_and_cell(atoms, 0.05, 0.01, seed=sd), fmax=0.05, steps=500)
            de = ar["e"] - a0["e"]
            out[f"dE_cell_s{idx}"] = de
            out[f"fc_cell_s{idx}"] = -de / mr
            out[f"spg_cell_s{idx}"] = ar["spg"]
            out[f"nsteps_cell_s{idx}"] = ar["nsteps"]
            out[f"vol_cell_s{idx}"] = ar["vol_per_atom"]
    else:
        # Normal control: 3 seeds of atom+cell
        for idx, sd in enumerate(CELL_SEEDS):
            ar = relax_atoms(perturb_atom_and_cell(atoms, 0.05, 0.01, seed=sd), fmax=0.05, steps=500)
            out[f"dE_cell_s{idx}"] = ar["e"] - a0["e"]
            out[f"spg_cell_s{idx}"] = ar["spg"]
            out[f"nsteps_cell_s{idx}"] = ar["nsteps"]
            out[f"vol_cell_s{idx}"] = ar["vol_per_atom"]

    return out


def boot_ci(vals: np.ndarray, stat_fn, n_boot: int = 5000, seed: int = SEED) -> list[float]:
    rng = np.random.default_rng(seed)
    n = len(vals)
    idx = rng.integers(0, n, size=(n_boot, n))
    stats = np.apply_along_axis(stat_fn, 1, vals[idx])
    return [round(float(np.quantile(stats, 0.025)), 4), round(float(np.quantile(stats, 0.975)), 4)]


def parse_spg(s) -> int:
    if pd.isna(s):
        return -1
    try:
        return int(str(s).split("_")[2])
    except Exception:
        return -1


def main() -> None:
    if len(sys.argv) not in (6, 7):
        sys.exit(__doc__)
    init_zip_path, wbm_path, model_path, out_csv, out_json = sys.argv[1:6]
    n_workers = int(sys.argv[6]) if len(sys.argv) == 7 else 4

    man = pd.read_csv(REPO / "results/rerun_starter_manifest.csv.gz").set_index("material_id")
    sp = pd.read_csv(REPO / "results/per_material_sp.csv.gz")
    wbm = pd.read_csv(wbm_path).set_index("material_id")
    for c in ["mace_s", "mace_r", "orb_s", "orb_r"]:
        sp[c] = pd.to_numeric(sp[c], errors="coerce")

    # Eligible Bucket C pool: top10 > +0.1, both |s| < 0.05, MACE itself shows r > +0.10
    pool_c = man[
        (man["bucket"] == "C_mlip_relax_failure")
        & (man["mace_s"].abs() < 0.05)
        & (man["orb_s"].abs() < 0.05)
        & (man["mace_r"] > 0.10)
    ]
    pool_c_nm = sorted(pool_c[~pool_c["has_mag_15"]].index.tolist())
    pool_c_mag = sorted(pool_c[pool_c["has_mag_15"]].index.tolist())

    rng = np.random.default_rng(SEED)
    sample_c = list(rng.choice(pool_c_nm, size=50, replace=False)) + list(rng.choice(pool_c_mag, size=50, replace=False))

    # Normal control pool: 100 matched controls (50 non-mag + 50 mag) with |mace_s| < 0.05, |mace_r| < 0.05
    ctrl = sp[(sp["group"] == "control") & (sp["mace_s"].abs() < 0.05) & (sp["mace_r"].abs() < 0.05)].set_index("material_id")
    ctrl_nm = sorted(ctrl[ctrl["has_mag"] == False].index.tolist())
    ctrl_mag = sorted(ctrl[ctrl["has_mag"] == True].index.tolist())
    sample_ctrl = list(rng.choice(ctrl_nm, size=50, replace=False)) + list(rng.choice(ctrl_mag, size=50, replace=False))

    tasks = []
    for mid in sample_c:
        r = man.loc[mid]
        tasks.append(
            dict(
                material_id=mid,
                sample_group="bucket_c",
                has_mag_15=bool(r["has_mag_15"]),
                formula=str(r["formula"]),
                wbm_spg_init=int(r["spg_init"]),
                wbm_spg_final=int(r["spg_final"]),
                wbm_proto_changed=bool(r["proto_changed"]),
                wbm_e_above_hull=float(r["e_above_hull"]),
                wbm_vol_final=float(r["vol_final_per_atom"]),
                top10_mean_e=float(r["top10_mean_e"]),
                mace_s=float(r["mace_s"]),
                mace_r=float(r["mace_r"]),
            )
        )
    for mid in sample_ctrl:
        rc = ctrl.loc[mid]
        rw = wbm.loc[mid]
        spg_i = parse_spg(rw["protostructure_spglib_initial_structure"])
        spg_f = parse_spg(rw["protostructure_spglib"])
        tasks.append(
            dict(
                material_id=mid,
                sample_group="normal_control",
                has_mag_15=bool(rc["has_mag"]),
                formula=str(rw["formula"]),
                wbm_spg_init=spg_i,
                wbm_spg_final=spg_f,
                wbm_proto_changed=bool(str(rw["protostructure_spglib_initial_structure"]) != str(rw["protostructure_spglib"])),
                wbm_e_above_hull=float(rw["e_above_hull_mp2020_corrected_ppd_mp"]),
                wbm_vol_final=float(rw["volume"] / rw["n_sites"]),
                top10_mean_e=float(rc["top10_mean_err"]),
                mace_s=float(rc["mace_s"]),
                mace_r=float(rc["mace_r"]),
            )
        )

    print(
        f"Running {len(sample_c)} Bucket C (8 arms/struct) + {len(sample_ctrl)} Normal Controls (4 arms/struct) "
        f"with {n_workers} workers (OMP=2)...",
        flush=True,
    )
    t0 = time.time()
    rows = []
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(init_zip_path, model_path)) as ex:
        futs = [ex.submit(run_item, t) for t in tasks]
        for done_i, fut in enumerate(as_completed(futs), 1):
            rows.append(fut.result())
            if done_i % 25 == 0 or done_i == len(tasks):
                print(f"  completed {done_i:3d}/{len(tasks)} in {time.time() - t0:.0f}s", flush=True)

    # Restore deterministic order matching tasks list
    order_map = {t["material_id"]: i for i, t in enumerate(tasks)}
    res = pd.DataFrame(rows)
    res["_ord"] = res["material_id"].map(order_map)
    res = res.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)

    # Best-of-3 columns for Bucket C & Normal Controls
    is_bc = res["sample_group"] == "bucket_c"
    res["dE_atom_best3"] = np.where(is_bc, res[[f"dE_atom_s{i}" for i in range(3)]].min(axis=1), np.nan)
    res["fc_atom_best3"] = np.where(is_bc, res[[f"fc_atom_s{i}" for i in range(3)]].max(axis=1), np.nan)
    res["dE_cell_best3"] = res[[f"dE_cell_s{i}" for i in range(3)]].min(axis=1)
    res["fc_cell_best3"] = np.where(is_bc, res[[f"fc_cell_s{i}" for i in range(3)]].max(axis=1), np.nan)

    res.to_csv(out_csv, index=False, compression="gzip")

    bc = res[res["sample_group"] == "bucket_c"]
    nc = res[res["sample_group"] == "normal_control"]

    def single_seed_stats(sub: pd.DataFrame, de_col: str, fc_col: str, spg_col: str | None = None) -> dict:
        de = sub[de_col].to_numpy()
        fc = sub[fc_col].to_numpy()
        d = dict(
            n=int(len(sub)),
            frac_drop_ge_005=round(float((de <= -0.05).mean()), 4),
            frac_drop_ge_010=round(float((de <= -0.10).mean()), 4),
            frac_drop_ge_010_ci=boot_ci((de <= -0.10).astype(float), np.mean),
            frac_closed_ge_50pct=round(float((fc >= 0.50).mean()), 4),
            frac_closed_ge_50pct_ci=boot_ci((fc >= 0.50).astype(float), np.mean),
            frac_closed_ge_80pct=round(float((fc >= 0.80).mean()), 4),
            mean_dE=round(float(np.mean(de)), 4),
            median_dE=round(float(np.median(de)), 4),
            frac_hurt_gt_002=round(float((de > 0.02).mean()), 4),
            max_increase=round(float(np.max(de)), 5),
        )
        if spg_col is not None:
            d["frac_spg_lowered_vs_arm0"] = round(float((sub[spg_col] < sub["spg_0"]).mean()), 4)
        return d

    def multi_seed_summary(sub: pd.DataFrame, prefix: str) -> dict:
        per_seed = [single_seed_stats(sub, f"dE_{prefix}_s{i}", f"fc_{prefix}_s{i}", f"spg_{prefix}_s{i}") for i in range(3)]
        # Structure-level mean across 3 draws (expected single-draw rate) with structure-bootstrap CI
        drop10_mat = np.column_stack([(sub[f"dE_{prefix}_s{i}"].to_numpy() <= -0.10).astype(float) for i in range(3)])
        fc50_mat = np.column_stack([(sub[f"fc_{prefix}_s{i}"].to_numpy() >= 0.50).astype(float) for i in range(3)])
        fc80_mat = np.column_stack([(sub[f"fc_{prefix}_s{i}"].to_numpy() >= 0.80).astype(float) for i in range(3)])
        spg_mat = np.column_stack([(sub[f"spg_{prefix}_s{i}"].to_numpy() < sub["spg_0"].to_numpy()).astype(float) for i in range(3)])
        hurt_mat = np.column_stack([(sub[f"dE_{prefix}_s{i}"].to_numpy() > 0.02).astype(float) for i in range(3)])
        return dict(
            per_seed=per_seed,
            mean_single_draw=dict(
                frac_drop_ge_010=round(float(drop10_mat.mean()), 4),
                frac_drop_ge_010_ci=boot_ci(drop10_mat.mean(axis=1), np.mean),
                frac_closed_ge_50pct=round(float(fc50_mat.mean()), 4),
                frac_closed_ge_50pct_ci=boot_ci(fc50_mat.mean(axis=1), np.mean),
                frac_closed_ge_80pct=round(float(fc80_mat.mean()), 4),
                frac_spg_lowered=round(float(spg_mat.mean()), 4),
                frac_hurt_gt_002=round(float(hurt_mat.mean()), 4),
            ),
            best_of_3=single_seed_stats(sub, f"dE_{prefix}_best3", f"fc_{prefix}_best3", None),
        )

    # Normal-control multi-seed summary & shifted-control inspection
    nc_de_mat = np.column_stack([nc[f"dE_cell_s{i}"].to_numpy() for i in range(3)])
    nc_shifted = nc[(nc_de_mat.min(axis=1) < -0.02) | (nc_de_mat.max(axis=1) > 0.02)]
    nc_shifted_list = []
    for _, r in nc_shifted.sort_values("dE_cell_best3").iterrows():
        nc_shifted_list.append(
            dict(
                material_id=r["material_id"],
                formula=r["formula"],
                has_mag_15=bool(r["has_mag_15"]),
                wbm_e_above_hull=round(float(r["wbm_e_above_hull"]), 4),
                wbm_spg_init=int(r["wbm_spg_init"]),
                wbm_spg_final=int(r["wbm_spg_final"]),
                wbm_vol_final=round(float(r["wbm_vol_final"]), 2),
                vol_0=round(float(r["vol_0"]), 2),
                vol_cell_s0=round(float(r["vol_cell_s0"]), 2),
                mace_s=round(float(r["mace_s"]), 4),
                mace_r=round(float(r["mace_r"]), 4),
                dE_seeds=[round(float(r[f"dE_cell_s{i}"]), 4) for i in range(3)],
                spg_0=int(r["spg_0"]),
                spg_seeds=[int(r[f"spg_cell_s{i}"]) for i in range(3)],
            )
        )

    summary = dict(
        status="EXPLORATORY CAUSAL TEST (MACE-MPA-0 only; ORB-v3 and other models not tested)",
        protocol_source="janosh/matbench-discovery@c70947f7fd176b8914b72c4ec9a974adfa3b4d50 models/mace/mace-mpa-0.yml (FIRE, FrechetCellFilter, max_force=0.05 eV/A, max_steps=500, float64)",
        seed=SEED,
        atom_seeds=ATOM_SEEDS,
        cell_seeds=CELL_SEEDS,
        eligible_bucket_c_pool=dict(total=int(len(pool_c)), nonmag=len(pool_c_nm), mag=len(pool_c_mag)),
        bucket_c_baseline=dict(
            n=int(len(bc)),
            frac_arm0_converged_lt500=round(float(bc["conv_0"].mean()), 4),
            median_arm0_nsteps=float(bc["nsteps_0"].median()),
            frac_arm0_kept_init_spg=round(float((bc["spg_0"] == bc["wbm_spg_init"]).mean()), 4),
            median_mace_r=round(float(bc["mace_r"].median()), 4),
        ),
        arm1_unrattled_tight_1000=single_seed_stats(bc, "dE_tight", "frac_closed_tight", "spg_1"),
        arm2_atom_rattle_005A_3seeds=multi_seed_summary(bc, "atom"),
        arm3_atom005A_cell1pct_3seeds=multi_seed_summary(bc, "cell"),
        arm3_by_mag=dict(
            nonmag=multi_seed_summary(bc[~bc["has_mag_15"]], "cell"),
            mag=multi_seed_summary(bc[bc["has_mag_15"]], "cell"),
        ),
        normal_control_100=dict(
            n=int(len(nc)),
            n_draws_total=int(len(nc) * 3),
            single_draw_frac_within_5meV=round(float((np.abs(nc_de_mat) <= 0.005).mean()), 4),
            single_draw_frac_within_20meV=round(float((np.abs(nc_de_mat) <= 0.02).mean()), 4),
            single_draw_frac_hurt_gt_002=round(float((nc_de_mat > 0.02).mean()), 4),
            single_draw_frac_drop_gt_002=round(float((nc_de_mat < -0.02).mean()), 4),
            single_draw_frac_drop_gt_010=round(float((nc_de_mat < -0.10).mean()), 4),
            best3_frac_within_5meV=round(float((nc["dE_cell_best3"].abs() <= 0.005).mean()), 4),
            best3_frac_drop_gt_002=round(float((nc["dE_cell_best3"] < -0.02).mean()), 4),
            best3_frac_drop_gt_010=round(float((nc["dE_cell_best3"] < -0.10).mean()), 4),
            max_increase_across_300_draws=round(float(nc_de_mat.max()), 5),
            median_dE_across_300_draws=round(float(np.median(nc_de_mat)), 5),
            n_controls_shifted_gt_20meV_any_seed=len(nc_shifted_list),
            shifted_controls=nc_shifted_list,
        ),
        runtime_sec=round(time.time() - t0, 1),
    )

    Path(out_json).write_text(json.dumps(summary, indent=2) + "\n")
    print("\n=== MULTI-SEED RATTLE TEST SUMMARY ===")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
