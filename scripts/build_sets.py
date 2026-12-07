"""Build the consensus-outlier set O, its composition-matched controls C, and extract WBM DFT-relaxed structures.

Frozen definitions are in ../PREREGISTER.md. Also scans all five Materials Cloud WBM step files for any magnetisation
field (site properties or entry data) to document whether test (a) can be run.

Usage: python -I build_sets.py <wbm-summary.csv.gz> <reproduction.csv> <dl_discovery_dir> <mc_step_dir> <out_dir>
Writes: <out_dir>/sets.csv, <out_dir>/structures.jsonl.gz, <out_dir>/build_sets.json
"""

import bz2
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

wbm_path, rep_path, dl_dir, mc_dir, out_dir = sys.argv[1:6]
out = Path(out_dir)
out.mkdir(parents=True, exist_ok=True)
MAG = {"V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Mo", "W", "Ce", "Eu", "Gd", "U", "Np", "Pu"}
E_FORM = "e_form_per_atom_mp2020_corrected"

wbm = pd.read_csv(wbm_path).set_index("material_id")
U = wbm.index[wbm["unique_prototype"].astype(bool)]
y = wbm.loc[U, E_FORM].round(3).to_numpy()
top = pd.read_csv(rep_path, index_col=0).index[:10]
P = pd.DataFrame({k: pd.read_csv(Path(dl_dir) / k / "pred.gz", index_col="material_id").iloc[:, 0].reindex(U) for k in top})
E = P.to_numpy() - y[:, None]
is_out = (np.abs(E) > 0.1).all(axis=1)


def comp(f):
    return {e: float(n) for e, n in re.findall(r"([A-Z][a-z]?)([\d.]+)", f)}


comps = wbm.loc[U, "formula"].map(comp)
chemsys = comps.map(lambda c: "-".join(sorted(c))).to_numpy()
magkey = comps.map(lambda c: ("-".join(sorted(MAG & set(c))), len(c))).to_numpy()
els = sorted({e for c in comps for e in c})
ei = {e: i for i, e in enumerate(els)}
X = np.zeros((len(U), len(els)), dtype=np.float32)
for r, c in enumerate(comps):
    s = sum(c.values())
    for e, n in c.items():
        X[r, ei[e]] = n / s

rng = np.random.default_rng(0)
out_idx = np.flatnonzero(is_out)
pool_idx = np.flatnonzero(~is_out)
by_cs, by_mk = {}, {}
for i in rng.permutation(pool_idx):
    by_cs.setdefault(chemsys[i], []).append(i)
    by_mk.setdefault(magkey[i], []).append(i)
used = np.zeros(len(U), bool)


def take(lst):
    while lst:
        j = lst.pop()
        if not used[j]:
            return j
    return None


ctrl, tier = {}, {}
for i in rng.permutation(out_idx):
    j = take(by_cs.get(chemsys[i], []))
    t = 1
    if j is None:
        j, t = take(by_mk.get(magkey[i], [])), 2
    if j is None:
        d = np.abs(X - X[i]).sum(1)
        d[is_out | used] = np.inf
        j, t = int(np.argmin(d)), 3
    used[j] = True
    ctrl[i], tier[i] = j, t

rows = []
for i in out_idx:
    rows.append(dict(material_id=U[i], group="outlier", pair=U[i], tier=tier[i]))
    rows.append(dict(material_id=U[ctrl[i]], group="control", pair=U[i], tier=tier[i]))
sets = pd.DataFrame(rows)
# Alexandria sample: 1,500 random outliers (seed 0) and their controls
alex_pairs = set(np.random.default_rng(0).choice(np.sort(U[out_idx].to_numpy()), 1500, replace=False))
sets["alex_sample"] = sets.pair.isin(alex_pairs)
sets["has_mag"] = sets.material_id.map(lambda m: bool(MAG & set(comp(wbm.at[m, "formula"]))))
sets["top10_mean_err"] = sets.material_id.map(pd.Series(E.mean(1), index=U))

need = set(sets.material_id)
n_scan, mag_fields, bad, found = 0, Counter(), Counter(), 0
with gzip.open(out / "structures.jsonl.gz", "wt") as fo:
    for s in range(1, 6):
        ents = json.loads(bz2.open(Path(mc_dir) / f"step_{s}.json.bz2").read())["entries"]
        for k, e in enumerate(ents):
            n_scan += 1
            if e.get("data"):
                mag_fields["entry_data:" + ",".join(sorted(e["data"]))] += 1
            for site in e["structure"]["sites"]:
                if site.get("properties"):
                    mag_fields["site_props:" + ",".join(sorted(site["properties"]))] += 1
            mid = f"wbm-{s}-{k + 1}"
            if mid not in need:
                continue
            cw = comp(wbm.at[mid, "formula"])
            if {el: float(n) for el, n in e["composition"].items()} != cw:
                bad["composition_mismatch"] += 1
                continue
            if abs(e["energy"] - wbm.at[mid, "uncorrected_energy_from_cse"]) > 1e-3:
                bad["energy_mismatch"] += 1
                continue
            found += 1
            fo.write(json.dumps(dict(material_id=mid, energy=e["energy"], structure=e["structure"])) + "\n")
        print("step", s, len(ents), "found so far", found, flush=True)

sets.to_csv(out / "sets.csv", index=False)
res = dict(
    n_unique=int(len(U)),
    n_outliers=int(is_out.sum()),
    n_controls=int((sets.group == "control").sum()),
    control_tier_counts={str(k): int(v) for k, v in sets[sets.group == "control"].tier.value_counts().sort_index().items()},
    frac_has_mag=dict(outlier=round(float(sets[sets.group == "outlier"].has_mag.mean()), 4),
                      control=round(float(sets[sets.group == "control"].has_mag.mean()), 4)),
    n_cse_entries_scanned=n_scan,
    cse_magnetisation_or_data_fields=dict(mag_fields),
    structures_extracted=found,
    structures_dropped=dict(bad),
    n_alex_sample_pairs=len(alex_pairs),
)
print(json.dumps(res, indent=1))
(out / "build_sets.json").write_text(json.dumps(res, indent=1))
