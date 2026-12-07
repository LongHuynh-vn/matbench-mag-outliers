"""Test (c)/(a') in ../PREREGISTER.md: find each sampled WBM material in Alexandria PBE (OPTIMADE) and compare.

For every material in the Alexandria sample (1,500 outliers + their 1,500 matched controls), query
https://alexandria.icams.rub.de/pbe/v1/structures by chemical_formula_reduced, structure-match the WBM DFT-relaxed
structure against every returned entry (StructureMatcher ltol=0.2, stol=0.3, angle_tol=5), keep the lowest-energy match.
Raw OPTIMADE responses are cached as untrusted downloads in <cache_dir>/<formula>.json.

Usage: python -I alexandria_match.py <sets.csv> <structures.jsonl.gz> <cache_dir> <out.csv> [n_http_workers]
"""

import gzip
import json
import math
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from functools import reduce
from pathlib import Path

import numpy as np
import pandas as pd
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Lattice, Structure

sets_path, struct_path, cache_dir, out_path = sys.argv[1:5]
n_workers = int(sys.argv[5]) if len(sys.argv) > 5 else 3
cache = Path(cache_dir)
cache.mkdir(parents=True, exist_ok=True)
BASE = "https://alexandria.icams.rub.de/pbe/v1/structures"
FIELDS = ("lattice_vectors,cartesian_site_positions,species_at_sites,nsites,_alexandria_energy,"
          "_alexandria_magnetic_moments,_alexandria_magnetization,_alexandria_hull_distance,"
          "_alexandria_formation_energy_per_atom")
MAG = {"V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Mo", "W", "Ce", "Eu", "Gd", "U", "Np", "Pu"}

sets = pd.read_csv(sets_path)
sets = sets[sets.alex_sample]
need = set(sets.material_id)
wbm = {}
with gzip.open(struct_path, "rt") as fi:
    for ln in fi:
        d = json.loads(ln)
        if d["material_id"] in need:
            wbm[d["material_id"]] = d


def optimade_formula(struct):
    amt = {el.symbol: int(round(n)) for el, n in struct.composition.items()}
    g = reduce(math.gcd, amt.values())
    return "".join(f"{e}{amt[e] // g if amt[e] // g > 1 else ''}" for e in sorted(amt))


def fetch(formula):
    f = cache / f"{formula}.json"
    if f.exists():
        return json.loads(f.read_text())
    q = urllib.parse.urlencode({"filter": f'chemical_formula_reduced="{formula}"', "response_fields": FIELDS,
                                "page_limit": 100})
    url, data = f"{BASE}?{q}", []
    while url:
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    page = json.load(r)
                break
            except Exception as e:  # noqa: BLE001
                if attempt == 4:
                    raise
                time.sleep(5 * (attempt + 1))
        data += page.get("data", [])
        url = (page.get("links") or {}).get("next")
        if isinstance(url, dict):
            url = url.get("href")
    f.write_text(json.dumps(data))
    return data


structs = {m: Structure.from_dict(d["structure"]) for m, d in wbm.items()}
formulas = {m: optimade_formula(s) for m, s in structs.items()}
uniq = sorted(set(formulas.values()))
print(f"{len(structs)} materials, {len(uniq)} formulas", flush=True)
t0 = time.time()
with ThreadPoolExecutor(n_workers) as ex:
    for k, _ in enumerate(ex.map(fetch, uniq)):
        if (k + 1) % 200 == 0:
            print(f"fetched {k + 1}/{len(uniq)} in {time.time() - t0:.0f} s", flush=True)

sm = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5, primitive_cell=True, scale=True)
rows = []
for k, (m, s) in enumerate(structs.items()):
    entries = json.loads((cache / f"{formulas[m]}.json").read_text())
    e_wbm = wbm[m]["energy"] / len(s)
    row = dict(material_id=m, formula_reduced=formulas[m], n_alex_formula=len(entries), e_wbm_pa=e_wbm, matched=False)
    best_any, best = None, None
    for x in entries:
        a = x["attributes"]
        if a.get("_alexandria_energy") is None:
            continue
        e_pa = a["_alexandria_energy"] / a["nsites"]
        best_any = e_pa if best_any is None else min(best_any, e_pa)
        try:
            sa = Structure(Lattice(a["lattice_vectors"]), a["species_at_sites"], a["cartesian_site_positions"],
                           coords_are_cartesian=True)
            ok = sm.fit(s, sa)
        except Exception:  # noqa: BLE001
            ok = False
        if ok and (best is None or e_pa < best[0]):
            best = (e_pa, x["id"], a, sa)
    row["alex_min_e_pa_any"] = best_any
    if best is not None:
        e_pa, aid, a, sa = best
        mom = np.abs(np.array(a.get("_alexandria_magnetic_moments") or [np.nan] * a["nsites"], dtype=float))
        is_mag_site = np.array([sp in MAG for sp in a["species_at_sites"]])
        row.update(matched=True, alex_id=aid, e_alex_pa=e_pa, dA=e_pa - e_wbm, alex_nsites=a["nsites"],
                   alex_max_abs_moment=float(np.nanmax(mom)) if mom.size else np.nan,
                   alex_moment_per_mag_atom=float(mom[is_mag_site].mean()) if is_mag_site.any() else np.nan,
                   alex_abs_magnetization_pa=abs(a.get("_alexandria_magnetization") or 0.0) / a["nsites"],
                   alex_hull_distance=a.get("_alexandria_hull_distance"))
    rows.append(row)
    if (k + 1) % 250 == 0:
        print(f"matched {k + 1}/{len(structs)}; match rate so far {np.mean([r['matched'] for r in rows]):.3f}",
              flush=True)
df = pd.DataFrame(rows).merge(sets[["material_id", "group", "pair", "tier", "has_mag"]], on="material_id")
df.to_csv(out_path, index=False)
print(df.groupby("group")[["matched"]].mean(), flush=True)
