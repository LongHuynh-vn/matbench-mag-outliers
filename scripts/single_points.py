"""Single-point energies of MACE-MPA-0 or ORB-v3 on WBM DFT-relaxed structures (test b in ../PREREGISTER.md).

Checkpoints are the ones behind the matbench-discovery leaderboard entries:
  mace: mace_mp(model="medium-mpa-0")  (mace-mpa-0)
  orb:  orb_v3_conservative_inf_mpa     (orb-v3, orb-v3-conservative-inf-mpa-20250404.ckpt)
Usage: python -I single_points.py <mace|orb> <device> <dtype float32|float64> <structures.jsonl.gz> <out.csv> [limit]
Resumable: material_ids already in <out.csv> are skipped. Writes material_id, n_atoms, e_sp (eV, total), fmax (eV/A).
"""

import gzip
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor

torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "4")))  # cap CPU threads at 4 by default
model, device, dtype, struct_path, out_path = sys.argv[1:6]
limit = int(sys.argv[6]) if len(sys.argv) > 6 else None

if model == "mace":
    from mace.calculators import mace_mp

    # the checkpoint is stored in float64, which MPS cannot load: build on CPU, cast, then move
    calc = mace_mp(model="medium-mpa-0", device="cpu", default_dtype=dtype)
    if device != "cpu":
        calc.models = [m.to(device) for m in calc.models]
        calc.device = torch.device(device)
elif model == "orb":
    from orb_models.forcefield import pretrained
    from orb_models.forcefield.inference.calculator import ORBCalculator

    prec = "float32-high" if dtype == "float32" else "float64"
    orbff, adapter = pretrained.orb_v3_conservative_inf_mpa(device=device, precision=prec)
    calc = ORBCalculator(orbff, adapter, device=device)
else:
    raise SystemExit(f"unknown model {model}")

out = Path(out_path)
done = set()
if out.exists():
    done = {ln.split(",")[0] for ln in out.read_text().splitlines()[1:]}
else:
    out.write_text("material_id,n_atoms,e_sp,fmax\n")

t0, n = time.time(), 0
with gzip.open(struct_path, "rt") as fi, out.open("a") as fo:
    for ln in fi:
        if limit is not None and n >= limit:
            break
        d = json.loads(ln)
        if d["material_id"] in done:
            continue
        atoms = AseAtomsAdaptor.get_atoms(Structure.from_dict(d["structure"]))
        atoms.calc = calc
        e = float(atoms.get_potential_energy())
        f = float(np.abs(atoms.get_forces()).max())
        fo.write(f"{d['material_id']},{len(atoms)},{e:.6f},{f:.5f}\n")
        n += 1
        if n % 500 == 0:
            fo.flush()
            print(f"{model} {n} done, {(time.time() - t0) / n * 1000:.0f} ms/structure", flush=True)
print(f"{model} finished {n} new structures in {time.time() - t0:.0f} s", flush=True)
