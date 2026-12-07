"""Build `inventory.csv` from a Matbench Discovery `models/` directory.

Extracts each model's `model_key`, Figshare discovery prediction URL and byte size,
and YAML-reported `unique_prototypes` F1/MAE into a CSV consumed by
`download_preds.py`, `discovery_headroom.py`, and `analyze.py`.

Usage: python -I scripts/build_inventory.py <matbench_discovery_models_dir> <out_inventory.csv>
"""

import csv
import sys
from pathlib import Path

import yaml


def main():
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python -I scripts/build_inventory.py <models_dir> <out_inventory.csv>")
    models_dir, out_path = Path(sys.argv[1]), Path(sys.argv[2])
    rows = []
    for yml in sorted(models_dir.glob("*/*.yml")):
        d = yaml.safe_load(yml.read_text(encoding="utf-8"))
        if not isinstance(d, dict) or not d.get("model_key"):
            continue
        disc = (d.get("metrics") or {}).get("discovery") or {}
        if not isinstance(disc, dict):
            continue
        pf = disc.get("pred_file") or {}
        if not isinstance(pf, dict) or not pf.get("url"):
            continue
        up = disc.get("unique_prototypes") or {}
        rows.append({
            "key": d["model_key"],
            "disc_url": pf["url"],
            "disc_size": int(pf.get("size") or 0),
            "F1_uniq": up.get("F1", ""),
            "MAE_uniq": up.get("MAE", ""),
        })
    rows.sort(key=lambda r: r["key"])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["key", "disc_url", "disc_size", "F1_uniq", "MAE_uniq"])
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} models to {out_path}")


if __name__ == "__main__":
    main()
