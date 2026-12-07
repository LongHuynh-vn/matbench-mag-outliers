"""Download released Matbench Discovery per-material prediction files via the figshare API.

figshare.com/ndownloader returns an HTML bot challenge (HTTP 202/403); api.figshare.com/v2/file/download/<id> works.
Usage: python -I download_preds.py <inventory.csv> <url_col> <size_col> <out_dir> [max_mb]
Each file goes into its own fresh subdirectory <out_dir>/<model_key>/. Sizes are checked against the YAML.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd

inv, url_col, size_col, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
max_mb = float(sys.argv[5]) if len(sys.argv) > 5 else 200
df = pd.read_csv(inv)
df = df[df[url_col].notna()]
for _, r in df.iterrows():
    fid = str(r[url_col]).rstrip("/").split("/")[-1]
    if r[size_col] / 1e6 > max_mb:
        print("skip (too big)", r.key, r[size_col])
        continue
    d = out / r.key
    d.mkdir(parents=True, exist_ok=True)
    f = d / "pred.gz"
    if f.exists() and f.stat().st_size == int(r[size_col]):
        continue
    subprocess.run(["curl", "-sL", "-o", str(f), f"https://api.figshare.com/v2/file/download/{fid}"], check=True)
    ok = f.stat().st_size == int(r[size_col])
    print(r.key, f.stat().st_size, "OK" if ok else f"SIZE MISMATCH (yaml {r[size_col]})")
