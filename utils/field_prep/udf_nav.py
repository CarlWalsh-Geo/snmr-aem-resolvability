#!/usr/bin/env python3
"""udf_nav.py — navigation-only index of the UDF AEM delivery.

The delivery is 4.58 GB / 1.76 M records. Site selection needs only the
position of each fiducial, so this streams the .dat once and writes a small
parquet with the navigation fields. The gates for the handful of chosen
soundings are pulled afterwards by record number (see export_udf_soundings.py),
which avoids materialising the whole survey.

Deliberately single-threaded and nice'd: the machine is shared.

  python udf_nav.py --src <delivery stem> [--out udf_nav.parquet] [--rows 100000]

The delivery stem is not held here: pass --src, or set UDF_AEM_SRC. The .dat
and the parquet it writes are field data and live outside the repository.
"""
from __future__ import annotations
import argparse, time
import numpy as np, pyarrow as pa, pyarrow.parquet as pq
import aseg_gdf as A

import os, sys
# EPSGCODE=7855 in the .dfn (GDA2020 MGA zone 55). The .des contradicts itself
# in two places (zone 50 and zone 53); the dfn and the SMR metadata agree on 55.
EPSG = 7855
KEEP = ["Line", "Fiducial", "Easting", "Northing", "Frame_Height", "DTM_AHD",
        "GPS_Altitude", "Powerline_Monitor", "Curr_LM", "Curr_HM"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.environ.get("UDF_AEM_SRC"),
                    help="ASEG-GDF2 delivery stem, .dfn and .dat alongside")
    ap.add_argument("--out", default="udf_nav.parquet")
    ap.add_argument("--rows", type=int, default=100_000)
    a = ap.parse_args()
    if not a.src:
        sys.exit("--src is required (or set UDF_AEM_SRC)")
    SRC, OUT = a.src, a.out

    defn = A.read_dfn(SRC + ".dfn")
    reclen = A.record_length(SRC + ".dat")
    byname = {f.name: f for f in defn.fields}
    missing = [k for k in KEEP if k not in byname]
    if missing:
        raise SystemExit(f"fields not in the dfn: {missing}")

    schema = pa.schema([(k, pa.float64()) for k in KEEP] + [("rec", pa.int64())])
    w = pq.ParquetWriter(OUT, schema, compression="zstd")
    n, t0 = 0, time.time()
    for nblk, block in A.iter_blocks(SRC + ".dat", reclen, rows=a.rows):
        cols = {k: A.column(block, byname[k]) for k in KEEP}
        cols["rec"] = np.arange(n, n + nblk, dtype=np.int64)
        w.write_table(pa.table(cols, schema=schema))
        n += nblk
        if n % 500_000 < a.rows:
            print(f"  {n:,} records  {time.time()-t0:.0f}s", flush=True)
    w.close()
    print(f"wrote {OUT}: {n:,} records in {time.time()-t0:.0f}s (EPSG:{EPSG})")


if __name__ == "__main__":
    main()
