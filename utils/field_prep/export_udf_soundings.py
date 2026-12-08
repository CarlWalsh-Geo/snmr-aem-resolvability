#!/usr/bin/env python3
"""export_udf_soundings.py — pull the chosen fiducials out of the .dat.

The UDF delivery is 4.58 GB, so rather than materialising it the chosen
records are seek-read by record number (udf_nav.parquet carries `rec`). Only
the Z component is exported, LM gates 9-26 and HM gates 16-38, which is every
gate the delivery carries.

Noise model, from AUS_10087_report.pdf (p.~33):

    "A nominal uncertainty of 3% was applied to each datum, as well as the
     calculated relative uncertainty as provided with the EM data."

so  sigma_i = |d_i| * sqrt(0.03^2 + RUNC_i^2),  identical to Ord-Keep.

  python export_udf_soundings.py --src <stem> --sites sites_udf.csv [--out DIR]

Neither the delivery nor sites_udf.csv is held here -- both are field data.
--src defaults to UDF_AEM_SRC and --sites to UDF_SITES in the environment.
See export_ud42.py for the one site this batch cannot select, and why.
"""
from __future__ import annotations
import json, os
import numpy as np, pandas as pd
import aseg_gdf as A

import argparse, csv, sys
NOMINAL_UNC = 0.03
SRC = OUT = None     # set by main() from the command line


def chosen_sites(path):
    """has_snmr and within 200 m of a fiducial. UD42 fails both for the reason
    export_ud42.py documents, and is exported separately."""
    with open(path) as fh:
        return [r["Field_ID"] for r in csv.DictReader(fh)
                if r["has_snmr"] == "True" and r["aem_sep_m"]
                and float(r["aem_sep_m"]) < 200.0]


def read_records(recs):
    """Byte-exact read of the chosen records, without touching the rest."""
    defn = A.read_dfn(SRC + ".dfn")
    reclen = A.record_length(SRC + ".dat")
    out = {}
    with open(SRC + ".dat", "rb") as fh:
        for r in sorted(set(recs)):
            fh.seek(int(r) * reclen)
            buf = fh.read(reclen)
            out[r] = np.frombuffer(buf, dtype=np.uint8, count=reclen).reshape(1, reclen)
    return defn, out


def main():
    global SRC, OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.environ.get("UDF_AEM_SRC"),
                    help="ASEG-GDF2 delivery stem, .dfn and .dat alongside")
    ap.add_argument("--sites", default=os.environ.get("UDF_SITES"),
                    help="sites_udf.csv; field data, outside the repository")
    ap.add_argument("--out", default="aem_soundings",
                    help="output directory. OUTSIDE the repository")
    a = ap.parse_args()
    if not a.src or not a.sites:
        sys.exit("--src and --sites are required (or set UDF_AEM_SRC / UDF_SITES)")
    SRC, OUT = a.src, a.out

    os.makedirs(OUT, exist_ok=True)
    sel = chosen_sites(a.sites)
    s = pd.read_csv(a.sites).set_index("Field_ID").loc[sel].reset_index()
    defn, blocks = read_records(s.aem_rec.values)
    by = {f.name: f for f in defn.fields}

    man = []
    for _, r in s.iterrows():
        blk = blocks[int(r.aem_rec)]
        g = lambda n: A.column(blk, by[n])
        # gate arrays: aseg_gdf.column returns the first element only, so pull
        # every element of the repeated field explicitly
        def arr(name):
            f = by[name]
            return np.array([A._to_float(blk, f, k, np.float64)[0]
                             for k in range(f.count)])
        d_lm, d_hm = arr("LM_Z"), arr("HM_Z")
        u_lm, u_hm = arr("RUNC_LM_Z"), arr("RUNC_HM_Z")
        s_lm = np.abs(d_lm) * np.hypot(NOMINAL_UNC, u_lm)
        s_hm = np.abs(d_hm) * np.hypot(NOMINAL_UNC, u_hm)
        ok_lm, ok_hm = np.isfinite(d_lm) & (d_lm != 0), np.isfinite(d_hm) & (d_hm != 0)

        df = pd.DataFrame({
            "moment": ["LM"] * ok_lm.sum() + ["HM"] * ok_hm.sum(),
            "gate": list(np.arange(9, 9 + len(d_lm))[ok_lm]) +
                    list(np.arange(16, 16 + len(d_hm))[ok_hm]),
            "d_pV": list(d_lm[ok_lm]) + list(d_hm[ok_hm]),
            "runc": list(u_lm[ok_lm]) + list(u_hm[ok_hm]),
            "sigma_pV": list(s_lm[ok_lm]) + list(s_hm[ok_hm])})
        p = f"{OUT}/{r.Field_ID}.csv"
        df.to_csv(p, index=False)
        man.append(dict(field_id=r.Field_ID, csv=p, line=int(r.aem_line),
                        fiducial=float(r.aem_fiducial), rec=int(r.aem_rec),
                        height_m=float(g("Frame_Height")[0]),
                        dtm_m=float(g("DTM_AHD")[0]),
                        easting=float(g("Easting")[0]), northing=float(g("Northing")[0]),
                        sep_m=float(r.aem_sep_m), plm=float(g("Powerline_Monitor")[0]),
                        n_lm=int(ok_lm.sum()), n_hm=int(ok_hm.sum()),
                        bore=r.bore, bore_sep_m=float(r.bore_sep_m),
                        bore_td_m=float(r.bore_td)))
        print(f"  {r.Field_ID}: {ok_lm.sum()} LM + {ok_hm.sum()} HM gates, "
              f"height {man[-1]['height_m']:.1f} m, AEM sep {r.aem_sep_m:.0f} m, "
              f"PLM {man[-1]['plm']:.1f}")
    # na_rep: aem_lib.manifest() parses the bore columns as numbers
    pd.DataFrame(man).to_csv(f"{OUT}/manifest.csv", index=False, na_rep="NaN")
    json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
    print(f"wrote {OUT}/manifest.csv ({len(man)} sites)")


if __name__ == "__main__":
    main()
