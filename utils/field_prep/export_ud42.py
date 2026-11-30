#!/usr/bin/env python3
"""export_ud42.py -- the AEM sounding at SMR_UD42, into the field archive.

Produces the one file the committed workflow starts from: a per-gate CSV with
`moment`, `gate`, `d_pV`, `runc`, `sigma_pV`, which fieldrun/common/aem_lib.jl
`load_gates` reads. Without this step nothing downstream is reproducible from
the repository alone.

Same seek-read and the same noise model as export_udf_soundings.py:
    sigma_i = |d_i| * sqrt(0.03^2 + RUNC_i^2)
from AUS_10087_report.pdf p.33. Only the Z component, LM gates 9-26 and
HM gates 16-38, which is every gate the delivery carries.

WHY A SEPARATE SCRIPT. export_udf_soundings.py selects its sites from
sites_udf.csv on has_snmr == True and aem_sep_m < 200, and rewrites
aem_soundings/manifest.csv for all of them. UD42 fails both tests in that file
-- has_snmr is False and aem_sep_m reads 214518 -- and re-running the batch
would overwrite a manifest that other work depends on.

THE 214518 m IS A PROJECTION ERROR, not a real separation. UD42's survey
metadata is WGS84 UTM zone 54S; every other UDF site and the AEM navigation
are MGA zone 55. Comparing a zone-54 easting with MGA55 navigation puts the
site 215 km from the survey. Reprojected, the nearest fiducial is 69.9 m away
-- comparable with UD21's 67 m. The site was dismissed as unpaired on the
strength of that error, so the reprojection below is the point of the script
and not incidental plumbing.

NO SITE COORDINATES ARE HELD HERE. The antenna centroid and the projection are
read from the site's own SiteInfo params file in the archive, which is where
the field data lives. Earlier revisions of this script carried the zone-54
centroid as a literal; that is survey data and does not belong in the
repository. Reading it also makes the script correct for any site and any
zone rather than for UD42 alone.

INPUTS, none of them in the repository:
  --src     the ASEG-GDF2 delivery stem (.dfn + .dat alongside)
  --nav     udf_nav.parquet, from udf_nav.py
  --params  <site>_params.txt, carrying "Projection:" and "Antenna centroid:"
  --arch    where to write; OUTPUT GOES OUTSIDE THE REPOSITORY

  python export_ud42.py --src ... --nav ... --params ... --arch ...

Defaults come from UDF_AEM_SRC, UDF_NAV, UDF_SITEINFO and FIELD_ARCHIVE in the
environment, so a path appears neither here nor on the command line.
"""
from __future__ import annotations
import argparse, os, re, sys
import numpy as np, pandas as pd
import aseg_gdf as A
from pyproj import Transformer

NOMINAL_UNC = 0.03
SITE = "SMR_UD42"
# MGA/GDA2020 zone 55 is what the .dfn declares (EPSGCODE=7855) and what the
# navigation is in; see udf_nav.py on the .des contradicting itself.
EPSG_NAV = 28355
_ZONE = re.compile(r"UTM[_ ]?Zone[_ ]?(\d{1,2})\s*([NS])", re.I)
_POINT = re.compile(r"POINT\s*\(\s*([-\d.]+)\s+([-\d.]+)\s*\)")


def read_site_params(path):
    """The antenna centroid and its EPSG, from the site's own params file.

    Returns (easting, northing, epsg). The projection line is parsed rather
    than assumed: UD42 is zone 54S where every other UDF site is 55, and
    assuming otherwise is the error this script exists to undo.
    """
    txt = open(path).read()
    mz = _ZONE.search(txt)
    if not mz:
        raise SystemExit(f"{path}: no 'UTM Zone <n><N|S>' in the Projection line")
    zone, hemi = int(mz.group(1)), mz.group(2).upper()
    # WGS84 UTM: 326xx north, 327xx south
    epsg = (32600 if hemi == "N" else 32700) + zone
    i = txt.find("Antenna centroid:")
    if i < 0:
        raise SystemExit(f"{path}: no 'Antenna centroid:' section")
    mp = _POINT.search(txt, i)
    if not mp:
        raise SystemExit(f"{path}: no POINT (e n) under 'Antenna centroid:'")
    return float(mp.group(1)), float(mp.group(2)), epsg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.environ.get("UDF_AEM_SRC"),
                    help="ASEG-GDF2 delivery stem, .dfn and .dat alongside")
    ap.add_argument("--nav", default=os.environ.get("UDF_NAV", "udf_nav.parquet"),
                    help="navigation parquet from udf_nav.py")
    ap.add_argument("--params", default=None,
                    help=f"{SITE}_params.txt; default $UDF_SITEINFO/{SITE}_params.txt")
    ap.add_argument("--arch", default=os.environ.get("FIELD_ARCHIVE"),
                    help="archive root; written to <arch>/aem/. OUTSIDE the repo")
    a = ap.parse_args()

    if a.params is None and os.environ.get("UDF_SITEINFO"):
        a.params = os.path.join(os.environ["UDF_SITEINFO"], f"{SITE}_params.txt")
    for k in ("src", "nav", "params", "arch"):
        if not getattr(a, k):
            sys.exit(f"--{k} is required (or set the matching environment variable); "
                     "see the module docstring")

    e_site, n_site, epsg_site = read_site_params(a.params)
    print(f"{SITE} params: EPSG:{epsg_site} centroid read from "
          f"{os.path.basename(a.params)}")
    if epsg_site != EPSG_NAV:
        print(f"  reprojecting EPSG:{epsg_site} -> EPSG:{EPSG_NAV} before the "
              "nearest-fiducial search")
    tr = Transformer.from_crs(f"EPSG:{epsg_site}", f"EPSG:{EPSG_NAV}", always_xy=True)
    e_nav, n_nav = tr.transform(e_site, n_site)

    nav = pd.read_parquet(a.nav)
    dist = np.hypot(nav.Easting.values - e_nav, nav.Northing.values - n_nav)
    i = int(np.argmin(dist))
    r = nav.iloc[i]
    print(f"nearest fiducial {dist[i]:.1f} m: line {r.Line:.0f} "
          f"fid {r.Fiducial:.0f} rec {r.rec:.0f}")

    defn = A.read_dfn(a.src + ".dfn")
    reclen = A.record_length(a.src + ".dat")
    with open(a.src + ".dat", "rb") as fh:
        fh.seek(int(r.rec) * reclen)
        blk = np.frombuffer(fh.read(reclen), dtype=np.uint8,
                            count=reclen).reshape(1, reclen)
    by = {f.name: f for f in defn.fields}

    def arr(name):
        f = by[name]
        return np.array([A._to_float(blk, f, k, np.float64)[0] for k in range(f.count)])

    def one(name):
        return float(A.column(blk, by[name])[0])

    d_lm, d_hm = arr("LM_Z"), arr("HM_Z")
    u_lm, u_hm = arr("RUNC_LM_Z"), arr("RUNC_HM_Z")
    s_lm = np.abs(d_lm) * np.hypot(NOMINAL_UNC, u_lm)
    s_hm = np.abs(d_hm) * np.hypot(NOMINAL_UNC, u_hm)
    ok_lm = np.isfinite(d_lm) & (d_lm != 0)
    ok_hm = np.isfinite(d_hm) & (d_hm != 0)

    outdir = os.path.join(a.arch, "aem")
    os.makedirs(outdir, exist_ok=True)
    df = pd.DataFrame({
        "moment": ["LM"] * ok_lm.sum() + ["HM"] * ok_hm.sum(),
        "gate":   list(np.arange(9, 9 + len(d_lm))[ok_lm]) +
                  list(np.arange(16, 16 + len(d_hm))[ok_hm]),
        "d_pV":   list(d_lm[ok_lm]) + list(d_hm[ok_hm]),
        "runc":   list(u_lm[ok_lm]) + list(u_hm[ok_hm]),
        "sigma_pV": list(s_lm[ok_lm]) + list(s_hm[ok_hm])})
    df.to_csv(os.path.join(outdir, f"{SITE}.csv"), index=False)

    man = [dict(field_id=SITE, csv=f"{SITE}.csv", line=int(r.Line),
                fiducial=float(r.Fiducial), rec=int(r.rec),
                height_m=one("Frame_Height"), dtm_m=one("DTM_AHD"),
                easting=one("Easting"), northing=one("Northing"),
                sep_m=float(dist[i]), plm=one("Powerline_Monitor"),
                n_lm=int(ok_lm.sum()), n_hm=int(ok_hm.sum()),
                bore="none", bore_sep_m=float("nan"), bore_td_m=float("nan"))]
    pd.DataFrame(man).to_csv(os.path.join(outdir, "manifest.csv"), index=False)
    print(f"  {ok_lm.sum()} LM + {ok_hm.sum()} HM gates, "
          f"height {man[0]['height_m']:.1f} m, PLM {man[0]['plm']:.2f}")
    print(f"wrote {outdir}/{SITE}.csv and manifest.csv")


if __name__ == "__main__":
    main()
