# field_prep — getting a field AEM delivery into the format the workflow reads

The committed workflow starts at `fieldrun/common/aem_lib.jl` `load_gates`,
which reads a per-gate CSV. Until now the step that *produces* that CSV lived
outside the repository, on one machine, so nothing downstream was reproducible
from the repository alone. These files are that step.

## The chain

| | |
|---|---|
| `aseg_gdf.py` | **The** ASEG-GDF2 `.dfn`/`.dat` reader — the only one in the repository since 6 Dec 2026, when the converter's private copy was merged into it. The `.dfn` is the authority on field order, width and null value; nothing guesses from whitespace. Both GA record-type conventions, array fields, per-field NULLs, unkeyed descriptions, asterisk overflows, comment records, and the record-width assertion. Self-contained, numpy only; `--selftest` runs 24 checks on built-in fixtures. |
| `aseg_to_geoparquet.py` | the whole delivery to one GeoParquet with a WKB point column, streaming; CRS from the file's `EPSGCODE` or refused; missing values as Arrow nulls. Needs `pyarrow`; `--schema` and `--selftest` do not need a delivery. Was `util/aseg_to_geoparquet.py` until 6 Dec 2026. |
| `udf_nav.py` | streams the `.dat` once and writes a small navigation parquet (position per fiducial, plus `rec`). The delivery is 4.58 GB / 1.76 M records; this avoids materialising it. |
| `export_udf_soundings.py` | the batch export: sites with SNMR and within 200 m of a fiducial, seek-read by record number. |
| `export_ud42.py` | the single-site export for SMR_UD42, which the batch cannot select. See below. |

Output of the last two is the CSV `load_gates` reads: `moment`, `gate`,
`d_pV`, `runc`, `sigma_pV`, plus a per-site `manifest.csv` carrying frame
height, DTM, position, separation and the powerline monitor.

Noise model, AUS_10087_report.pdf p.33, identical in both exporters:

    sigma_i = |d_i| * sqrt(0.03^2 + RUNC_i^2)

Z component only, LM gates 9–26 and HM gates 16–38 — every gate the delivery
carries.

## Why UD42 is separate

`export_udf_soundings.py` selects on `has_snmr == True and aem_sep_m < 200`
and rewrites the batch manifest for every site it touches. UD42 fails both
tests in `sites_udf.csv`, and re-running the batch would overwrite a manifest
other work depends on.

The second failure was an error, not a fact. UD42's survey metadata is **WGS84
UTM zone 54S**; every other UDF site and the AEM navigation are **MGA zone
55**. Comparing a zone-54 easting against MGA55 navigation put the site
214,518 m from the survey, and it was dismissed as unpaired on that basis.
Reprojected, the nearest fiducial is **69.9 m** away, comparable with UD21's
67 m. The reprojection in `export_ud42.py` is the point of the script.

`read_site_params` parses the projection from the site's own params file rather
than assuming a zone, which is both the fix and the generalisation: assuming
zone 55 is exactly the mistake that lost the site.

## What is NOT here, and will not be

No field data, per the standing rule: no AEM or SMR survey data, no bore logs,
no site coordinates, and nothing from which the raw data could be
reconstructed. In particular **these scripts hold no coordinates**. An earlier
revision of `export_ud42.py` carried the zone-54 antenna centroid as a literal;
it is now read from the archive at run time.

Every input and output path is an argument or an environment variable:

| variable | what it points at |
|---|---|
| `UDF_AEM_SRC` | the ASEG-GDF2 delivery stem (`.dfn` and `.dat` alongside) |
| `UDF_NAV` | the navigation parquet written by `udf_nav.py` |
| `UDF_SITES` | `sites_udf.csv`, the site selection table |
| `UDF_SITEINFO` | the directory holding `<site>_params.txt` |
| `FIELD_ARCHIVE` | where output is written — **outside the repository** |

## Running it

    export UDF_AEM_SRC=.../UDF_AEM_Data        # no extension
    python udf_nav.py --out $UDF_NAV
    python export_udf_soundings.py --sites $UDF_SITES --out <archive>/aem
    python export_ud42.py --nav $UDF_NAV --params $UDF_SITEINFO/SMR_UD42_params.txt \
                          --arch <archive>

Needs `numpy`, `pandas`, `pyarrow` and `pyproj`.
