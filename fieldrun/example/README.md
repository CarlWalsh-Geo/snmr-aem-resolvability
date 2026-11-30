# The field input set — what to supply, and where

**This directory holds no data.** The repository contains no AEM or SMR survey
data, no bore logs, no site coordinates, and nothing from which the raw data
could be reconstructed. What was here previously — a two-site extract, 12
files, 1.59 MB — has been removed from the tree.

A control file names the input set through a placeholder, so it states the
*shape* of the input without carrying any of it:

```toml
[paths]
sites       = "${FIELD_DATA}/sites.csv"
snmr_meta   = "${FIELD_DATA}/snmr_metadata.csv"
snmr_dir    = "${FIELD_DATA}/snmr"
aem_sounds  = "${FIELD_DATA}/aem/soundings"
aem_nav     = "${FIELD_DATA}/aem/nav_clip.parquet"
aem_system  = "${FIELD_DATA}/aem/system/UDF_AEM_Data"
```

`${VAR}` and `$VAR` in any `[paths]` entry are expanded from the environment by
`fieldrun/common/fieldconfig.jl`. An unset variable is an error that names the
variable and the key, rather than a missing-file error further down.

```sh
export FIELD_DATA=/path/to/field_archive/udf
julia --project=. fieldrun/run.jl --config fieldrun/config/udf_example.toml
```

## What `$FIELD_DATA` must contain

| path | what it is |
|---|---|
| `sites.csv` | the site table: one row per site, with the AEM line/record and separation |
| `snmr_metadata.csv` | per-site SNMR acquisition: loop geometry, pulse length, inclination, `B_e` |
| `snmr/<site>*.mat` | the processed SNMR sounding; `[snmr] mat_preference` picks between variants |
| `aem/soundings/<site>.csv` | per-gate AEM: `moment`, `gate`, `d_pV`, `runc`, `sigma_pV` |
| `aem/soundings/manifest.csv` | per-site scalars: frame height, DTM, position, separation, powerline monitor |
| `aem/nav_clip.parquet` | navigation for the lines the sites sit on |
| `aem/system/<stem>.des` | the SkyTEM system description, parsed at load time by `udf_system.jl` |
| `aem/system/<stem>.dfn` | the ASEG-GDF2 field definitions |

`utils/field_prep/` builds the two AEM CSVs and the navigation parquet from an
ASEG-GDF2 delivery; see its README. The SNMR `.mat` files come from the
processing chain, not from this repository.

## Checking a copy

`SHA256SUMS` is kept — file names and checksums are the one thing the standing
rule does allow to be recorded here, and they let a reader confirm their copy
is the same one the published results were produced from:

```sh
cd $FIELD_DATA && sha256sum -c /path/to/repo/fieldrun/example/SHA256SUMS
```

## Release status

Publication of the input set is a Geoscience Australia decision. If you need it
and do not have it, ask the authors; it is not in this repository and will not
be added to it.
