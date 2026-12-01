# Rebuilding a report page

The pages are **output**, not source. `tools/make_report.jl` writes the `.html`
and a `.json` beside it, and `.gitignore` excludes both: a page committed to the
tree would be a build product whose own inputs are not in the tree, which is the
worst of the two options. Keep the generator, rebuild the page.

## What it needs

All four inputs live under `outputs/` or `gate_check/results/`, both ignored, so
they are produced by running the workflow — they are not in a clone.

| flag | default | produced by |
|---|---|---|
| `--aem` | `data/aem3P_b1e1,...e2,...e3,...e4` | the AEM trans-D ensembles |
| `--snmr` | `../synthetics/outputs/HYP_SYNTH/cond_C2_typical3PT.jld2` | the SNMR trans-D run |
| `--gate` | `gate_check/results/profile_3P_sed.jld2,gate_check/results/edges_3P_sed2.jld2` | `gate_check/uniform_gate.jl` then `uniform_edges.jl` |
| `--smooth` | `gate_check/results/smooth_3P_sed.jld2` | `gate_check/smoothest.jl` |
| `--out` | `figures/report_3P.html` | this script |

## The four paper columns

```sh
julia --project=. tools/make_report.jl --col 3P   --name "Test one"            --force --out figures/report_3P_uniform.html
julia --project=. tools/make_report.jl --col 2Pv2 --name "Test one, brackish"  --force --out figures/report_2Pv2_uniform.html
julia --project=. tools/make_report.jl --col 3S   --name "Test two"            --force --out figures/report_3S_uniform.html
julia --project=. tools/make_report.jl --col 2Sv2 --name "Test two, brackish"  --force --out figures/report_2Sv2_uniform.html
```

`--force` is needed on every rebuild and is NOT optional boilerplate. The
script refuses to overwrite an existing `--out` by default, because its only
output is that one file and a rebuild from different sources should not
silently replace a page whose provenance line says something else. Without the
flag each of the four exits 1 with `$OUTF exists. Pass --force to overwrite
it.`, which reads like a failure and is not one.

Run the four as separate commands rather than from a shell loop. A loop here
stopped after the first column with no error shown and left zero-byte logs for
the other three, so two of the four pages were silently not rebuilt; the
per-column exit status is what to check.

For which column is which, and the label swap that older figures predate, see
`docs/columns.md`. Not repeated here: it is the one place that owns it.

`--col` names the column inside a uniform-gate run folder and picks up its
shards; the `--aem`, `--snmr`, `--gate` and `--smooth` defaults follow from it.

## Field sites

A field page takes `--notruth` (there is no truth to draw), `--aemdraws`
pointing at `aem_td_<site>.jld2`, `--gatefile` for the profile, `--snmr` for the
SNMR trans-D run, and the loop geometry through `--loopside`, `--incdeg` and
`--bet`. With `--gatefile` set the page disables the smoothest-model toggle,
because the field profile keeps one model per node under adaptive damping and
there is no ladder to choose from.

```sh
julia --project=. tools/make_report.jl --notruth --force \
  --config   <survey petrophysics toml> \
  --aemdraws <outputs>/aem_td_<site>.jld2 \
  --gatefile <outputs>/aem_profile_<site>.jld2 \
  --snmr     <outputs>/smr_transd_<site>.jld2 \
  --loopside <m> --incdeg <deg> --bet <T> \
  --out figures/<site>_report.html
```

The three geometry numbers are not defaults and must come from the survey's own
system description, not from another site's page: `--loopside` is the SNMR loop
side in metres, `--incdeg` the field inclination, `--bet` the Earth field
magnitude in tesla. Taking them from the wrong site silently rescales the
kernel.

`--config` is REQUIRED with `--notruth` and has no default for a field site.
The porosity range, cementation exponent, mg/L per S/m and clay ceiling come
from it, and the salinity the page quotes is
`(sigma_bulk - clay) / theta^m * mg_per_sm`, so a config from the wrong basin
changes three of those four terms. There is no Birrindudu or UDF config yet, so
until there is, a field page has to be built with `--config
configs/synth_3P.toml` named deliberately. The provenance line then reads
`petrophysics synth_3P.toml` and flags it as a synthetic column; that flag is
accurate and should stay until a survey config replaces it.

Field pages are output too, and carry per-cell posterior percentiles for a real
site, so they are not committed for a second reason as well.
