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
julia --project=. tools/make_report.jl --col 3P   --name "Test one"            --out figures/report_3P_uniform.html
julia --project=. tools/make_report.jl --col 2Pv2 --name "Test one, brackish"  --out figures/report_2Pv2_uniform.html
julia --project=. tools/make_report.jl --col 3S   --name "Test two"            --out figures/report_3S_uniform.html
julia --project=. tools/make_report.jl --col 2Sv2 --name "Test two, brackish"  --out figures/report_2Sv2_uniform.html
```

`--col` names the column inside a uniform-gate run folder and picks up its
shards; the `--aem`, `--snmr`, `--gate` and `--smooth` defaults follow from it.

## Field sites

A field page takes `--notruth` (there is no truth to draw), `--aemdraws`
pointing at `aem_td_<site>.jld2`, `--gatefile` for the profile, and the loop
geometry through `--loopside`, `--incdeg` and `--bet`. With `--gatefile` set the
page disables the smoothest-model toggle, because the field profile keeps one
model per node under adaptive damping and there is no ladder to choose from.

Field pages are output too, and carry per-cell posterior percentiles for a real
site, so they are not committed for a second reason as well.
