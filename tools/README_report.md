# Rebuilding a report page

The pages are **output**, not source. `tools/make_report.jl` writes the `.html`
and a `.json` beside it, and `.gitignore` excludes both: a page committed to the
tree would be a build product whose own inputs are not in the tree, which is the
worst of the two options. Keep the generator, rebuild the page.

## What it needs

The inputs live under `data/`, `outputs/` or `gate_check/results/`, all
ignored, so they are produced by running the workflow — they are not in a
clone.

**Every default in this table is a 3P value.** None of them follows from
`--col`. A column other than 3P has to name all of them, which is what
`tools/make_paper_pages.sh` is for.

| flag | default (3P) | produced by |
|---|---|---|
| `--aem` | `data/aem3P_b1e1,...e2,...e3,...e4` | the AEM trans-D ensembles |
| `--snmr` | `../synthetics/outputs/HYP_SYNTH/cond_C2_typical3PT.jld2` | the SNMR trans-D run |
| `--truth` | `data/truth_murray3P.jld2` | Stage 0 |
| `--config` | `configs/synth_3P.toml` | in the tree |
| `--gate` | `gate_check/results/profile_3P_sed.jld2,gate_check/results/edges_3P_sed2.jld2` | `gate_check/uniform_gate.jl` then `uniform_edges.jl` |
| `--gatedir` | — | a uniform-window gate run folder; supersedes `--gate` |
| `--smooth` | `gate_check/results/smooth_3P_sed.jld2` | `gate_check/smoothest.jl` |
| `--sens` | `gate_check/results/sensdepth_3P.jld2` | the sensitivity DOI |
| `--smrdata` | `data/smr_data_murray3PT.jld2` | Stage 0; **without the matching one the page's SNMR data-fit panel is nearly empty**, which is how three of the four committed pages came to have no fit block while 3P had one |
| `--top`, `--base` | `7.5`, `23.5` | the window; the v2 columns are 17.5–33.5 |
| `--out` | `figures/report_3P.html` | this script |

## The four paper columns

```sh
./tools/make_paper_pages.sh          # all four
./tools/make_paper_pages.sh 2Sv2     # one
```

**Do not drive `make_report.jl` from `--col` alone.** `--col` selects the
shards inside the gate folder and nothing else — the script says so in its own
comment, "Only `--gatedir` uses it" — while TEN other things default to 3P:

`--aem`, `--snmr`, `--truth`, `--config`, `--gate`, `--sens`, `--smooth`,
`--smrdata`, `--top`, `--base`.

So `--col 2Sv2 --name "Test two, brackish"` and nothing else builds a page from
the 3P ensembles, the 3P truth, the 3P petrophysics config and the 3P window
7.5–23.5 m, puts "Test two, brackish" at the top of it, and **exits 0**. This
file used to carry exactly that command for all four columns, with a line
claiming the defaults "follow from" `--col`. They do not. Four pages were
rebuilt that way on 1 Dec 2026 and the substitution was caught only by
comparing the emitted `.json` against the committed pages — every one of them
reported `aem3P_m4c1e1-4`, `synth_3P.toml` and `win [7.5, 23.5]` regardless of
the column asked for.

`tools/make_paper_pages.sh` holds the per-column flags instead, recovered from
the committed pages' own `.json` (`aem_dirs`, `snmr_run`, `gate`, `pet`,
`win`), and refuses a column whose inputs are missing rather than letting a 3P
default stand in. Per-column logs go to `logs/page_<col>.log`.

`--force` is in the script and is NOT optional boilerplate. `make_report.jl`
refuses to overwrite an existing `--out` by default, because its only output is
that one file and a rebuild from different sources should not silently replace a
page whose provenance line says something else. Run by hand without the flag it
exits 1 with `$OUTF exists. Pass --force to overwrite it.`, which reads like a
failure and is not one.

Do not drive the four from a shell loop either. A loop stopped after the first
column with no error shown and left zero-byte logs for the other three, so two
pages were silently not rebuilt. The script checks each exit status.

For which column is which, and the label swap that older figures predate, see
`docs/columns.md`. Not repeated here: it is the one place that owns it.

## The paper's figures come out of the page

Not out of a second plotting script. `tools/export_figures.sh` renders the
page itself in figure mode, so a figure and the page cannot disagree about the
numbers — they are the same draw calls.

```sh
bash tools/check_page.sh   figures/report_3S_uniform.html
bash tools/export_figures.sh figures/report_3S_uniform.html depth figures/fig_depth_3S light
```

Views are `depth`, `aemfit` and `misfit`. Each run writes three files:

| file | what it is |
|---|---|
| `<stem>.png` | 4252 x 2128 px, which is 600 dpi across a 180 mm column — the canvas backing store really is 4x, not an upscaled screen grab |
| `<stem>.svg` | the page's own SVG recorder over the same draw calls, text left in the DOM |
| `<stem>.facts.txt` | the caption material: column, gate folders, SNMR and AEM runs, window, conductances tested, admissible count, threshold, selected C |

The `.facts.txt` is the reason this route is worth the headless Chrome
dependency. It carries the provenance **with** the figure, so a caption cannot
drift from what was drawn. A figure exported today records
`gate=... + results/reprice_20261202 (uniform window)`, which is how a reader
can tell it post-dates the one-rung re-pricing.

Run `check_page.sh` first. A page that builds is not a page that works: a
duplicated identifier once killed the whole script while the file still looked
right, and the slider never initialised.

**There is no matplotlib path.** `tools/make_figures.py` existed outside the
repository and re-implemented the panels; it drifted on both axes it could —
it knew only the `3P, 2P, 3S, 2S` columns while the pages of record are
`3P, 2Pv2, 3S, 2Sv2`, and it keyed its column off the file name so it could
only ever read the OLD non-uniform `report_<col>.json`. The static figures in
`figures/` dated 19–20 Nov 2026 came from it, which is why they pre-date the
gate that `paper-snapshot-20261124` declares of record. Re-export from the
page instead.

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
