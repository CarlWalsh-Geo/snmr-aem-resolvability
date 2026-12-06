# The synthetic columns, and which figure needs which

Split out of `README.md` on 12 Nov 2026. The README follows one worked example,
`2P`, because that is all a reader needs to run the thing. Everything here is
per-column detail that only matters once you are rebuilding the paper's figures,
and most of it was measured the hard way.

## The columns

| tag | what it is |
|---|---|
| `3P` | test one, the unconfined Loxton-Parilla sands |
| `2P` | test two, the confined aquifer pair, and the README's worked example |
| `3S`, `2S` | saline controls of `3P` and `2P` |
| `3M`, `2M` | the paper's Stage 1 tags for `3P` and `2P`, see below |
| `3W`, `2W` | saline controls on the bare lineage (88.6 m loop), `priority = secondary`; not in the paper |

A saline control shares its parent's clay, porosity and water content bit for
bit and differs *only* in pore-water conductivity, so any difference between a
column and its control can be nothing but the water. A control names its parent
in `[data].parent` and the validator refuses one that does not: comparing a
control against the wrong parent has already produced one retracted finding in
this project.

The generator configs in `synthetics/config/` are named for the section, not
the tag: `paper_3P.toml` is test one (`3P`) and `confined_aquifer.toml` is test
two (`2P`, the README's worked example); those two give `fig04`, `fig05` and
`fig06` their columns. The `*_brackish*.toml` files generate the saline
controls, and the `*_v2.toml` pair are the revised sections behind the `2Pv2`
and `2Sv2` pages that `tools/make_paper_pages.sh` builds. `[smr] loop_side`
in a generator config must equal `[data.loop].side` in the site config that
reads its truth, and the generator's default when the key is absent is 88.6 m,
not the paper's 100 m — Stage 0 refuses the mismatch (`synthetics/config/template.toml`
says why).

Note that test one is the UNCONFINED column. Figures and notes written before
13 Oct 2026 say the opposite.

## Which script reads which column

Written down nowhere until a reviewer went looking, and then wrong for three of
its rows in its first version: `fig02` and `figS8` read four columns, not one or
two, and `fig06` reads two. Counts below are from the tags each script actually
references.

| script | columns | also needs |
|---|---|---|
| `fig02` | 3P, 3S, 2P, 2S | `data/truth_murray<tag>.jld2` |
| `fig03` | 3P, 2P (+ 2PJ if present) | `tools/extract_full_draws.jl`, `tools/aem_sensitivity.jl` outputs |
| `fig04`, `fig05` | 3P, 2P | truth files and Stage 3 outputs |
| `fig06` | 3P, 2P (+ 2PJ if present) | Stage 5 outputs |
| `figS8` | 3P, 3S, 2P, 2S | Stage 4 outputs |
| `fig07`, `export_numbers_v2` | 3P, 3S, 2P, 2S | Stage 4 post, and `singlepass_archive/` if present |
| `fig08` | 2P | `tools/section6_bore_value.jl` |

`singlepass_archive/` is read by `fig07` and **written by nothing**. It is an
archive of an earlier grid mode and its absence is handled.

## Building the 3P column, and the two things that used to stop you

Both were measured by a reviewer on a clean clone under the two-pass gate.
Neither applies to `main` as of 6 Dec 2026, and both are kept here because the
error messages are still quoted in older notes.

**1. "The fine grid cannot be bracketed."** Under the two-pass gate a 4-node
coarse pass landed at most one node in `3P`'s 0.57-dex reachable range and the
fine pass had nothing to span; the fix was `n_nodes_coarse = 8`. Since 4 Dec
2026 the gate is a single pass, bound to bound (`n_nodes = 16` in production,
`4` in `configs/smoke_2P.toml`), with no bracketing step, so the smoke config
runs on any column. The grid is no longer column-specific; the smoke config
keeps its `2P` name for history. See `docs/GATE.md`.

**2. Stage 5 on 3P needs `data/aem_draws_3M.jld2`.** `configs/synth_3P.toml`
points at the `3M` tag for the same reason `synth_2P.toml` points at `2M`: the
paper's Stage 1 for that column ran under the older tag, and σ_bulk is
identical. `run_stages.sh` has made the copy itself since 13 Nov 2026 and
prints `NOTE ... copying` when it does. The trap survives only if you drive
`run_site.jl` directly: it prints `STAGE 1 INPUT MISSING: data/aem_draws_3M.jld2`
early, non-fatally, and dies in Stage 5 an hour later. Then:

```bash
cp data/aem_draws_3P.jld2 data/aem_draws_3M.jld2
```

## Why the label check exists

All eight figures carrying column tags call `FigStyle.assert_column`. When that
was first claimed four were unwired, including `figS8`, which was one of three a
reviewer drew from fabricated columns with no message at all.

The check compares the tag against the `column` the Stage 0 artefact recorded,
and the artefact's `truth_file_sha` against the hash of
`data/truth_murray<tag>.jld2`. The second is needed because `column` is copied
from the config: a config declaring `column = "3P"` while pointing at another
column's truth is sealed cleanly by the real Stage 0, and a reviewer did exactly
that and drew two figures from it.
