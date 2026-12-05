# Can an AEM survey tell fresh groundwater from clay?

A seven-stage workflow that takes an airborne electromagnetic (AEM) sounding and a
surface nuclear magnetic resonance (SNMR) sounding and returns a **verdict** on a
pre-registered hypothesis about an aquifer: is there an interval of a stated
thickness, holding a stated amount of water, whose pore water is fresher than a
stated limit?

The answer is often "the data cannot tell", and the point of the workflow is to say
so defensibly rather than to produce a number. Two properties make that possible:

* **The conversion from conductance to salinity is clay-free**, so the salinity it
  reports is an *upper* bound. The data can therefore certify that water is fresh and
  can never certify that it is saline. A saline verdict comes only from declared
  ceilings on clay, porosity and the cementation exponent, and is labelled as such.
* **No stage after Stage 0 may read a truth value.** On the synthetic columns the
  firewall is a file boundary: Stage 0 seals a whitelisted artefact and every later
  stage reads only that. `test/test_stage0_roundtrip.jl` checks that the seal
  reproduces the forward operator exactly.

**Where things stand (5 December 2026).** The workflow runs end to end from a
bare clone and finishes with an HTML page. Stage 4, the gate, is a single pass
of 16 forced conductances under the `:uniform` constraint (window cells held,
not constrained), swept at two dampings for the band and at the ML-II damping
for the evidence, with both edges found by bisection; it can be run as
independent parallel parts with `run_gate_sp.sh`. The method, the admissibility
rule, every known defect and the measured bands are in **`docs/GATE.md`** — read
that before quoting any band. The project handover lives outside the repository
(it quotes field-derived numbers); `docs/HANDOVER.md` gives its path and
checksum. The one worked example is the 2P column; its 4 Dec result is a band
whose upper edge the solver could not resolve to a single number, reported as
such, and the verdict UNDETERMINED — the same verdict as every earlier run of
that column.

## Install

**Julia 1.12.x, not newer.** `[sources]`, which pins an unregistered dependency
below, needs 1.11 — but the pinned `Manifest.toml` resolves `PrecompileTools`
1.3.4, which needs `Base.ReinferUtils` or `Base.StaticData`, and neither exists
before 1.12. On 1.11 `install.jl` fails at step 2, and setup is reported to
fail on 1.13 as well, so the requirement is the 1.12 series rather than a
floor. Install from
<https://julialang.org/downloads/> or with `juliaup`; the `Manifest.toml` was
resolved on 1.12.6.

**If the machine has a system `python3` but not its development library**
(a bare Debian or Ubuntu, for instance), PyCall's build picks that python up,
cannot find `libpython`, and fails before HiQGA's build runs. Run
`PYTHON="" julia --project=. install.jl` so PyCall uses Conda's python — which
HiQGA uses anyway. Found on a bare container on 5 Dec 2026; CI never sees it
because its runners ship the development library. A failed first install is
not retried by `Pkg.instantiate()`: after one, run
`PYTHON="" julia --project=. -e 'using Pkg; Pkg.build("PyCall")'` and then
`install.jl` again.

**Budget about fifteen minutes and roughly an hour of CPU** for a first install on
a machine with no Julia depot. Most of it is Miniconda and matplotlib, pulled in by
`HiQGA`. Against a depot that already has them, a measured re-install took 37
seconds here and 46 seconds for the generator repository — under a minute, not
instant.

**The conda workaround is covered by CI through a long depot path.** The failure
needs a depot python path over 127 characters, so the CI job sets
`JULIA_DEPOT_PATH` to a deliberately long directory; a runner's default depot is
far too short to trigger it. Removing `python` from `PATH` — which an earlier
version of that job did — tests nothing, because a short path gets an absolute
shebang that never consults `PATH`.

**Do not run two installs at once on one machine.** `Conda.jl` downloads its
installer to a fixed `/tmp/installer.sh`, which is not per-depot, so concurrent
installs overwrite each other's file and one of them dies with "text file is
busy". A fresh `JULIA_DEPOT_PATH` does not isolate this.

```julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Three dependencies are geophysics packages rather than general ones:

| package | what it does | where it comes from |
|---|---|---|
| `HiQGA` | trans-dimensional MCMC, the SkyTEM forward, the joint operator | registered |
| `SNMRForward` | the SNMR kernel | registered |
| `SMRPInversion` | the SNMR inversion | **not registered, and not `main`** — pinned in `[sources]` to branch `add-occam-deterministic-inversion` |

`SMRPInversion`'s `main` branch does **not** carry the hierarchical heteroscedastic
noise model or the Occam bootstrap that every result here depends on. `Project.toml`
pins the branch and `Pkg.instantiate()` will fetch it.

### Install with `install.jl`, not with `Pkg.instantiate()`

```bash
julia --project=. install.jl
```

`Pkg.instantiate()` on its own **does not reliably work from a clean Julia depot**,
and the error it prints points at this repository rather than at the cause.
`install.jl` expects that first attempt to fail and recovers from it. Step 1
prints the reason it stopped, indented under a `|`, and step 4 is what tells you
whether the environment is good. An earlier version of this paragraph promised a
red `Error building HiQGA` scrolling past; a reviewer found that the exception
was swallowed by a bare `catch`, so the log contained no occurrence of "rror" at
all. It does now. `HiQGA` depends
on `PyCall`, `PyPlot` and `Conda`; its build runs `Conda.add("matplotlib")`
unconditionally and then overwrites `ENV["PYTHON"]`, so setting `PYTHON` yourself has
no effect. conda chooses its launcher's shebang by **path length**, not by operating
system: if `#!<absolute path to conda's own python>` would exceed conda's
127-character limit it writes `#!/usr/bin/env python` instead, and `env` then resolves
`python` through `PATH`. Measured on one machine, everything else held fixed: a depot
python path of **125 characters gets the absolute shebang and works with no `python`
on `PATH` at all; 126 and above gets `env python` and fails** with exit 127.

`~/.julia` is about 57 characters, so a default depot never hits this — which is why
GitHub's runners install cleanly and a deep project-local or scratch depot does not.

**There is a second wall further out, and the workaround does not help there.**
At a depot of about 291 characters (conda's `ROOTENV` past roughly 255) conda's
own python binary **segfaults**: `bin/python --version` returns 139, and so does
`conda --version` with that bin on `PATH`. A reviewer bisected it to between
`ROOTENV` 255 and 271 characters, which matches the 255-character prefix conda's
binaries are built with. So the usable range is a band, not a floor: short
enough for an absolute shebang, or long enough to need the `PATH` fix but under
about 255. Use a short depot path.
A **system `python` does not rescue it** either: with `env python` resolving to
`/usr/bin/python3`, conda fails differently with `ModuleNotFoundError: No module named
'conda'`. Only conda's own python can run conda, so what `install.jl` does is not
"supply a python" but "put conda's python where `env` will find it".

**Putting conda's bin on `PATH` is the fix**, which is what `install.jl` does. It also
creates the `python` alias if it is missing, as a fallback for older Miniconda; on
26.9.4 the installer already ships it and that step is a no-op. It was verified from an empty depot; if your machine
already has a working conda it is a no-op and takes seconds.

`Manifest.toml` is tracked, so the versions you get are the ones used here rather than
a fresh resolve.

## Quick start

```bash
julia --project=. run_site.jl configs/smoke_2P.toml --dry-run   # validate, run nothing
```

**That is the only command that works on a fresh clone.** `--from 3` needs
Stage 1 and 2 products, which are not published, so on a clean tree it stops and
names what produces them. The second line used to be `--from 3` with no warning,
and two reviewers in a row hit it and got a path with no remedy.

To actually compute something there are two scripts. Open the one you want,
edit the block at the top, run it:

```bash
./run_smoke.sh --dry-run        # print the chain it would run, run nothing
./run_smoke.sh                  # about 1 h. Proves the paths run.
./run_production.sh --dry-run
./run_production.sh             # about a day. Use tmux or nohup.
```

Two scripts rather than one with a mode switch, because a switch is a thing to
get wrong: it set the sample counts and left the label and the site config
behind, so five stages skipped in silence and a smoke answer came out under a
production label. Each script now carries a settings block that is internally
consistent, and the engine they share, `run_stages.sh`, refuses a production run
whose settings have been edited into a smoke one.

Both write one log per stage under `logs/`, print a timing for each, and exit
non-zero naming the stage if anything fails or produces no output. Everything
scientific stays in the configs; what the scripts set is only what used to be
argv.

**A stage is skipped only when a run recorded building that output with the
settings you are asking for now.** Three of the six outputs carry neither the
run kind nor the label in their filename, so a smoke file and a production file
share a path and existence alone cannot tell them apart. Anything unrecorded or
built with other settings is reported `STALE` and rebuilt; `--reuse-stale`
overrides and says the provenance is not this run's.

**Never quote a number from a smoke run.** At 2001 samples the hierarchical
noise scale runs far above its production value and the gate grid is reduced
from 16 nodes to 4, so it is a different answer rather than a smaller one.
For the cheapest honest check on a new column, `STAGES="truth quicklook"` runs
in about two minutes and reports only whether the inversions fit.

The stages it runs, if you would rather drive them yourself (the last one
builds the page from the gate's own artefact; it is a stage like the others and
is skipped when the artefact has not changed):

```bash
julia --project=. synthetics/scripts/build_truth.jl synthetics/config/confined_aquifer.toml
mkdir -p data
cp synthetics/output/confined_aquifer_truth.jld2 data/truth_murray2P.jld2
julia --project=. tools/aem_HYP.jl 2001 2P 2 _smoke
julia --project=. tools/aem_draws.jl 2P 50 _smoke
julia --project=. tools/smr_data.jl transd --tag 2P --label _smoke
julia --project=. stages/stage2_snmr.jl --tier typical --conds C2 \
      --tag 2PT --label _smoke --nsamples 2001
julia --project=. run_site.jl configs/smoke_2P.toml
julia --project=. tools/make_report.jl --col 2P --stage4 outputs/smoke_2P/stage4_smoke_2P.jld2 \
      --aemdraws data/aem_draws_2P.jld2 --snmr data/cond_C2_typical2PT.jld2 \
      --truth data/truth_murray2P.jld2 --config configs/smoke_2P.toml \
      --smrdata data/smr_data_murray2PT.jld2 --out figures/report_2P.html
```

`tools/check_page.sh`, which the production chain uses to confirm the page
renders, drives headless Google Chrome and needs it installed; the page itself
is a standalone HTML file and needs nothing. On a machine without Chrome the
check says so and the page is still there.

`run_site.jl` runs the gate **serially**. To run it as parallel parts instead —
the ML-II ladder and the band sweeps together, the evidence sweeps when the
ladder is done, the two edges when the sweeps are done, then assemble —
use the driver, then continue from Stage 4b by hand:

```bash
./run_gate_sp.sh configs/synth_2P.toml outputs/synth_2P/runs/stage4_synth_2P_<stamp>_sp
for s in stage4_post stage5_quality stage6_verdict; do
    julia --project=. stages/$s.jl --config configs/synth_2P.toml; done
```

Each part is an ordinary single-process invocation of `stages/stage4_gate_v2.jl`
with `--mode` and a shared `--rundir`; a part that dies is rerun alone. On 2P,
4 Dec 2026, the six 16-node sweeps took 104 minutes wall; the upper edge took
hours, for reasons `docs/GATE.md` sets out. Wiring the driver into
`run_stages.sh` as the `site` stage's gate is the next step; it is not done.

The first four commands take positional arguments, not flags. Stage 2 runs four chains
and four ensembles whatever you ask for: `stage2_snmr.jl` holds both as
constants and reads no flag for either, so a `--nchains 2` on that line is
accepted and ignored. This README and `run_site.jl` both printed one until
12 Nov 2026.

That reaches a verdict table. It is **not a result** — 2001 samples and 50 draws
moved the Stage 5 TDS median by 50% between two machines — but every stage runs
and every file path is exercised. Reckon on an hour or two for the five upstream stages
plus the sweeps; **the edge bisection can then run for hours even on the
4-node smoke grid**, because every probe near the edge is a capped solve and
the finder cannot converge on a capped bracket (see `docs/GATE.md`, "the
solver's caps"). On a bare container on 5 Dec 2026 the smoke's site stage took
twelve hours, almost all of it the edges. Until that is fixed, a smoke proves
the paths run; it does not prove them quick.

### Running Stages 1 and 2 yourself

Neither stage has a `run_site.jl` entry point, and until a review pointed it out
nothing here named the scripts. The chain, for a tag `<T>` and an optional run
label `<L>`:

Stage 1 reads `data/truth_murray<T>.jld2`, and nothing automates getting a
generator-built column there under that name — a reviewer had to work that out
twice. Do it explicitly:

`<name>` is the scenario config's `name` and `<T>` is the column tag, so for
the worked example they are `confined_aquifer` and `2P`. Pasted with the angle
brackets left in, this fails with `bash: name: No such file or directory`.

```bash
mkdir -p data
cp synthetics/output/confined_aquifer_truth.jld2 data/truth_murray2P.jld2
```

Then:

```bash
julia --project=. tools/aem_HYP.jl 200001 <T> 4 <L>   # Stage 1, trans-D AEM
julia --project=. tools/aem_draws.jl <T> 600 <L>      # posterior draws
julia --project=. tools/smr_data.jl transd --tag <T> --label <L>
julia --project=. stages/stage2_snmr.jl --tier typical --conds C2 --tag <T>T
```

The `T` on the last line is not a typo: `smr_data.jl`'s trans-D branch writes a
`T` suffix so the Occam and trans-D kernels cannot collide. Stage 1 at 200,001
samples takes hours; 2001 samples on 2 chains finishes in a few minutes and exercises
every path.

**Run Stage 0 first, once.** A bare `run_site.jl` starts there; it re-seals the
inputs and takes seconds. Only then does `--from 3` work, because Stage 4 reads
Stage 0's sealed artefact — on a clean tree `--from 3` used to fail inside Stage
4 with a path and no explanation, and `run_site.jl` now refuses with the fix
instead. After that, `--from 3` is the entry point for every re-run: it skips
straight to the part worth repeating.

**Stages 1 and 2 take hours** — each is a trans-dimensional MCMC of
100,000–200,000 samples over four chains — so they run from `tools/` rather than
from the driver, and `run_site.jl` prints the command instead of starting a job
that will outlive your terminal.

**Stage 4 is not an MCMC, and `--nsamples` does nothing to it.** Its cost is an
Occam solve per conductance node, a λ² sweep at each node, and a bisection for
each band edge. The grid is a single pass, bound to bound. Measured:

| `[gate] n_nodes` | run | wall time |
|---|---|---|
| 16 (production) | 2P, 4 Dec 2026, parts in parallel via `run_gate_sp.sh` | ~9 h |
| 16 (production) | 3P, 5–6 Dec 2026, serial inside `run_site.jl` | 19 h of a 22 h 41 m clone-to-page run |
| 4 (smoke) | 4P, 5 Dec 2026, bare container | 12 h, almost all of it the edges |

So cutting the grid **does not give Stage 4 a minutes-long mode**: the edge
bisection costs the same however many nodes there are, and near an edge every
probe is a capped solve the finder cannot converge on (`docs/GATE.md`, "the
solver's caps"). Reduce the grid only to shorten the sweeps:

```toml
[gate]
n_nodes = 4             # production: 16; configs/smoke_2P.toml already says 4
```

Stages 0 and 3 take seconds to minutes, and Stages 5 and 6 are quick once Stage
4 has run.

### Where the synthetic columns come from

Generation lives in **`synthetics/`**, which was the separate repository
`snmr-aem-synthetics` until the two were consolidated. There is no second
environment: one `install.jl`, one `Manifest.toml`, one `test/runtests.jl`.

```bash
julia --project=. synthetics/scripts/build_truth.jl synthetics/config/confined_aquifer.toml
julia --project=. synthetics/scripts/plot_truth.jl  synthetics/output/confined_aquifer_truth.jld2
julia --project=. synthetics/scripts/forward.jl     synthetics/output/confined_aquifer_truth.jld2
```

To build a scenario by eye instead of by hand:

```bash
julia --project=. tools/builder.jl
```

That opens `tools/section_builder.html` in your browser. Drag the contacts, set
porosity, saturation, clay fraction and pore-water conductivity per unit, watch
the AEM and surface NMR forward curves update, then save the scenario TOML and
pass it to `build_truth.jl`. It needs no server and no network. The curves are
piecewise constant with sharp contacts, so judge contrast with it, not detail.

To check a column without the day-long chain:

```bash
julia --project=. tools/quicklook.jl <TAG>
```

Deterministic Occam on both halves, about two minutes. It reports whether each
inversion converged and fit, and how close the recovered profiles sit to the
truth. It reports nothing else: no posterior, no water-content integral, no
detection and no verdict, because a deterministic solve has no prior width and
the screen selection pins to the base of the grid without one.

To turn a GA ASEG-GDF AEM delivery into GeoParquet:

```bash
python3 utils/field_prep/aseg_to_geoparquet.py <stem> -o out.parquet   # needs pyarrow
python3 utils/field_prep/aseg_to_geoparquet.py <stem> --schema         # layout only
python3 utils/field_prep/aseg_to_geoparquet.py --selftest              # no files needed
python3 utils/field_prep/aseg_gdf.py --selftest                        # the shared reader
```

It reads the `.dfn` layout, streams the fixed-width `.dat`, and writes one
GeoParquet with a WKB point geometry column, about three minutes for a 4.9 GB
delivery. It refuses rather than guesses in two places: if the record width in
the `.dfn` does not match the `.dat`, and if the `.dfn` names no `EPSGCODE` on
the coordinate fields. Checked against two real deliveries, one with a leading
record-type marker and one without.

**A site config must describe the instrument that made its data.** Its
`[data.loop].side` must equal the truth config's `loop_side` (and `area_check`
its square); Stage 0 refuses otherwise, naming both values. `template.toml`
now carries `loop_side` for that reason — a column built from the template
without it took the generator's default of 88.6 m while a site config copied
from `synth_2P.toml` said 100 m, and the refusal arrived after seven minutes
of successful stages (5 Dec 2026).

`synthetics/README.md` documents the config schema. The two were merged because
`src/aem_setup.jl` existed in both and diverged: the noise-seed fix landed in
one copy and not the other, so every published AEM number came from the wrong
realisation for weeks. There is now one copy, guarded by
`test/test_noise_seed.jl`, which builds the operator and compares the data rather
than matching the source text — three textual versions of that guard were each
defeated by a reviewer, sixteen times in total.

## The stages

| stage | what it does | cost |
|---|---|---|
| 0 | read the truth or the field data; seal a whitelisted artefact | seconds |
| 1 | trans-dimensional AEM conductivity posterior | ~3.5 h |
| 2 | SNMR water-content posterior on the Stage 1 median kernel | hours |
| 3 | the pre-registered interval and the water criterion | minutes |
| 4 | the admissible conductance band (16 nodes, `:uniform`, edges by bisection), the clay-free bound, the floor | ~2 h sweeps + edges; parallel via `run_gate_sp.sh` |
| 5 | pore-water salinity under the Stage 0 priors | minutes |
| 6 | the verdict table | seconds |
| report | the HTML page from the Stage 4 artefact; fingerprinted on it | a minute |

## The examples

`configs/synth_2P.toml` is a confined aquifer pair, and the one worked example
these instructions follow. Every synthetic column also ships a saline control
that shares its parent's clay, porosity and water content bit for bit and
differs *only* in pore-water conductivity, so any difference between a column
and its control can be nothing but the water. A control names its parent in
`[data].parent` and the validator refuses one that does not: comparing a control
against the wrong parent has already produced one retracted finding here.

The other columns, and which figure reads which, are in `docs/columns.md`.

Release of the field data is Geoscience Australia's decision, not this
repository's.

## Configuration

Everything that is a choice lives in `config.toml`, which is commented at length and
is where to read why each prior is what it is. A per-site config inherits from it with
`extends` and restates only what differs, so the whole difference between two sites
fits on one screen. The sections are `[data]`, `[priors]`, `[hypothesis]`, `[gate]`,
`[inversion]`, `[ceilings]` and `[output]`.

`docs/choosing_priors.md` has the reasoning behind the lithology-keyed cementation
exponent, the porosity ranges, the clay prior and the ceilings.

## Tests

```bash
julia --project=. test/runtests.jl
```

Reproduction across machines must be compared on **values, not file hashes**. A
truth `.jld2` embeds the Julia version string and a serialised `Dict`, so its
SHA-256 differs between machines and between Julia patch versions while every
number is identical — measured on three machines and two patch versions.

The config and noise-seed tests run anywhere. The integration tests need stage
outputs and skip, loudly, without them -- eleven files carry a skip of that kind
as of 6 Dec 2026, so a count here would go stale; the suite's own summary names
each one it skipped.

## Figures

`figures/` holds the nine scripts that draw the paper's figures and write the
number CSVs the text quotes. None of them runs from the Quick start: they need
columns the smoke chain does not produce.

```bash
julia --project=. figures/fig05_interval.jl
```

Which script reads which column, how to build the paper's test-one column, and
the two traps that each cost a reviewer an hour are in `docs/columns.md`.

**Every per-column figure verifies its own label.** `FigStyle.assert_column`
compares the tag against the `column` the Stage 0 artefact recorded, and the
artefact's `truth_file_sha` against the hash of the truth file. The second check
is the one that matters: `column` is copied from the config, so a config naming
one column while pointing at another's truth seals cleanly without it.

**With no Stage 0 artefact it is an error, not a warning.** Set
`FIGS_ALLOW_UNVERIFIED=1` to override, and do not use the result in the paper.

A figure built from a smoke run is not marked as such on the image.
`FigStyle.provenance` prints each panel's column and config to the build log, so
treat any figure whose log names `smoke_2P.toml` as a shape check, not a result.

`fig07` smooths with scipy when it is available and falls back to a linear
interpolation when it is not. The conda environment `install.jl` builds carries
matplotlib and numpy but **not scipy**, so the fallback is the normal path here.

## The field workflow

A field workflow runs this method on real Upper Darling Floodplain soundings. It
was retired to the tag `fieldrun-archive-20261112` on 12 Nov 2026 and **restored
to the tree on 1 Dec 2026** for the uniform-window field gate and the
multi-system merge, so `fieldrun/` is live code, not an archive: six stages, the
control-file loader, the reference check, and `fieldrun/README.md` as its guide.
The tag remains the 12 Nov snapshot.

**The example's field data is not in this repository.** `fieldrun/example/`
holds a README and the checksums only; the two-site extract itself — SNMR `.mat`
files, AEM soundings, nav — lives in the field archive outside the tree
(`field_archive/udf_example/`, with its `PROVENANCE.md`), by the standing rule
that no field data and nothing derived from it is committed. `docs/field_run.md`
is the instructions for running the example from that archive: what the stages
cost, the five traps, and what the workflow never established.

A Gadi task farm for the field runs (`fieldrun/hpc/`: `submit.sh`, `farm.pbs`,
`run_task.sh`) is on the branch `origin/carl/gadi-batch`, not on `main`.

## Citing and licence

See `CITATION.cff`. MIT; see `LICENSE`.
