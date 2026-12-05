# Integrating the synthetic and field code paths

Written 30 Nov 2026. Stages 1 and 2 of the order of work were done on 1 Dec
2026 (and half of stage 2 withdrawn, see below); stages 3–6 had not been
started as of 6 Dec 2026. The line counts and file names below are as measured
on 30 Nov; since then the synthetic gate has moved to `stages/stage4_gate_v2.jl`
with `gate_check/edgefinder.jl` (single pass, `:uniform`, 4 Dec 2026), so the
"gate / profile" row's synthetic side now reads those two files rather than
`uniform_gate.jl` + `uniform_bisect.jl`, which remain as the pre-workflow tools.

## The problem, measured

Two parallel implementations of one method, ~10,800 lines:

| | synthetic | field |
|---|---|---|
| Occam solver | `src/occam_core.jl` (469) | `fieldrun/common/occam_udf.jl` (140) |
| gate / profile | `gate_check/uniform_gate.jl` + `uniform_bisect.jl` (486) | `fieldrun/stages/run_aem_profile.jl` (388) |
| salinity ceiling | `stages/stage5_quality.jl` (255) | `fieldrun/stages/gate_water_quality.jl` (291) + `common/rockphys.jl` (198) |
| detection / interval | `stages/stage3_hypothesis.jl` (427) | `fieldrun/stages/detect_aquifer.jl` (676) |
| SMR trans-D | `stages/stage2_snmr.jl` (546) | `fieldrun/stages/run_smr_transd.jl` (572) |
| config | `src/config.jl` + `src/prerun_config.jl` (418) | `fieldrun/common/fieldconfig.jl` (541) |
| transform | `src/transform.jl` (191) | `fieldrun/common/transform.jl` (191) — BYTE IDENTICAL |
| report page | `tools/make_report.jl` | the same file, since 30 Nov |

### What the split has already cost

* The field gate was still using `ctype = :mean` a week after the synthetics
  moved to `:uniform`, and produced a UD42 ceiling on the superseded
  formulation.
* The field gate had ONE admission rule while the synthetics had two; the
  relative rule had to be ported by hand on 30 Nov.
* `[detect] theta` was declared in the control file and ignored, while the
  stage used a constant inherited from `stage1_target.jl`. The same class of
  bug the control file exists to prevent.
* Three days of this project were spent porting changes sideways.

### Why the fork was made, and why that reason is fixable

`occam_udf.jl`'s header is explicit: `occam_core.jl` hard-codes
`LO, HI = -3.0, 1.0` in log10 conductivity, which clips East Kimberley
profiles reaching ~2700 ohm.m. The fix taken was to copy the file with the
bounds as arguments. Making them arguments in the original removes the reason
for the fork entirely.

## What should NOT be merged

Separating these keeps the merge honest rather than forcing a false symmetry:

* **Truth.** The synthetic path has a known answer and draws it; the field path
  must not pretend to. `--notruth` in `make_report.jl` is the pattern.
* **Data readers.** `.des` parsing, `.mat` QC, sounding manifests, projection
  handling belong to the field; Stage 0 generation belongs to the synthetics.
* **Provenance.** Field runs carry survey, line, fiducial, bore separation; the
  synthetics carry seeds and truth hashes.

## Proposed structure

    core/        physics and rules, knowing nothing of synthetic vs field
      occam.jl         the one solver, bounds as arguments
      gate.jl          admission levels, edge finding, bisection
      interval.jl      consensus | best-screen | best-mean-theta, with pinning
      rockphys.jl      Archie, clay term, salinity ceiling
      diagnostics.jl   rhat, ess, DOI, detectability, pinning
      window.jl        window arithmetic (already shared)
      transform.jl     (one copy)
    systems/     AEM forward operators, one per instrument
      skytem.jl        synthetics and UDF
      xcite.jl         Birrindudu
    io/
      synthetic.jl     truth, Stage 0, Stage 1/2 artefacts
      field.jl         soundings, .mat, manifests, projections

## Order of work

Each stage is independently verifiable and leaves the tree working. The test
is always the same: an existing result must reproduce bit-identically. That is
the regression Carl used for the `window = "mean"` port, and it is the only
thing that makes a refactor of a live codebase safe.

| # | change | effort | risk | regression test |
|---|---|---|---|---|
| 1 | ~~delete the duplicate `transform.jl`~~ **DONE 1 Dec 2026** | 1 h | none | suite passes; pages rebuild identically |
| 2 | bounds as arguments in `occam_core.jl` **DONE**; ~~delete `occam_udf.jl`~~ **WITHDRAWN 1 Dec 2026, see below** | 0.5 d | low | UD42 profile AND 3P gate both bit-identical |
| 3 | extract `core/gate.jl` from `uniform_bisect.jl` + `run_aem_profile.jl` | 1 d | medium | 3P nine-seed edges and UD42 edges reproduce |
| 4 | extract `core/interval.jl`; give every rule the pinning defences | 1 d | medium | UD42 reproduces 39.5-50.5 m; Mulan32 reproduces 8.03-35.55 m |
| 5 | extract `core/rockphys.jl`; one ceiling implementation | 1 d | medium | the four clay treatments reproduce at UD42 and on 3P |
| 6 | one config schema, and every hidden constant declared in it | 1 d | low | all configs load; `theta=0.20` still changes the printed rule |

Total about a week. Stages 1 and 2 are worth doing whatever is decided about
the rest: they remove a byte-identical duplicate and a fork whose stated
reason is a hardcoded constant.

## Stage 2, part two, is withdrawn — ruled 1 Dec 2026

`bounds as arguments` is done: `OccamCore.with_bounds(f, lo, hi)` sets the Refs
for the duration of a call and restores them in a `finally`, so a caller that
must not disturb global state can now use that solver. That was the stated
reason for the fork, and it is no longer a difference.

**`delete occam_udf.jl` is withdrawn.** λ² is the real difference, and it is
load-bearing:

* `occam_core.jl` is the TESTING solver — λ² is SUPPLIED. The gate walks a
  fixed ladder (10, 1, 0.1, 0.01) warm-started, because the question is "does
  SOME model at this forced conductance fit", so the smoothing level is part of
  the question rather than an outcome.
* `occam_udf.jl` is the ESTIMATION solver — λ² is DISCOVERED by sweeping at
  every step, and `trace[:l2]` reports the winner.

p_eff depends on λ² explicitly, and `aem_lib.jl`'s `calibrate_noise_twoterm`
tunes the noise convention factor until `chi2/(ndata - p_eff)` is 1 — so p_eff
is the **denominator of a calibration target**, not a diagnostic. With λ²
supplied, the delivered AEM noise level would follow the caller's choice of
rung; and the gate's last rung is 0.01, which that function's own docstring
identifies as the overfit end ("the synthetics' 0.01 models pin 3-28 of 65
cells on the bounds where the smoothest fitting models pin none").

What justifies keeping both is `test/test_two_solvers.jl`, the agreement test at
FIXED λ². Measured, `mode = :map`, 12/12:

| C (S) | λ² | core χ² | udf χ² | rel diff |
|---|---|---|---|---|
| 0.21 | 10 | 30.77448 | 30.00305 | 2.5e-02 |
| 0.21 | 1 | 26.60000 | 26.47831 | 4.6e-03 |
| 0.30 | 10 | 36.10331 | 34.91344 | 3.3e-02 |
| 0.30 | 1 | 30.08453 | 30.07738 | 2.4e-04 |

Misfit agrees to 0.02–3.3%. Model equality is deliberately NOT asserted: the
models differ by up to 0.40 in log10 σ at equal misfit, which is this study's
own premise — AEM pins a package's conductance and leaves its distribution
open, so the difference lives in the null space.

**A trap for whoever revisits this.** `occam_core` reads `lambda2` only in
`mode = :map`; in `:minimise` it is ignored and the ladder sweeps the prior
weight. Three comparisons written without accounting for that each produced a
confident wrong answer, including an apparent verdict flip at the paper's
0.30 S edge. Print λ² from inside both solvers before believing any number.

**One thing genuinely open.** `occam_udf`'s `:minimise` stops after 6–11 steps
of an allowed 400 (`!improved && break`, with `ALPHAS = (1.0, 0.4)` so an
overshoot has nowhere smaller to go; `nsteps = 400` changes nothing). For
estimation that is correct Occam behaviour. But `run_aem_profile.jl` asks for
`:minimise`, which is a TESTING job, and by the gate's logic a rejection is
only as good as the search — so field bands may be NARROWER than the data
warrant. Measuring it needs a UD42 profile re-run. `ALPHAS` is untouched
because deepening it moves published field numbers.

## Constants that must move into the control file (stage 6)

Each of these currently decides a published number and is invisible:

    detect_aquifer.jl   THETA_DETECT  = 0.05    detectability floor
                        RESPOND_FRAC  = 0.50    sets UD42's base at 44.8 m
                        PIN_FRAC      = 0.90    pinned/unpinned split
                        SCREEN_MAIN   = 10.0    the screen length reported
    occam_core.jl       LO, HI        = -3, 1   the reason for the fork

## Test coverage, as it stands

1,396 lines over 16 files on the synthetic side; two files on the field side
(`test_fieldconfig.jl`, `test_udf_system.jl`). The field path has almost no
unit coverage, so stages 2-5 should add a regression test per extracted module
rather than rely on end-to-end reproduction alone.
