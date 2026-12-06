# The gate: what it computes, and how

Written 4 December 2026 as the reference for writing up the gate. Every number
and file reference here was read out of the code or an artefact on that date,
not recalled. Where something is unsettled it says so.

## What the gate is for

The trans-dimensional AEM posterior answers "what conductivity does the data
*prefer* here?". The gate answers a different and harder question:

> **Which total conductances over the target interval can the AEM data not
> rule out?**

It is a profile likelihood, computed without a prior and without a sampler.
For a grid of forced conductances `C`, the window is held at `C`, every cell
outside it is re-fitted, and the lowest achievable misfit is recorded. Where
that misfit is small enough, the data cannot reject `C`.

**Notation, because two symbols collide.** `C` is a window **conductance**, in
siemens, and its unit is written `S`. `S` is therefore the unit, never the
quantity. Conductivity is `sigma`, in `S/m`, and `sigma_eff = C / thick` is the
uniform conductivity that a window of thickness `thick` must take to hold
conductance `C`. Where the code writes `Cg` it means the grid of `C` values,
and `lt` holds `log10(sigma)`, not `C`. Bands are quoted in `S` and widths in
dex, never in decades or in resistivity.

The point of doing it this way is worth keeping in the write-up, but **not in
the words the code uses.** `fieldrun/stages/run_aem_profile.jl:29` says
"NOTHING HERE USES A POSTERIOR OR A PRIOR", and that is overstated — the forced
problem minimises a MAP objective with a roughness prior `lambda2 ||R m||^2`
and a reference prior `beta2 ||m - m0||^2`, and `lambda_hat` is chosen by
Laplace evidence (`laplace = phi_with_prior_det`). Corrected after review,
4 Dec 2026; an earlier version of this document repeated the claim and
attributed it to `stages/stage4_gate_v2.jl`, which does not contain it.

The defensible statement: **nothing here draws a sampling ensemble or assigns
a probability to a model.** Regularisation enters only as a deterministic
smoothness penalty. So every objection that can be raised about the *sampler*
lands somewhere else — which is the claim worth making.

## Where it sits in the workflow

`run_production.sh` / `run_smoke.sh` set the parameters; `run_stages.sh` is the
engine; `run_site.jl` runs the per-site stages. Measured timings are from a
production run of column `2P` on 2 December 2026, from a bare clone.

| stage | script | what it makes | measured |
|---|---|---|---|
| truth | `synthetics/scripts/build_truth.jl` | the synthetic column | 18 s |
| stage 1 | `tools/aem_HYP.jl` | AEM trans-D posterior, 200,001 × 4 chains | 157 min |
| draws | `tools/aem_draws.jl` | 600 of 2002 post-burn-in σ(z) draws | 37 s |
| smrdata | `tools/smr_data.jl` | SNMR data through the kernel | 38 s |
| stage 2 | `stages/stage2_snmr.jl` | SNMR trans-D, 8 ensembles × 10,002 | 41 min |
| **site** | `run_site.jl` → stages 0, 3, **4**, 4post, 5, 6 | the gate and the verdict | 103 min |
| report | `tools/make_report.jl` | the HTML page | ~1 min |

`site` is where the gate lives, and it is almost all of that 103 minutes.
A full production run is **~4 h 50 m**, not the "about a day" the header claims.

## The forced problem

The window is the Stage 3 interval (`18.25–34.25 m` on 2P, 8 cells,
`thick = 16.000 m`). For a forced conductance `C`:

    minimise  Phi(m) = chi2(m) + lambda2 * ||R m||^2 + beta2 * ||m - m0||^2
    subject to  every cell in the window held at log10(C / thick)

`R` is the first-difference roughness operator (`makeR1`), `m` is log10
conductivity per cell, `m0` the reference model, `beta2 = 0.1`.

### The constraint: `:uniform`, not `:cond`

**Ruled 4 December 2026.** Two formulations exist in `src/occam_core.jl`:

- **`:cond`** holds the window's *total* conductance and lets the cells inside
  arrange themselves freely. A window can therefore pass on a thin conductive
  sliver with dry ground around it — not the claim an aquifer verdict is
  making. It also requires a constraint row, its linearisation, and a
  projection, so the stage had to check `conres < 1e-8` afterwards to find out
  whether the conductance it claims to have held was held.
- **`:uniform`** holds *every* cell in the window at the same value and
  **removes them from the unknowns**. The achieved conductance is exactly `C`
  by construction, there is no constraint and nothing to verify, and the
  problem is 57 free parameters instead of 65.

Verified on one node, 4 Dec 2026: requested `C = 0.636971 S`, achieved
`0.636971 S`, **relative error 0.00e+00**, all eight window cells equal to
0.00e+00 dex.

`fixval` changes meaning with `ctype` and this is the trap: `:cond` takes a
conductance in S, `:uniform` takes the log10 conductivity. Stage 4 already
carries that as `lt` (`Cg = (10 .^ lt) .* thick`). Passing a conductance to
`:uniform` would hold the window at `10^C S/m` and produce nonsense that still
looked like a band.

### The smoothness, lambda2

Chosen by **ML-II** over `lambda2_ladder = [1, 10, 100, 1e3, 1e4, 1e5, 1e6]`
with `lambda2_select = ml2` and the Laplace evidence
`phi_with_prior_det`; `unimodal` records whether the log evidence was
single-peaked. On 2P, `lambda_hat = 100`.

The band is then swept at **`lambda_hat/10, lambda_hat, lambda_hat*10`** —
anchored to the optimum, a decade either side. One model per node per
lambda2 is kept, so the page can show both the **lowest-misfit** model and the
**smoothest that still fits**.

### The grid

`grid_mode = two_pass`: a coarse pass of `n_nodes_coarse = 16` bound to bound
(`sigma_bounds = [0.001, 10.0] S/m`, 0.267 dex apart) locates the reachable
range from bound occupancy, then `n_nodes_fine = 15` nodes span it.

## The grid, as run from 4 Dec 2026: one pass, in parallel

The two-pass grid above is what produced every band before 4 Dec 2026 and is
still selectable (`grid_mode = "two_pass"`). From 4 Dec the production setting
is `grid_mode = "single_pass"`, `n_nodes = 16`, for two reasons measured on
that day:

1. **Pass 2 bought no resolution.** The edges come from bisection between
   nodes, so interior density does not move them. On the 4 Dec `:uniform` run
   pass 2's spacing came out at 0.2857 dex, *coarser* than pass 1's 0.267,
   because under `:uniform` the window cells cannot sit on a bound and pass 1's
   reachable-range rule saw nothing to exclude. 90 of ~240 solves re-swept the
   same range.
2. **The verification failure was structural to having two passes.** Pass 1
   bracketed at `lambda_hat`, pass 2 priced at `LAM_SET`, and a node admissible
   under one was not under the other. With one grid there is no second opinion
   to disagree with.

**The single pass:** 16 nodes evenly spaced in log sigma from the model bounds
(0.001 to 10 S/m, 0.267 dex apart). Each node is solved at every `LAM_SET`
rung forward and backward (`best_of` per node), plus forward and backward at
`lambda_hat` for `stage4_post`'s evidence calculation, which is kept out of the
band. Both edges are then bisected from the grid's bracket as before.

**Run as independent parts** (`run_gate_sp.sh`): the parts are ordinary
single-process invocations of the same script, `--mode ladder | sweep | edges
| assemble`, writing to one shared run folder (`parts/`). The ladder and the
four `LAM_SET` sweeps start together; the two `lambda_hat` sweeps when the
ladder is done; the two edges when the `LAM_SET` sweeps are done; `assemble`
reads everything, writes the artefact in the same schema and publishes it. No
`Distributed`, nothing serialised to workers: a part that dies is rerun alone.
`OPENBLAS_NUM_THREADS=1`, because the 6 BLAS threads a process otherwise takes
buy nothing on 65x65 systems and two processes already saturated 12 cores.

**Verification, single pass:** the upper edge was set by the data, by a
converged bisection, inside the model bounds (`edge_hi_kind == "data"`). The
lower edge is reported, not required; its search is budget-capped because it
is not an acceptance criterion.

**An edge that cannot be bracketed because the grid's end node fits is the
model bound, not "none".** On 2P under `:uniform` the lowest node, sigma_eff =
0.001 S/m, fits at chi2 = 25.4: the data cannot exclude a resistive window at
all, so there is no crossing below it and EdgeFinder returns NaN. That edge is
reported at the bound with `edge_lo_kind = "limit"` and `edge_lo_open = true`
-- which is what `edgestate()` has always meant by `limit`, "the limit is what
stopped it and not the misfit". Found 4 Dec 2026 when the first single-pass
run came back with a verified upper edge and a NaN lower one; the rule as first
written would have marked that NOT VERIFIED and put NaN on the page.

**`--rungs 1,10`** adds λ² values that are swept and saved for the page's
smoothest-that-fits toggle but kept out of `LAM_SET`, so the band is unchanged.
With only {0.01, 0.1, 100} the toggle fell back to 0.1 at every node where 100
did not fit; with five rungs it chooses 10 there. Measured on 2P, 4 Dec: four
extra sweeps, 65 min wall, band and verdict byte-identical.

**New in the artefact:** `node_capped` and `node_settled`, so a node excluded
because its solve hit `NSTEPS_MAP` can be told from one the data reject. See
the caps section below.

**Cost:** the longest sweep plus the upper edge. Measured 4 Dec on 2P
production, 16 nodes: ML-II ladder 10 min; all six sweeps done at 104 min wall
(the lambda2 = 0.01 backward sweep is the straggler every time — it starts at
the 160 S end and pays a capped solve plus cold retry, ~12 min, on each of the
five absurd top nodes before reaching anything fittable); the upper edge more
than an hour after that, because it runs two bisections (absolute and relative
rule) of ~6 refinements at two rungs each. Levers, in order: do not cold-retry
a node whose capped chi2 is already far above the threshold; drop the
relative-rule bisection from the parallel path (it is recorded for comparison
only); loosen `edge_tol` from 0.005 toward EdgeFinder's own 0.02 default;
and stop EdgeFinder re-solving the two bracket nodes before it bisects. With
per-probe logging (4 Dec) the first three probes of 2P's upper edge were the
midpoint (5.46 S, chi2 35.5, 7 min), then the two bracket nodes the sweeps
had already solved: 4.02 S again (4 min) and 7.43 S again (10 min, both rungs
capped). Fourteen minutes per bisection re-deriving what was in hand -- and at
7.43 S the finder recorded "capped" where the sweep had a settled chi2 >= 300,
because `chi2_at` re-solves and cannot see the sweep's result. And it does
this on EVERY refinement, not once: three probes per refinement, one of them
always the ~10 min capped solve at the inadmissible bracket node.

**An edge found this way can be a convergence boundary rather than a misfit
crossing.** On 2P's `:uniform` upper edge the settled probes read chi2 35.5
(5.46 S) and 35.8 (5.90 S); every probe at or above 6.37 S hit the step cap and
returned Inf. Nothing between 35.8 and the 45.84 threshold was ever observed.
The bisection converges, so the edge is labelled `data`, but strictly it is
"settled below, capped above", and the 45.84 crossing is inferred, not seen.
The sweep's settled chi2 >= 300 at 7.43 S says the rise is steep, so the two
are probably close -- but the three-state rule belongs here too: a probe that
caps should be INDETERMINATE, and an edge bracketed by an INDETERMINATE probe
should say so.

**And capping is warm-start dependent, so it is not a property of C at all.**
Later in the same bisection the finder re-solved 5.4633 S a third time, from a
different start, and it CAPPED -- after settling at chi2 35.5 and 35.1 on the
first two. The same conductance is "admissible" or "excluded" depending on
where the solver started. EdgeFinder keeps the best chi2 per abscissa so the
bracket survived, but the edge it converges to is where the solver gets
unreliable, not where the misfit crosses the threshold. **Quote this run's
upper edge as an interval**: admissible at >= 5.90 S (settled, 35.8), rejected
at <= 7.43 S (settled on the sweep, >= 300). A capped probe should be retried
from another start before it is allowed to move an edge.

Later probes in the same run made the point unanswerable: 6.1299 S capped on
two probes and then settled at chi2 38.9 on a third, and the bracket moved UP
as caps resolved into fits. Every conductance the solver converged at was
admissible (chi2 35-39) and every upper bracket was a cap, never a rejection;
the 45.84 crossing was not observed at any probe. The single number such a
bisection returns is where the solver happened to stop converging on that
day's warm starts. Even a SETTLED misfit at a fixed conductance moves with the
start: 6.1299 S settled at chi2 38.88 on one probe and 41.92 on two others --
three chi2 units, on a rule whose margin is 3.84.

**On 3P the same conductance settled at chi2 12,391 three times and then at
32.** The 3P production run's upper-edge bisection (5 Dec 2026, 16-node grid,
`:uniform`) probed C = 0.3447 S on its 2nd, 5th and 8th probes and each time
the solver *settled* -- converged, by its own test -- at chi2 = 12,390.85, 270
times the threshold; on the 11th probe, from a different warm start, the same
conductance settled at chi2 = 32.23 and was admissible. "Settled" is a local
minimum, and here the local minimum was a different universe from the global
one. A single settled chi2 is not evidence of rejection; only a settled chi2
that is also the lowest reached from several starts is.

**A finite edge outside the model bounds is a reporting defect.** 3P's lower
edge came back `search [bracket lost, extended]` at sigma_eff 0.00079 S/m —
below `sigma_bounds[1]` = 0.001. EdgeFinder's outward extension stepped past the
bound, and the floor-edge rule (above) catches only a NaN edge, not a finite one
beyond the bounds. The edge is the floor and should be clamped to it and
labelled `limit`.

**And on a coarse grid the search edge can land below the truth.** The 4P
bare-machine smoke (5 Dec 2026, 4 nodes, not quotable) chose the window
4.25–22.25 m — the aquifer, almost exactly — where the truth's conductance is
0.627 S; the gate's upper edge came back at 0.427 S, `search [not converged]`,
`verified = false`. The truth sits above the reported upper edge. Not a
contradiction: a search edge is where the solver stopped converging, not where
chi2 crossed 45.84, and here it stopped below the truth. A `search` upper edge
must be read as indeterminate, and a verdict built on it would be wrong in the
direction of claiming more resolution than the data have.

**And EdgeFinder cannot declare such an edge located.** Its test
(`bisect_upper!`) needs two consecutive refinements in which the edge moved
less than `dex_tol` AND the re-solved bracket nodes' chi2 changed less than
`chi_tol = 0.5`. A capped probe is `Inf`, so the second condition is never met
while the upper bracket is a cap; the streak never reaches 2, the search runs to
`maxref` (`edge_max_iter = 12`) and returns `converged = false`, which the gate
records as `edge_hi_kind = "search"` and `verified = false`. On 2P, 4 Dec, the
bracket was 0.002 dex wide after 25 probes and the finder kept going. That
outcome is correct -- the data were never seen to cross 45.84 -- but the hour
spent confirming it was not. Either terminate on `dex_tol` alone when the upper
bracket is `Inf` and label the edge INDETERMINATE, or retry capped probes from
another start before they are allowed to stand as a bracket.

## The admissibility test

A node is **admissible** when its lowest achievable misfit satisfies

    chi2 <= ndata + delta_chi2,    delta_chi2 = 3.84

**Do NOT cite 1-dof profile-likelihood theory for this threshold.** Corrected
after review, 4 Dec 2026; an earlier version of this document did. Wilks gives
3.84 as the 95% critical value for `Delta chi2 = chi2(C) - chi2_min`, measured
from the UNCONSTRAINED minimum. Referencing to `ndata` instead licenses far
more than 3.84:

| | chi2_min | N | threshold | Delta chi2 allowed |
|---|---|---|---|---|
| 2P (synthetic) | 28.459 | 42 | 45.84 | **17.38** |
| UD42 (field) | 15.029 | 41 | 44.84 | **29.81** |

Describe it plainly instead: an **absolute data-fit threshold**, `chi2/N <= 1.091`
for N = 42, chosen so that overfitting at the unconstrained minimum cannot
reject a valid model. That choice has a reason — referencing to an over-fitted
minimum measures every Delta from the wrong floor and excluded the truth on the
synthetics — and it is a deliberately conservative one, not a theorem.

**Both thresholds already exist in the code.** `fieldrun/stages/run_aem_profile.jl`
stores `rlevel_abs = ndata + 3.84` and `rlevel_rel = chi2_ref + 3.84` side by
side, and the RELATIVE one is the Wilks threshold. This is therefore a choice
about which to quote, not a missing capability, and the manuscript should say
which it quotes and why rather than borrow the other's justification.

A node is excluded when `exclude_on_bound = true` and any cell sits on a model
bound, and when `require_settled = true` and the solve did not settle. In both
cases its chi2 is an **upper bound**, so it can be neither admitted nor
rejected — see *Three states* below.

## The edges

`edge_method = bisect`, `edge_tol = 0.005`, `edge_max_iter = 12`. Each
bisection step **solves the forced problem at a new C** rather than
interpolating between nodes; that is what lets the fine grid be only 15 nodes.
An edge the bisection cannot bracket inside the fine grid is reported **OPEN**.

Bisection only ever moves an edge outward, so it only ever loosens the result.

**Which lambda2 the edges use depends on the gate, and an earlier version of
this section got it wrong for the two-pass one.** In the two-pass gate
`l2prof = minimum(LAM_SET)` is, as its own comment says, "recorded for
provenance only": `chi2_at` loops the whole of `LAM_SET` and takes the best,
so the edges are priced on the same set as the interior and there is no
inconsistency to resolve. The single-pass gate is the one that bisects at a
single rung, `minimum(keys(SW))`, while its interior uses three.

**Which lambda2 set depends on which gate.** The two-pass gate the workflow
runs uses the fixed `LAM_SET = [0.01, 0.1]`, so `l2prof = 0.01`; the
single-pass gate uses `(lambda_hat/10, lambda_hat, lambda_hat*10)`, so
`l2prof = 10` on 2P. The fixed set is the deliberate choice, and the reason is
written at its definition: the band is the MINIMUM chi2 over the set at each
forced C, so heavier smoothing can only narrow it, and the conservative band
comes from the light end. A `lambda_hat`-anchored ladder was tried on 18 Nov
2026 and never tries anything below 10; it put 2P's upper edge at 5.8863 S
against the validated 6.3697 – 7.1469 S, 0.034 dex low. `lambda_hat` belongs to
the evidence calculation, not to the band.

**But pass 1 does not use that set.** The coarse pass sweeps at `lambda_hat`
while pass 2 and the band use `LAM_SET`, so the grid is bracketed at one
damping and priced at another — three to four decades apart on 2P, where
`lambda_hat = 100`. A coarse node admissible at 100 need not be admissible at
0.01, because the light solves reach low misfit by running into the
`sigma_bounds` and are then disqualified. This is what made the 4 Dec run
unverified: 15 of 15 fine nodes sat on a bound at `lambda2 = 0.01`, the fine
grid's top node reached chi2 = 1572, the bracket was lost, and both edges fell
back to extended search (13 and 38 solves). The gate caught this itself and
wrote `verified = false` rather than publishing the band. Unresolved: pass 1
should sweep the same set the band is defined on, or the coarse range should be
widened as the warning advises.

## The solver's caps decide admissibility, and that is backwards

`src/occam_core.jl` bounds each `:map` solve by `NSTEPS_MAP = 120` steps and
`NFEV_MAX = 1500` forward models, and defines

    settled = (nacc >= 1) && (converged || exhausted) && !budget && (nj < nsteps)

A solve that hits either cap is **not settled**. Under `:uniform` the gate's
admissibility is `good[i] = nf.settled`, so **a conductance is dropped from the
band when the solver runs out of work, not only when the data reject it.** The
solver's own comment at `settled` says the chi2 of such a fit "is an upper
bound" — and an upper bound is exactly the wrong thing to reject on. If a capped
node's upper bound still clears `N + 3.84` the node is admissible; if it does
not, nothing follows, because the true minimum may lie below it. The honest
state is INDETERMINATE, the middle state of the next section, and a boolean
`good` collapses it.

Measured on the 4 Dec `:cond` run: at `lambda2 = 0.01` every node sat on a
bound, every one was re-solved from a cold start, and the backward sweep
reported 4 of 15 admissible — but `node_good`, the per-node best over rungs,
was 13 of 15, and both exclusions were genuine misfits (chi2 563 and 1572). So
the best-over-rungs rule rescued the band that time. It will not always.

What the 4 Dec run did NOT record is **why** each node was excluded: the
artefact carries `node_good` and `node_nbound` but no per-node `settled`,
`budget` or `capped`. Since 4 Dec the gate logs those for every unsettled node
(`NOT settled -- budget=... capped=... nfev=...`), so a run can be audited from
its log. Storing them in the artefact and feeding `gate_states.jl` is the
right fix; it touches `best_of`, `revsw` and both merge blocks, and was not
done while a production run was in flight.

Those caps are also most of the run time: one solve is up to 1500 SkyTEM
forward models, and the edge bisection calls `chi2_at` at every `LAM_SET` rung
per step. On 4 Dec the coarse pass took 0.45 h, the fine pass 3.6 h, and
refinement plus edges about 8.5 h of the 13.

## Three states, not two

A node whose chi2 is an upper bound — cells on a bound, an unsettled solve, or
a misfit priced on fewer lambda2 rungs than the rest of the column — is
**INDETERMINATE**. It is not admissible and it must not be called rejected,
because "rejected" narrows the band and makes certification *easier*.

`src/gate_states.jl` holds this as `classify_nodes`, cut at the gate's own
REJECTED-FAR level of `2 x threshold`: above that a short price is still a
rejection. The rule exists because on 1 December nine nodes priced on one
lambda2 rung of four were recorded as rejections, and **eight of the nine were
admissible** when re-solved on the full ladder — moving 3S's upper edge from
1.3622 to 1.4000 S and 2Sv2's from 5.0596 to 5.6905 S.

## Stopping criteria

Stage 4 calls `occam(...; mode = :map, ...)` and passes **no** `nsteps` and
**no** `chistall`, so:

| criterion | value | effect |
|---|---|---|
| no accepted step | trial must beat `Phi - max(1e-9*abs(Phi), 1e-12)` | the LM damping ladder found nothing better |
| converged | relative Phi gain `< PHI_CONV = 1e-7` | the usual exit |
| budget | `nfev >= 1500` | forward evaluations |
| exhausted | `mu >= MU_MAX` | damping hit its ceiling |
| step ceiling | `nsteps = max(25, NSTEPS_MAP) = 120` | `:map` raises the floor |
| stalled | `chistall = 0.0` | **off** |

`settled = (nacc >= 1) && (converged || exhausted) && !budget && (nj < nsteps)`.

**It stops on Phi, the penalised objective — not on chi2.** These are MAP
models at fixed lambda2, not chi2-minimising models.

### Is it defensible to run past chi2/N = 1?

For the gate, **yes, and it is necessary.** The band needs the *minimum*
achievable misfit at each forced C. Stopping once the fit is adequate yields an
upper bound, and an upper bound above the threshold proves nothing — which is
precisely the defect above. Overfitting is controlled by `lambda2`, not by when
the optimiser stops: every wiggle costs `lambda2 ||R m||^2`. Early stopping is
regularisation by accident and makes the answer depend on the optimiser's path.

The classical Occam position — stop at chi2 = N, below which you are fitting
noise — is `mode = :target` in this codebase and answers a different question.
The gate uses `:map` deliberately.

## Two things that are NOT settled

**1. The noise model may be too generous, and the threshold is absolute.**
Measured on the 2P production run, `ndata = 42`:

    best achievable chi2 = 28.459   ->   chi2/N          = 0.678
                                    ->   chi2/(N - p_eff) = 0.918   (p_eff ~ 11)
    lambda2 10:    min chi2/N 0.689,  13 of 15 nodes <= N
    lambda2 1000:  min chi2/N 5.503,   0 of 15 nodes <= N

**The right denominator is `N - p_eff`, not `N`.** A damped least-squares fit
spends degrees of freedom, and `calibrate_noise_twoterm` itself targets
`chi2/(N - p_eff) = 1`, not `chi2/N = 1`. On this column p_eff is about 11, so
the best fit sits at 0.918, which is **essentially calibrated** — not the 32%
overstatement that `chi2/N = 0.678` suggests. An earlier draft of this section
read 1.21x of overstated sigma off the wrong ratio; that inference does not
survive the correction, and nothing here should be read as evidence that sigma
is too large by a measurable factor.

What remains true is the structural point: because the threshold is `N + 3.84`
in absolute chi2 units, an overstated sigma would widen the band directly, and
13 of 15 nodes clearing the threshold leaves little room for the data to
discriminate. That is a reason to check sigma, not a measurement that it is
wrong. The delivery's noise model is
`sigma = |d| * sqrt(0.03^2 + RUNC^2)`, the 3% being a blanket figure from the
survey report. Because the threshold is `N + 3.84` in absolute chi2 units, an
overstated sigma widens the band directly. **A 2.45 dex band on a column where
13 of 15 nodes already fit may be reporting the noise model's generosity rather
than the data's ignorance.** The field path shows the same signature: UD42's
`chi2_ref/N` was 0.367.

**And there is no hierarchical noise term on the AEM side to absorb it.** An
earlier draft referred to a "Stage 1 hierarchical noise estimate" for AEM;
there is no such thing. The SNMR trans-D inversion carries
`OptionsNuisance(...; updatenuisances = true)`, so it estimates its own noise
scale `s`. The AEM side does not: `noise_scale = 1.0`, fixed, described in the
config as the AusAEM standard and not tuned. HiQGA's AEM nuisances are
**geometry** — `z_tx`, `z_rx`, `x_rx`, `y_rx`, roll/pitch/yaw — and
`SkyTEM1DInversion.jl` declares none at all. So whatever sigma the delivery
states is what the gate uses, unscaled and unestimated, and any overstatement
passes straight into the band. That asymmetry between the two instruments
belongs in the write-up.

**2. The two gates do not use the same constraint, and they stop differently.**
An earlier version of this section said they "now agree on the constraint
(`:uniform`)". That is false. The two-pass gate the workflow actually runs
(branch `stage4-models`) calls `ctype = :cond` at all three of its solve sites;
only the single-pass gate uses `:uniform`. They agree on the threshold and not
on the constraint, nor on when to stop:

    workflow Stage 4:             nsteps 120,  chistall 0.0   (no stall rule)
    gate_check/uniform_gate.jl:   nsteps 400,  chistall 0.01

So a "lowest misfit" model from a workflow page and one from a paper page are
not the same object; the workflow's is run further and its chi2 will be equal
or lower at the same node. `uniform_gate.jl` also uses a fixed absolute ladder
`[10, 1, 0.1, 0.01]` rather than one anchored to `lambda_hat`, so its
"smoothest that fits" is chosen from a different candidate set.

## Measured bands, for reference

Column 2P, production, identical upstream inputs.

**The truth depends on which window you ask about, so state the window.** The
two gates do not use the same one:

| window | whose | truth window conductance |
|---|---|---|
| 17.50 – 33.50 m | the validated gate, `test_gate_acceptance.jl` | **0.6856 S** |
| 18.25 – 34.25 m | Stage 4, from `stage3` | **0.7314 S** |

0.0281 dex apart, 6.7%. Until 4 Dec 2026 this section quoted 0.6856 S beside
bands computed on the 18.25 – 34.25 m window, which is the wrong truth for
them. Both values are the exact integral of sigma over the stated window on the
truth's own 0.25 m grid, checked by two independent routes in `make_report.jl`.

| gate | lambda2 | band | width | verified |
|---|---|---|---|---|
| Stage 4, `:cond` | 10 / 100 / 1000 | 0.03008 – 8.820 S | 2.467 dex | yes |
| Stage 4, `:cond`, fixed ladder | 0.01 / 0.1 | 0.02957 – 8.063 S | 2.436 dex | **NO** |
| Stage 4, `:uniform`, single pass, 16 nodes | 0.01 / 0.1 | 0.016 – 6.174 S | 2.586 dex | **NO** — upper edge `search` |
| **3P**, `:uniform`, single pass, 16 nodes (5–6 Dec) | 0.01 / 0.1 | 0.0127 – 0.3845 S | 1.481 dex | **NO** — both edges `search`; truth 0.1946 S inside |

The first two differ by **0.031 dex under a 10,000x change in damping**, which
is the useful robustness statement: the band is set by the data, not by the
regularisation.

**Do not quote the second row.** That run (4 Dec 2026, 13 h) wrote
`verified = false`. Its fine grid's top node, 13.72 S, sits on a coarse node
that WAS admissible in pass 1 but reaches chi2 = 1572 in pass 2, so the bracket
was lost and both edges were set by extended search rather than bisection
inside a verified bracket. The cause is structural, not a tuning accident:
**pass 1 sweeps at `lambda_hat` while pass 2 and the band use the fixed
`LAM_SET`**, so the grid is bracketed at one damping and priced at another.
The two can disagree about admissibility at the ends, and here they did.

**The `:uniform` row (assembled 20:07, 4 Dec 2026) is to be quoted as an
interval, not as 6.174 S.** The lower edge is the 0.001 S/m model floor (node
1 fits at chi2 25.4; kind `limit`). The upper edge is where the bisection
stopped after 36 probes at its iteration cap, not where chi2 crossed 45.84:
settled fits at 6.13, 6.16 and 6.17 S read chi2 39.5–39.8, every probe above
~6.2 S hit the step cap, and the lowest settled rejection is 7.43 S at chi2
432. So: **admissible to at least 6.17 S, rejected at 7.43 S, crossing
unobserved.** The gate wrote `verified = false` for exactly this reason. Ten
grid nodes admissible (0.016–4.02 S), four settled and rejected (7.43, 13.7,
46.9, 160 S), two capped at every solve (25.4, 86.6 S). Truth 0.7314 S at
nodes 7–8. `:uniform` did narrow the top against both `:cond` rows, as
predicted. Archived with checksums at
`field_archive/synth_2P_uniform_singlepass_20261204/`.

**Is the `:uniform` row a worse result than the 2 Dec row?** The verdicts are
identical (interval PASS multimodal, water PASS uninformative, salinity
UNDETERMINED, OVERALL UNDETERMINED) and so is the Stage 5 TDS estimate. The
band is nominally 0.12 dex wider, and all of that is the lower edge: the 2 Dec
two-pass fine grid's lowest node was 0.0296 S, so its "closed" lower edge was
the grid's own bottom; the single-pass grid reaches the 0.016 S model floor and
the data admit it. Measured from 0.0296 S the 4 Dec band is 2.32 dex —
narrower. The upper edge came down 0.15 dex, and with it the data-only TDS
bound, 48,647 → 34,052 mg/L. The 2 Dec "verified = yes" was the two-pass
end-node assertion, which never asked whether the upper edge was set by the
data; the 4 Dec "verified = no" is a stricter test the earlier gate did not
apply, failing on a solver limitation (step caps near the edge) that was present
in every run and visible in none until the probes were logged.

## Where the gate stands, 6 December 2026: robust at the nodes, indeterminate at the edge, and one flag that says too little

**Robust:** the band's definition (forced conductance exact by construction and
checked to 1e-8 at every node; the minimum over the light rungs from both
directions; a deterministic ML-II that reproduces to three decimals); the
classification at the grid nodes (2P's verdict identical across three gate
versions; audits match page to artefact node for node); the reporting (the
gate says when it has not located an edge, and the page repeats it); and the
workflow around it (provenance, preflight, bare-clone runs of 2P and 3P to a
page). **Not robust:** the single number carried as the upper edge. In both
production runs it is where the solver stopped converging from the warm starts
it happened to get — the same conductance settled at chi2 12,391 three times
and at 32 once on 3P; capped twice and then fitted on 2P; and on a coarse grid
the search edge landed below the truth. **Inefficient for the same reason:**
a probe that hits the step cap is treated as a rejection, so the finder
bisects between "fits" and "ran out of steps", never converges, runs to its
iteration cap, and that is where 10–19 hours of a column's gate go.

**"Not converged" does not mean "not verified".** The single `verified` flag
conflates two claims:

- **A — the edge is located to `edge_tol` (0.005 dex).** Not verified on 2P or
  3P, and non-convergence is exactly the right reason: the bisection never saw
  chi2 cross the threshold.
- **B — the band is bracketed by solves we trust.** On 2P this IS verified by
  the gate's own record: 6.17 S fitted (settled, chi2 39.8) and 7.43 S was
  rejected (settled, chi2 300–432, from three different starts). The crossing
  lies in that 0.08 dex. For a band 2.5 dex wide that is a good, verified
  result, and it is what gets quoted.

The gate withholds "verified" for failing a *precision* target and reports it
as if the *measurement* had failed. The rule should be two-level:

| level | condition | 2P | 3P |
|---|---|---|---|
| **verified as an interval** | admissible end settled; rejected end settled **from ≥ 2 starts** (a single settled chi2 can be a local minimum 270× the threshold) | 6.17 – 7.43 S, **0.08 dex** | 0.3447 – 1.177 S, 0.53 dex (0.4019 S rejected once only, so it does not count) |
| **verified as an edge** | the bisection converged to `edge_tol` | no | no |

Implementing it is small: the artefact already holds every probe's chi2 and
settledness; `edge_hi_kind` gains a third value and `edge_hi_interval` the
pair. Not done as of this writing; the quoted bands above were read off the
logs by hand.

**One fix for both faults.** Treat a capped probe as INDETERMINATE, retry it
from another start before it may bracket anything, and stop re-solving the
bracket nodes every round. The edge becomes determined (level B at least, A
usually) and cheap (~30 min instead of 4–10 h). With the parallel driver wired
into the workflow and `--norel` the default, a 16-node column is ~2.5 h
instead of 19. That is the first thing to do.

## Files

| path | what |
|---|---|
| `stages/stage4_gate_v2.jl` | the gate |
| `src/occam_core.jl` | the solver: `:uniform`, `:cond`, `:mean`; `:map`, `:target`, `:minimise` |
| `src/gate_states.jl` | adm / indeterminate / rejected |
| `stages/stage4_post.jl` | P(C), the Delta tests, the band's posterior treatment |
| `gate_check/uniform_gate.jl` | the paper's gate, run outside the workflow |
| `tools/make_report.jl` | the page, via `--stage4` |
| `docs/columns.md` | which column is which |
