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

The point of doing it this way is stated in `stages/stage4_gate_v2.jl` and
worth keeping in the write-up: **nothing here uses a posterior or a prior**, so
every objection that can be raised about the sampler lands somewhere else.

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

## The admissibility test

A node is **admissible** when its lowest achievable misfit satisfies

    chi2 <= ndata + delta_chi2,    delta_chi2 = 3.84

3.84 is the 95% point of chi2 with one degree of freedom — one forced
parameter. **The reference is `ndata`, not the achieved minimum.** Referencing
to an over-fitted unconstrained minimum measures every Delta from the wrong
floor and excluded the truth on the synthetics; both are printed, the band uses
`ndata`.

A node is excluded when `exclude_on_bound = true` and any cell sits on a model
bound, and when `require_settled = true` and the solve did not settle. In both
cases its chi2 is an **upper bound**, so it can be neither admitted nor
rejected — see *Three states* below.

## The edges

`edge_method = bisect`, `edge_tol = 0.005`, `edge_max_iter = 12`. Each
bisection step **solves the forced problem at a new C** rather than
interpolating between nodes; that is what lets the fine grid be only 15 nodes.
An edge the bisection cannot bracket inside the fine grid is reported **OPEN**.

Bisection only ever moves an edge outward, so it only ever loosens the
certification.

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

    best achievable chi2 = 28.459   ->   chi2/N = 0.678
    lambda2 10:    min chi2/N 0.689,  13 of 15 nodes <= N
    lambda2 1000:  min chi2/N 5.503,   0 of 15 nodes <= N

The best fit is **32% below the stated noise level** and 13 of 15 conductances
already fit within `N`. The delivery's noise model is
`sigma = |d| * sqrt(0.03^2 + RUNC^2)`, the 3% being a blanket figure from the
survey report. Because the threshold is `N + 3.84` in absolute chi2 units, an
overstated sigma widens the band directly. **A 2.45 dex band on a column where
13 of 15 nodes already fit may be reporting the noise model's generosity rather
than the data's ignorance.** The field path shows the same signature: UD42's
`chi2_ref/N` was 0.367.

**2. The workflow gate and the paper's gate stop differently.** They now agree
on the constraint (`:uniform`) and the threshold, and not on when to stop:

    workflow Stage 4:             nsteps 120,  chistall 0.0   (no stall rule)
    gate_check/uniform_gate.jl:   nsteps 400,  chistall 0.01

So a "lowest misfit" model from a workflow page and one from a paper page are
not the same object; the workflow's is run further and its chi2 will be equal
or lower at the same node. `uniform_gate.jl` also uses a fixed absolute ladder
`[10, 1, 0.1, 0.01]` rather than one anchored to `lambda_hat`, so its
"smoothest that fits" is chosen from a different candidate set.

## Measured bands, for reference

Column 2P, production, identical upstream inputs, truth window conductance
**0.6856 S** — inside every band below.

| gate | lambda2 | band | width |
|---|---|---|---|
| Stage 4, `:cond` | 10 / 100 / 1000 | 0.03008 – 8.820 S | 2.467 dex |
| Stage 4, `:cond`, fixed ladder | 0.01 / 0.1 | 0.02957 – 8.063 S | 2.436 dex |
| Stage 4, `:uniform` | 10 / 100 / 1000 | *pending the 4 Dec re-run* | |

The first two differ by **0.031 dex under a 10,000x change in damping**, which
is the useful robustness statement: the band is set by the data, not by the
regularisation. `:uniform` is the stronger constraint, so the band is expected
to narrow — that is a prediction, not a measurement.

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
