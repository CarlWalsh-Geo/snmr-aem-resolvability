#!/usr/bin/env julia
# uniform_bisect.jl -- locate a uniform-window edge to two significant figures.
#
#   julia --project=. gate_check/uniform_bisect.jl --col 3S --out <folder> \
#         --upper 1.1246,1.6 --lower 0.284525,0.505964
#
# Each --end takes "admissible,rejected" -- the order is the bracket, not the
# magnitude, so an upper edge reads low,high and a lower edge reads high,low.
# Every trial is a full uniform-window ladder (10, 1, 0.1, 0.01) with the stall
# rule, exactly as the profile ran.
#
# THE BAND RULE (23 Nov). A trial within 2.0 of its threshold is re-solved from
# two further starts drawn inside the bounds; the three must agree to 0.5 or the
# trial is UNDECIDED and the bisection stops with the bracket it has.
#
# Both rules are located from the SAME cache of solves: absolute (N + 3.84) and
# relative (chi2ref + 3.84, chi2ref the profile's minimum for this column).
using JLD2, Printf, LinearAlgebra, SparseArrays, Random, Statistics, Dates
const HERE=@__DIR__; const ROOT=normpath(joinpath(HERE,"..")); cd(ROOT)
include(joinpath(ROOT,"src","aem_setup.jl"))
include(joinpath(ROOT,"src","occam_core.jl")); using .OccamCore
const SK = HiQGA.transD_GP.SkyTEM1DInversion

const ARG=Dict{String,String}()
let i=1; while i<=length(ARGS)
  startswith(ARGS[i],"--") && i<length(ARGS) ? (ARG[ARGS[i][3:end]]=ARGS[i+1]; i+=2) : (i+=1)
end end
arg(k,d)=get(ARG,k,d)
const COL=arg("col","3P"); const OUT=arg("out",""); isempty(OUT) && error("--out required")
# --rule abs|rel|both. A bracket valid for one rule need not be valid for the
# other: on 3P, 0.3582 S is admissible absolutely (40.37 < 45.84) and rejected
# relatively (40.37 > 29.06). Seeding both bisections from one bracket gave a
# relative "edge" that was an artefact of starting outside the bracket. The
# rules are now seeded, and run, separately.
const RULE=arg("rule","both")
RULE in ("abs","rel","both") || error("--rule must be abs, rel or both")
const LADDER=(10.0,1.0,0.1,0.01); const BAND=2.0; const AGREE=0.5; const MAXIT=8
# --lam2min: admit a conductance only if it fits with a model at least as
# SMOOTH as this lambda2. Ruled 25 Nov 2026, after the edge-by-rung table
# showed that two of the four published edges rest on accepting the roughest
# rung: 3P's 0.36 S is rejected using only rungs at lambda2 >= 1 (chi2 57.62
# against 45.84), and 2Pv2's 5.9 S is rejected at lambda2 >= 10. The paper
# leads with the smooth-model edge, so the bisector has to be able to find it.
#
# The ladder is warm-started downward, so restricting it keeps the coarse
# rungs and drops the fine ones -- exactly the models a smooth-edge claim is
# allowed to use. 0 means the whole ladder, which is the previous behaviour.
const LAM2MIN = parse(Float64, arg("lam2min","0"))
const LADDER_USED = Tuple(l for l in LADDER if l >= LAM2MIN - 1e-12)
isempty(LADDER_USED) && error("--lam2min $LAM2MIN leaves no rung; the ladder is $(LADDER)")
LAM2MIN > 0 && @printf("RUNG FLOOR: lambda2 >= %g, so the ladder is %s\n",
                       LAM2MIN, string(LADDER_USED))
# STOPPING RULE: bracket WIDTH, not "both ends round alike". The old rule could
# never fire when a rounding boundary sat inside the bracket -- 3S's upper edge
# straddled 1.45 and its lower edge 0.415, so each kept bisecting a bracket
# already narrow enough to quote. Ruled 24 Nov 2026: 3% by default.
const WIDTH = parse(Float64, arg("width","0.03"))
const TIMEOUT = parse(Float64, arg("timeout","0"))   # seconds; 0 = no limit
const NOREPEAT = haskey(ARG,"norepeat")              # skip the three-start test

# --win and --stage0 let a job ask a DIFFERENT question of the same column:
# the Stage 3 tie-break windows, and the re-seeded noise realisations and
# clay-thickness variants, none of which may repoint the snapshot's LATEST
# symlink. Both default to the paper's columns, so every committed invocation
# behaves exactly as before.
function winof(col)
  haskey(ARG,"win") || return col in ("3P","3S") ? (7.5,23.5) : (17.5,33.5)
  v = parse.(Float64, split(ARG["win"],","))
  length(v)==2 || error("--win takes top,bot")
  v[1] < v[2] || error("--win top must be above bot, got $(ARG["win"])")
  (v[1], v[2])
end
const WIN = winof(COL)
const STAGE0 = arg("stage0","outputs/synth_$COL/stage0_synth_$COL.jld2")
isfile(STAGE0) || error("no Stage 0 artefact at $STAGE0")
A=load(STAGE0)
ρ0=fill(100.0,length(A["z"])); ρ0[A["z"].<0].=1e12
aem=SK.dBzdt(; timeslow=A["times_low"],ramplow=A["ramp_low"],zRxlow=A["z_rx"],
  zTxlow=A["z_tx"],timeshigh=A["times_high"],ramphigh=A["ramp_high"],
  zRxhigh=A["z_rx"],zTxhigh=A["z_tx"],rRx=A["r_rx"],rTx=A["r_tx"],
  z=copy(A["z"]),ρ=ρ0,lowpassfcs=A["lowpass_fc"],calcjacobian=true)
aem.dlow=copy(A["d_low"]); aem.dhigh=copy(A["d_high"])
aem.σlow=copy(A["sigma_low"]); aem.σhigh=copy(A["sigma_high"])
aem.selectlow=copy(A["select_low"]); aem.selecthigh=copy(A["select_high"])
aem.ndatalow=Int(A["ndata_low"]); aem.ndatahigh=Int(A["ndata_high"])
sg=vcat(aem.σlow[aem.selectlow],aem.σhigh[aem.selecthigh])
aem.W=sparse(Diagonal(1 ./ sg)); aem.res=zeros(length(sg)); aem.J=zeros(length(sg),length(aem.ρ)-1)
setbounds!(-3.0,0.30103)
zall=A["zall"]; n=length(aem.ρ)-1; ndata=A["ndata"]
dzc=diff(vcat(0.0,collect(Float64,zall))); R=makeR1(n); m0=fill(-2.0,n)
wt,wb=WIN; ct=vcat(0.0,collect(Float64,zall)[1:end-1]); cb=collect(Float64,zall)
ov=[max(0.0,min(cb[i],wb)-max(ct[i],wt)) for i in 1:n]
fixidx=findall(>(1e-9),ov); dzeff=copy(dzc); dzeff[fixidx].=ov[fixidx]
const L=sum(dzeff[fixidx]); const LO,HI=getbounds()
const THR_ABS=ndata+3.84

# chi2ref from the profile this column already ran
sh=filter(f->startswith(f,"shard_$(COL)_"), readdir(OUT))
# IN A FUNCTION, NOT A TOP-LEVEL LOOP. `cref = min(cref, ...)` inside a bare
# `for` assigns to a NEW LOCAL -- Julia's soft scope -- so cref stayed Inf and
# the relative threshold would have been Inf, making every value admissible
# under that rule. It threw instead of running, which is the good outcome.
function profile_chiref(shards)
    c = Inf
    for f in shards
        d = load(joinpath(OUT, f))
        for i in eachindex(d["chi2"])
            isnan(d["lambda2"][i]) && continue
            d["lambda2"][i] < 0.011 && isfinite(d["chi2"][i]) && (c = min(c, d["chi2"][i]))
        end
    end
    c
end
cref = profile_chiref(sh)
# --rule abs needs no profile at all: its threshold is N + 3.84. Demanding one
# stopped every re-seeded or re-windowed column -- which has no profile of its
# own -- from running the absolute bisection it was launched for.
isfinite(cref) || RULE == "abs" ||
  error("no finite profile chi2 for $COL; cannot set the relative threshold")
const THR_REL=cref+3.84
@printf("uniform_bisect %s: thresholds absolute %.2f, relative %.3f (chi2ref %.4f)\n",
        COL, THR_ABS, THR_REL, cref); flush(stdout)

MODELS=Dict{String,Vector{Float64}}(); CACHE=Dict{Tuple{Float64,Int},Float64}()
# A rung-floored run is a DIFFERENT result and must not overwrite the
# all-rungs one, so the floor is in the filename.
# THE ENDS GO IN THE NAME TOO. Two invocations of the same column, same rule
# and same floor but different ends wrote the SAME file: on 25 Nov the 3S
# lower edge at lambda2 >= 10 was written at 07:06 and overwritten by the
# upper edge at 07:14, ten minutes later. The number survived in the log and
# the models did not. Fourth artefact lost to a name collision in this
# project; the rule is that the filename carries everything that makes the
# result different.
const ENDSUF = string(isempty(arg("upper","")) ? "" : "_up",
                      isempty(arg("lower","")) ? "" : "_lo")
const TAGSUF = (RULE=="rel" ? "_rel" : "") *
               (LAM2MIN > 0 ? "_lam$(replace(string(LAM2MIN), "." => "p"))" : "") *
               ENDSUF
const MODFILE = joinpath(OUT, "models_$(COL)$(TAGSUF).jld2")
function ladder(C, st)
  haskey(CACHE,(C,st)) && return CACHE[(C,st)]
  v=log10(C/L)
  (LO-1e-12<=v<=HI+1e-12) || (CACHE[(C,st)]=NaN; return NaN)
  Random.seed!(20261116+1000*st)
  m = st==1 ? fill(-2.0,n) : (LO .+ (HI-LO).*rand(n))
  # LOWEST CHI2 OVER THE RUNGS ACTUALLY RUN, not the last one. With the whole
  # ladder the last rung is also the lowest, so this is unchanged there; with
  # a floor the last rung run is the coarsest fine one and need not be the
  # best, and taking the last would under-report what a smooth model achieves.
  chi=NaN; best=Inf
  for l2 in LADDER_USED
    try
      m,chi,_,nf = occam(aem,m,m0,R,ndata; fixidx=fixidx,fixval=v,mode=:map,
        ctype=:uniform,dz=dzeff,lambda2=l2,beta2=0.01,withH=false,info=true,
        nsteps=400,chistall=0.01)
      MODELS["$(C)_$(st)_$(l2)"]=copy(m)
      isfinite(chi) && (best = min(best, chi))
      # SAVE AS SOON AS SOLVED, not at the end. 3S's models were lost on
      # 24 Nov because a process holding them only in memory was stopped;
      # the edges survived in the log, the models did not. Ruled: every gate
      # job writes each trial's model to disk the moment it exists.
      jldsave(MODFILE; models=MODELS, col=COL, written=string(now()))
    catch e
      @printf("    C=%.6g start %d l2=%.2f THREW: %s\n",C,st,l2,first(sprint(showerror,e),50))
      chi=NaN; break
    end
  end
  CACHE[(C,st)] = isfinite(best) ? best : chi
end

"chi2 at C with the band rule; returns (chi, decided, starts)"
function evaluate(C, thr)
  c1=ladder(C,1); isnan(c1) && return (NaN,false,[c1])
  (NOREPEAT || abs(c1-thr) > BAND) && return (c1,true,[c1])
  cs=[c1, ladder(C,2), ladder(C,3)]
  good=filter(isfinite,cs)
  length(good)<3 && return (c1,false,cs)
  (median(good), (maximum(good)-minimum(good))<=AGREE, cs)
end

sig2(x)=round(x, sigdigits=2)

"bisect between an admissible and a rejected conductance"
function bisect(Ca, Cr, thr, label)
  @printf("  %s edge, threshold %.3f: bracket %.6g (adm) / %.6g (rej)\n", label, thr, Ca, Cr)
  starts=Any[]; undecided=false; t0=time()
  for it in 1:MAXIT
    w = abs(Cr-Ca)/min(Ca,Cr)
    if w <= WIDTH
      @printf("    bracket width %.2f%% <= %.2f%%; stopping\n", 100w, 100WIDTH); break
    end
    if TIMEOUT > 0 && time()-t0 > TIMEOUT
      @printf("    TIME LIMIT %.0f s reached, bracket width %.2f%%; reporting the bracket\n",
              TIMEOUT, 100w); undecided=true; break
    end
    mid = 10^((log10(Ca)+log10(Cr))/2)
    chi, decided, cs = evaluate(mid, thr)
    push!(starts, (C=mid, chi2=chi, decided=decided, starts=cs))
    @printf("    trial %.6g -> chi2 %s %s\n", mid,
            isnan(chi) ? "NaN" : @sprintf("%.4f",chi),
            decided ? (chi<=thr ? "admissible" : "rejected") : "UNDECIDED")
    flush(stdout)
    if isnan(chi) || !decided; undecided=true; break; end
    chi<=thr ? (Ca=mid) : (Cr=mid)
  end
  edge = 10^((log10(Ca)+log10(Cr))/2)
  (edge=sig2(edge), edge_raw=edge, bracket=(Ca,Cr), undecided=undecided, starts=starts)
end

res=Dict{String,Any}()
for (endname, key) in (("upper","upper"), ("lower","lower"))
  spec=arg(endname,""); isempty(spec) && continue
  a,r = parse.(Float64, split(spec,","))
  ss=Any[]; und=false
  if RULE in ("abs","both")
    ra = bisect(a,r,THR_ABS,"$endname absolute")
    res["edge_abs_$key"]=ra.edge; res["bracket_abs_$key"]=collect(ra.bracket)
    append!(ss, ra.starts); und |= ra.undecided
    @printf("  => %s absolute %.6g S%s\n", endname, ra.edge, ra.undecided ? "  [UNDECIDED]" : "")
  end
  if RULE in ("rel","both")
    rr = bisect(a,r,THR_REL,"$endname relative")
    res["edge_rel_$key"]=rr.edge; res["bracket_rel_$key"]=collect(rr.bracket)
    append!(ss, rr.starts); und |= rr.undecided
    @printf("  => %s relative %.6g S%s\n", endname, rr.edge, rr.undecided ? "  [UNDECIDED]" : "")
  end
  res["starts_$key"]=[(C=s.C,chi2=s.chi2,decided=s.decided,starts=s.starts) for s in ss]
  res["undecided_$key"]=und
  println()
end

prof=Dict{Float64,Float64}()
for f in sh
  d=load(joinpath(OUT,f))
  for i in eachindex(d["C"])
    isnan(d["lambda2"][i]) && continue
    d["lambda2"][i]<0.011 && (prof[d["C"][i]]=d["chi2"][i])
  end
end
adm=[k for k in keys(prof) if prof[k]<=THR_ABS]
floorC=10.0^LO*L
# `minimum(adm)` throws on an empty collection, and `prof` is empty whenever
# the run has no profile of its own. That is every --rule abs job on a new
# window or a new noise seed: the crash would land here, after the solves.
res["end_lower"] = haskey(res,"edge_abs_lower") ? "data" :
    isempty(adm) ? "no profile in this folder" :
    (isapprox(minimum(adm),floorC;rtol=1e-3) ? "stated limit" : "unresolved")
res["end_upper"] = haskey(res,"edge_abs_upper") ? "data" : "unresolved"
res["chiref"]=cref; res["threshold_abs"]=THR_ABS; res["threshold_rel"]=THR_REL
res["col"]=COL; res["L"]=L; res["window"]=collect(WIN); res["models"]=MODELS
res["lam2min"]=LAM2MIN; res["ladder_used"]=collect(LADDER_USED)
# The parameter bounds belong in every artefact that holds models: a reader
# cannot say which cells sit on a limit without them, and a bisect artefact
# recorded none, so a folder holding only bisections carried no bounds at all.
res["mbounds"]=collect(getbounds()); res["ndata"]=ndata

# ceilings at the upper edge, porosity from max(0.25, SNMR p05) to 0.40
const SNMR_P05=Dict("3P"=>0.2760,"3S"=>0.2601,"2Pv2"=>0.2466,"2Sv2"=>0.2413)
# A column this dict does not know -- a clay-thickness variant, a re-windowed
# run -- used to KeyError HERE, after every solve was done. The floor is
# max(0.25, p05) anyway, so an unknown column falls back to 0.25 and SAYS so;
# --snmrp05 states it instead of guessing.
function porosity_floor(col)
  haskey(ARG,"snmrp05") && return max(0.25, parse(Float64, ARG["snmrp05"]))
  haskey(SNMR_P05,col) && return max(0.25, SNMR_P05[col])
  @printf("  NOTE: no SNMR p05 recorded for %s; porosity floor 0.25 (pass --snmrp05 to state it)\n", col)
  0.25
end
if haskey(res,"edge_abs_upper")
  C=res["edge_abs_upper"]; plo=porosity_floor(COL); mid=0.5*(plo+0.40)
  ceil_(φ,m)=(C/L)/φ^m*6400.0
  res["ceilings"]=[ceil_(0.40,1.50), ceil_(mid,1.70), ceil_(plo,1.90)]
  res["ceiling_porosity"]=[plo,0.40]
  @printf("  ceilings at %.6g S (porosity %.4f-0.40): %.0f / %.0f / %.0f mg/L\n",
          C, plo, res["ceilings"]...)
end

f=joinpath(OUT, "bisect_$(COL)$(TAGSUF).jld2")
# A SECOND GUARD, because the name alone was not enough once. Nothing the
# bisector writes may replace an existing result; a rerun goes to a new folder.
!isfile(f) || error("""
    $f already exists.
      A bisection never overwrites a result. Run into a new --out folder, or
      move the existing file aside if it is known to be superseded.""")
# jldsave takes keyword args, so a String-keyed Dict must be converted
jldsave(f; (Symbol(k) => v for (k,v) in res)...)
open(joinpath(OUT, "bisect_$(COL)$(TAGSUF).md"),"w") do io
  println(io,"# Uniform-window edges, $COL\n")
  @printf(io,"thresholds: absolute %.2f, relative %.3f (chi2ref %.4f)\n\n",THR_ABS,THR_REL,cref)
  # ONE LINE PER RULE, reading only the keys this run actually wrote. The old
  # line asked for `edge_rel_$e` and `bracket_$e`, neither of which --rule
  # leaves behind: the 3S absolute run threw KeyError here after sixteen hours
  # of solves and its .md stops at the thresholds line. The jld2 is written
  # first, which is the only reason those edges were recoverable at all.
  for e in ("upper","lower"), rule in ("abs","rel")
    haskey(res,"edge_$(rule)_$e") && haskey(res,"bracket_$(rule)_$e") || continue
    bk = res["bracket_$(rule)_$e"]
    @printf(io,"- %s edge, %s rule: %.6g S, bracket %.6g-%.6g%s\n",
      e, rule=="abs" ? "absolute" : "relative", res["edge_$(rule)_$e"],
      bk[1], bk[2], get(res,"undecided_$e",false) ? "  [UNDECIDED]" : "")
  end
  @printf(io,"\nends: lower %s, upper %s\n",res["end_lower"],res["end_upper"])
  haskey(res,"ceilings") && @printf(io,"ceilings: %.0f / %.0f / %.0f mg/L\n",res["ceilings"]...)
  @printf(io,"models saved: %d\n",length(MODELS))
end
println("wrote ",f)
