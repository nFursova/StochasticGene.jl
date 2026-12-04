# Task 1: initial trace fits for the Figure 2/3 model comparison.
#
# Same construction as 12_stage_trace_separate_noise.jl (separate fits, the default) and
# 14_stage_trace_joint_gene.jl (SG_FIT_MODE=joint). Priors, noise handling, ties and the hidden-unit
# construction come from fig23_common.jl (copied from script 12).
#
# Separate fits (SG_FIT_MODE=separate, default): every sample (3Prime, 5Prime) and every condition
# (gene, enhancer) is its own fit, nothing is shared.
#   hierarchy   classic hierarchical=(2, per-trace params, ()): population block + per-trace blocks
#   noise       offsets 1, 3 (background mean, reporter mean) fitted PER TRACE
#               offsets 2, 4 (background SD, reporter SD) fitted once per sample
#   kinetics    one value per sample: G transitions, Initiate, Rshift_1, Eject
#   ties        all Rshift rates equal (Rshift_1 fitted, the others tied to it); Eject separate
#   decay       not fitted
#   hidden-unit models (gior, hR12, hR23, hIni, hR12R23, hR12R23Ini): promoter = unit 1 (observed),
#               hidden 2-state regime = unit 2 (G=2, R=0, rates k_f, k_b); while the regime is in its
#               high state each targeted promoter rate is multiplied by (1 + gamma), gamma > 0, one
#               gamma per target. Fitted as tracejoint with only unit 1 observed, with the explicit
#               per-parameter proposal-CV vector of script 12.
#
# Joint fits (SG_FIT_MODE=joint): 3Prime and 5Prime of one condition fitted together on the
# shared-parameter path of script 14 (all kinetic rates :top, noise means per trace, noise SDs per
# sample). Only models WITHOUT a hidden unit: there is no shared-parameter path for coupled models.
#
# Rshift ties and trace blocks. In the classic hierarchical path every trace block takes the population
# value only for the FITTED shared parameters; a tied rate (Rshift_2.. tied to Rshift_1) is set by
# fixedeffects in the population block only and keeps its starting value in every trace block, so the
# likelihood would use the prior mean (1/SG_RSHIFT_MINUTES) for Rshift_2.. of each trace. With
# SG_TIE_TRACE_BLOCKS=true (default) the tie group also lists Rshift_2.. of every trace block, so all
# Rshift rates of every trace equal the fitted Rshift_1. SG_TIE_TRACE_BLOCKS=false stages the tie
# exactly as script 12 (population block only).
#
# Models: fig23_common.jl model_list(): 9 reporter configurations (R S insertstep)
#   301 401 501 302 403 504 303 404 505  x  2-state (none, gior) + 3-state (none, cyc, kp, hR12, hR23,
#   hIni, hR12R23, hR12R23Ini) = 90 models per sample per condition. No splicing.
#   SG_MODELS (full names, e.g. 3301none,3403hR12) overrides; SG_CONFIGS and SG_TOPOLOGIES filter.
#
# Output: one results folder for the whole task (keys <sample>-tr-<model>-<condition>, joint keys
# <s1>-<s2>-trs-<model>-<condition>), one swarm folder per condition (swarm-<resultfolder>-<condition>,
# joint: swarm-<resultfolder>-joint-<condition>). Existing rates files of the staged keys are never
# overwritten (the script stops).
#
# Run:
#   export SG_ROOT=/data/Larsonlab/Nadya/StochasticGene
#   export SG_PROJECT=/data/$USER/sg201
#   export SG_TAG=$(date +%F)
#   export SG_DATA_3PRIME=<3Prime trace folder> SG_DATA_5PRIME=<5Prime trace folder>
#   julia --project="$SG_PROJECT" 20_stage_task1_traces.jl
#   # then submit the printed swarm lines, one per condition
#
# Environment (defaults):
#   SG_ROOT, SG_PROJECT=/data/$USER/sg201, SG_TAG=<date>
#   SG_CONDITIONS=gene,enhancer (joint: gene), SG_SAMPLES_LIST=3Prime,5Prime
#   SG_DATA_3PRIME=traces/3Prime, SG_DATA_5PRIME=traces/5Prime (as-is, under SG_ROOT or SG_ROOT/data)
#   SG_RESULTFOLDER=fig23-task1-<tag>, SG_FIT_MODE=separate|joint
#   SG_MODELS, SG_CONFIGS, SG_TOPOLOGIES (joint default: none,cyc,kp)
#   SG_MAXTIME=43200 SG_SAMPLESTEPS=10^12 SG_SAMPLE_STRIDE=1000 SG_NCHAINS=16 SG_WRITESAMPLES=true
#   SG_PROPCV_RATE=0.05 SG_PROPCV_NOISE=0.001 (joint: SG_PROPCV_TOP=SG_PROPCV_RATE)
#   SG_TIE_TRACE_BLOCKS=true
#   priors (fig23_common.jl, do not change for this analysis): SG_PRIOR_G=0.01 SG_PRIORCV_G=1.0
#   SG_PRIOR_INITIATE=0.2 SG_PRIORCV_INITIATE=0.25 SG_RSHIFT_MINUTES=2.5 SG_PRIORCV_R=0.25
#   SG_EJECT_RATE=1.0 SG_PRIORCV_EJECT=0.25 SG_GIOR_GAMMA=0.1 SG_GIOR_GAMMA_CV=10

include(joinpath(@__DIR__, "fig23_common.jl"))

const FIT_MODE = lowercase(strip(envstr("SG_FIT_MODE", "separate")))
FIT_MODE in ("separate", "joint") || error("SG_FIT_MODE must be separate or joint, got $(repr(FIT_MODE))")
const JOINT = FIT_MODE == "joint"
const CONDITIONS = csvlist("SG_CONDITIONS", JOINT ? "gene" : "gene,enhancer")
isempty(CONDITIONS) && error("SG_CONDITIONS is empty")
for c in CONDITIONS
    c in ("gene", "enhancer") || error("SG_CONDITIONS entries must be gene or enhancer, got $c")
end
const SAMPLES = csvlist("SG_SAMPLES_LIST", "3Prime,5Prime")
for s in SAMPLES, c in CONDITIONS
    haskey(NOISE_PRIORS, (s, c)) || error("no noise priors for sample $s, condition $c (known: 3Prime, 5Prime)")
end
JOINT && length(SAMPLES) < 2 && error("SG_FIT_MODE=joint needs at least two samples in SG_SAMPLES_LIST")
const TAG = envstr("SG_TAG", string(Dates.today()))
const RESULTFOLDER = envstr("SG_RESULTFOLDER", "fig23-task1-$TAG")
swarmdir(cond) = joinpath(ROOT, JOINT ? "swarm-$RESULTFOLDER-joint-$cond" : "swarm-$RESULTFOLDER-$cond")

const MAXTIME = envfloat("SG_MAXTIME", 43200.0)
const SAMPLESTEPS = envint("SG_SAMPLESTEPS", 10^12)
const STRIDE = envint("SG_SAMPLE_STRIDE", 1000)
const NCHAINS = envint("SG_NCHAINS", 16)
const PROPCV_RATE = envfloat("SG_PROPCV_RATE", 0.05)
const PROPCV_NOISE = envfloat("SG_PROPCV_NOISE", 0.001)
const PROPCV_TOP = envfloat("SG_PROPCV_TOP", PROPCV_RATE)
const WRITESAMPLES = envbool("SG_WRITESAMPLES", true)
const TIE_TRACE_BLOCKS = envbool("SG_TIE_TRACE_BLOCKS", true)
const NHYPER = 2

# ------------------------------------------------------------------------------------------
# models
# ------------------------------------------------------------------------------------------
const MODELS = let
    if JOINT
        explicit = haskey(ENV, "SG_MODELS") && !isempty(strip(ENV["SG_MODELS"]))
        ms = model_list(; topologies=[t for t in ALL_TOPOLOGIES if !haskey(HIDDEN_TOPOLOGIES, t)])
        hid = [m.name for m in ms if m.hidden]
        isempty(hid) || error("""
            SG_FIT_MODE=joint: $(join(hid, ", ")) $(length(hid) == 1 ? "has" : "have") a hidden unit. There is no
            shared-parameter (joint) path for coupled models in StochasticGene; fit hidden-unit models with
            SG_FIT_MODE=separate. $(explicit ? "Remove them from SG_MODELS." : "Remove the hidden topologies from SG_TOPOLOGIES.")""")
        ms
    else
        model_list()
    end
end
isempty(MODELS) && error("no models selected")

# ------------------------------------------------------------------------------------------
# data
# ------------------------------------------------------------------------------------------
const NTRACES = Dict((s, c) => ntraces_in(trace_datapath(s), c) for s in SAMPLES for c in CONDITIONS)
for ((s, c), n) in NTRACES
    n > 0 || error("no '*$c*' trace files for $s in $(trace_datapath(s)) (resolved: $(resolve_data(trace_datapath(s))))")
end

const TRACE_SPECS = [(unit=1, interval=INTERVAL, start=1.0, t_end=-1.0, zeromedian=true)]

# ------------------------------------------------------------------------------------------
# separate fits (script 12 path)
# ------------------------------------------------------------------------------------------
"""
Tie groups of the whole classic hierarchical vector. The block-level ties of fitted_and_ties(m); with
SG_TIE_TRACE_BLOCKS each group also lists its tied members (all but the first) in every trace block.
"""
function hierarchical_ties(m, ntr)
    _, ties, _ = fitted_and_ties(m)
    TIE_TRACE_BLOCKS || return ties
    L = layout(m)
    return Tuple([vcat(g, [(NHYPER + t - 1) * L.nall + j for t in 1:ntr for j in g[2:end]]) for g in ties])
end

"""
Per-parameter proposal CVs for hidden-unit (coupled) runs, exactly as script 12's proposal_vector:
fitted block-1 parameters, then the hyper copies of the per-trace parameters, then one copy per trace.
"""
function hidden_proposal_vector(m, ntr)
    L = layout(m)
    fitted, _, individual = fitted_and_ties(m)
    first = [i in L.noise ? PROPCV_NOISE : PROPCV_RATE for i in sort(union(fitted, individual))]
    return vcat(first, fill(PROPCV_NOISE, length(individual) * (1 + ntr)))
end

function run_row_separate(m, sample, cond)
    pm, pcv = trace_priors(m, sample, cond)
    fitted, _, individual = fitted_and_ties(m)
    ntr = NTRACES[(sample, cond)]
    row = (
        root=ROOT,
        key="$(sample)-tr-$(m.name)-$(cond)",
        datatype="trace",
        datapath=trace_datapath(sample),
        datacond=cond,
        datacol=3,
        zeromedian=true,
        trace_specs=TRACE_SPECS,
        gene="MYC", cell="HBEC", nalleles=1, ejectnumber=1,
        probfn=prob_Gaussian,
        G=m.G, R=m.R, S=m.S, insertstep=m.insertstep, transitions=m.transitions,
        fittedparam=fitted,
        fixedeffects=hierarchical_ties(m, ntr),
        hierarchical=(NHYPER, individual, tuple()),
        priormean=pm, priorcv=pcv,
        noisepriors=NOISE_PRIORS[(sample, cond)],
        decayrate=-1.0,
        elongationtime=m.R * RSHIFT_MINUTES,
        method=(Tsit5(), true),
        resultfolder=RESULTFOLDER,
        ratetype="median",
        nchains=NCHAINS, samplesteps=SAMPLESTEPS, sample_stride=STRIDE, warmupsteps=0,
        maxtime=MAXTIME, temp=1.0, burst=false, writesamples=WRITESAMPLES,
        propcv=PROPCV_RATE, propcv_rate=PROPCV_RATE, propcv_noise=PROPCV_NOISE,
    )
    m.hidden || return row
    return merge(row, (
        datatype="tracejoint", datacond=[cond],
        G=(m.G, 2), R=(m.R, 0), S=(m.S, 0), insertstep=(m.insertstep, 1),
        transitions=(m.transitions, GIOR_REGIME), coupling=hidden_coupling(m),
        noisepriors=(NOISE_PRIORS[(sample, cond)], Float64[]),
        probfn=(prob_Gaussian, prob_Gaussian),
        propcv=hidden_proposal_vector(m, ntr), propcv_rate=0.0, propcv_noise=0.0,
    ))
end

# ------------------------------------------------------------------------------------------
# joint fits (script 14 path)
# ------------------------------------------------------------------------------------------
function rate_families(m)
    nt = length(m.transitions); n = nrates(m)
    Dict{Any,Vector{Int}}(
        :G => collect(1:nt),
        :initiation => [nt + 1],
        :R => collect(nt+2:nt+1+m.R),              # Rshift_1..Rshift_{R-1}, Eject
        :decay => [n],
        :noise_mean => [n + 1, n + 3],
        :noise_sd => [n + 2, n + 4],
    )
end
parameter_scope(m) = Dict{Any,Symbol}(:G => :top, :initiation => :top, :R => :top, :decay => :top,
                                      :noise_mean => :individual, :noise_sd => :group)

# The shared path has one base prior block, seeded from the first sample (script 14: 3Prime); each
# sample starts from its own noise priors through initial_rates.
function joint_priors(m, cond)
    nt = length(m.transitions)
    mean = vcat(fill(PRIOR_G, nt), PRIOR_INITIATE, fill(1 / RSHIFT_MINUTES, m.R - 1), EJECT_RATE,
                DECAY_PLACEHOLDER, NOISE_PRIORS[(SAMPLES[1], cond)])
    cv = vcat(fill(PRIORCV_G, nt), PRIORCV_INITIATE, fill(PRIORCV_R, m.R - 1), PRIORCV_EJECT, 0.1, fill(NOISE_PRIOR_CV, 4))
    return mean, cv
end
function joint_initial_rates(m, cond)
    n = nrates(m); base = joint_priors(m, cond)[1]
    d = Dict{Any,Vector{Float64}}()
    for s in SAMPLES
        v = copy(base); v[n+1:n+4] = NOISE_PRIORS[(s, cond)]
        d[Symbol(s)] = v; d[Symbol("$(s)_$(cond)")] = v
    end
    d
end
function joint_fitted_and_ties(m)
    nt = length(m.transitions); n = nrates(m)
    rshift = collect(nt+2:nt+m.R)
    kinetic = vcat(1:nt, nt + 1, TIE_RSHIFT ? rshift[1:1] : rshift, nt + 1 + m.R)
    ties = TIE_RSHIFT && length(rshift) > 1 ? (rshift,) : tuple()
    return sort(vcat(kinetic, n+1:n+4)), ties
end
joint_hierarchy(m) = HierarchySpec(
    HierarchyNode(:top, children=[
        HierarchyNode(:group, key=:sample, levels=Symbol.(SAMPLES),
            children=[HierarchyNode(:individual, key=:trace_id)])]);
    parameter_scope=parameter_scope(m))
joint_datasets(cond) = [DatasetSpec(Symbol("$(s)_$(cond)"), "trace", trace_datapath(s), cond;
                                    metadata=(sample=Symbol(s), dataset=Symbol("$(s)_$(cond)")),
                                    trace_specs=TRACE_SPECS) for s in SAMPLES]
joint_shared_parameters(m, cond) = (kind=:shared, levels=joint_hierarchy(m), datasets=joint_datasets(cond),
                                    transition_families=[:G, :initiation, :R, :decay],
                                    emission_families=[:noise_mean, :noise_sd],
                                    rate_families=rate_families(m), initial_rates=joint_initial_rates(m, cond))
const PROPCV_LEVELS = Dict{Any,Float64}(:top => PROPCV_TOP, :group => PROPCV_NOISE, :individual => PROPCV_NOISE)

function run_row_joint(m, cond)
    pm, pcv = joint_priors(m, cond)
    fitted, ties = joint_fitted_and_ties(m)
    (
        root=ROOT, key="$(join(SAMPLES, "-"))-trs-$(m.name)-$(cond)",
        datatype="trace", datapath="", datacond=cond, datacol=3, zeromedian=true,
        gene="MYC", cell="HBEC", nalleles=1, ejectnumber=1, probfn=prob_Gaussian,
        G=m.G, R=m.R, S=m.S, insertstep=m.insertstep, transitions=m.transitions,
        fittedparam=fitted, fixedeffects=ties, hierarchical=tuple(),
        shared_parameters=joint_shared_parameters(m, cond),
        priormean=pm, priorcv=pcv, noisepriors=NOISE_PRIORS[(SAMPLES[1], cond)],
        decayrate=-1.0, elongationtime=m.R * RSHIFT_MINUTES, trace_specs=TRACE_SPECS,
        method=Tsit5(), resultfolder=RESULTFOLDER, ratetype="median",
        nchains=NCHAINS, samplesteps=SAMPLESTEPS, sample_stride=STRIDE, warmupsteps=0,
        maxtime=MAXTIME, temp=1.0, burst=false, writesamples=WRITESAMPLES,
        propcv=0.0, propcv_rate=PROPCV_TOP, propcv_noise=PROPCV_NOISE,
        propcv_levels=PROPCV_LEVELS, proposal_cv_levels=PROPCV_LEVELS,
    )
end

# ------------------------------------------------------------------------------------------
# stage
# ------------------------------------------------------------------------------------------
const RUNS = Dict(c => (JOINT ? [run_row_joint(m, c) for m in MODELS] :
                                [run_row_separate(m, s, c) for s in SAMPLES for m in MODELS]) for c in CONDITIONS)
const SPECDIR = joinpath(ROOT, "results", RESULTFOLDER)

let keys = [r.key for c in CONDITIONS for r in RUNS[c]]
    allunique(keys) || error("duplicate keys")
    existing = [k for k in keys if isfile(joinpath(SPECDIR, "rates_$k.txt"))]
    isempty(existing) || error("""
        $(SPECDIR) already has rates files for $(length(existing)) of the keys being staged
        (e.g. $(first(existing))). Refusing to overwrite finished fits: use a new SG_RESULTFOLDER / SG_TAG,
        or restrict SG_MODELS / SG_CONDITIONS.""")
end

println("mode              : ", JOINT ? "JOINT ($(join(SAMPLES, " + ")) together, all kinetic rates shared)" :
                                      "separate (each sample and condition its own fit, nothing shared)")
println("conditions        : ", join(CONDITIONS, ", "))
println("traces            :")
for c in CONDITIONS, s in SAMPLES
    println("    ", rpad("$s $c", 16), lpad(NTRACES[(s, c)], 5), "   ", trace_datapath(s), "  -> ", resolve_data(trace_datapath(s)))
end
println("noise             : means (offsets ", NOISE_INDIVIDUAL, ") per trace, SDs (offsets ", NOISE_SHARED, ") per sample")
println("priors            : G $PRIOR_G (CV $PRIORCV_G), Initiate $PRIOR_INITIATE (CV $PRIORCV_INITIATE), ",
        "Rshift 1/$RSHIFT_MINUTES min (CV $PRIORCV_R, $(TIE_RSHIFT ? "all tied" : "each free")), Eject $EJECT_RATE (CV $PRIORCV_EJECT), ",
        "hidden k_f/k_b $PRIOR_G (CV $PRIORCV_G), gamma $GIOR_GAMMA (CV $GIOR_GAMMA_CV)")
JOINT || println("Rshift ties       : ", TIE_TRACE_BLOCKS ? "population block AND every trace block (SG_TIE_TRACE_BLOCKS=true)" :
                                                        "population block only (as script 12)")
println("run length        : maxtime $MAXTIME s, samplesteps $SAMPLESTEPS (not limiting), stride $STRIDE, nchains $NCHAINS")
println("models            : ", length(MODELS), " per ", JOINT ? "condition" : "sample and condition")
for m in MODELS
    if JOINT
        fitted, ties = joint_fitted_and_ties(m)
        println("  ", rpad(m.name, 14), " nrates=", nrates(m), " fitted=", fitted, " ties=", ties)
    else
        fitted, ties, individual = fitted_and_ties(m)
        L = layout(m)
        println("  ", rpad(m.name, 14), " block=", L.nall, " fitted=", fitted, " ties=", ties, " per-trace=", individual,
                m.hidden ? " hidden targets=$(join(m.targets, "+")) (rate $(m.target_rates)) gamma=$(L.gamma)" : "")
    end
end

isdefined(StochasticGene, :stage_write_run_specs) || error("needs StochasticGene.stage_write_run_specs")
const CHECK_FIELDS = (:fittedparam, :fixedeffects, :hierarchical, :priormean, :priorcv, :G, :R, :S, :insertstep,
                      :transitions, :noisepriors, :datapath, :datacond, :maxtime, :samplesteps, :propcv)
submits = String[]
for c in CONDITIONS
    runs = RUNS[c]
    sd = swarmdir(c)
    StochasticGene.stage_write_run_specs(
        Any[r for r in runs];
        resultfolder=RESULTFOLDER, root=ROOT, filedir=sd,
        juliafile="fitscript", swarmfile="fit", commandfile="fit.commands",
        nchains=NCHAINS, nthreads=1, project=PROJECT,
    )
    for r in runs
        spec = StochasticGene.read_run_spec(joinpath(SPECDIR, "info_$(r.key).toml"))
        for f in CHECK_FIELDS
            hasproperty(r, f) || continue
            haskey(spec, f) || error("$(r.key): $f absent after staging")
            spec[f] == getproperty(r, f) || error("$(r.key): $f changed during staging")
        end
        if JOINT
            m = model_spec(split(r.key, "-trs-")[2][1:end-length(c)-1])
            sp = spec[:shared_parameters]
            sp.rate_families == rate_families(m) || error("$(r.key): rate_families changed")
            sp.levels.parameter_scope == parameter_scope(m) || error("$(r.key): parameter_scope changed")
        end
    end
    guard_swarm!(sd)
    write(joinpath(sd, "expected_commands.txt"), string(length(runs)), "\n")
    wall = ceil(Int, MAXTIME / 3600) + 3
    push!(submits, "cd $sd && swarm -f fit.swarm -g $(JOINT ? 48 : 32) -t $(NCHAINS + 2) --time $(lpad(wall, 2, '0')):00:00 --module julialang --logdir logs   # $c, $(length(runs)) runs")
end
println("spec check        : all ", sum(length(RUNS[c]) for c in CONDITIONS), " specs round-tripped ok")
println("results           : ", SPECDIR)
println("submit (one swarm per condition):")
foreach(s -> println("  ", s), submits)
println("next              : SG_FROM=$RESULTFOLDER julia --project=\$SG_PROJECT 21_stage_task2a_ownfrozen.jl")
println("                    SG_FROM=$RESULTFOLDER SG_REF_MODEL=<chosen model> julia --project=\$SG_PROJECT 22_stage_task2b_reffrozen.jl")
