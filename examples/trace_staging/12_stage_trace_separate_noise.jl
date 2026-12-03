# Stage A: separate (unshared) trace fits for 3Prime and 5Prime, per-trace noise means.
#
# Each sample is its own fit: nothing is shared between 3Prime and 5Prime. Within one sample:
#
#   hierarchy   classic hierarchical=(2, individual, ()) : population block + per-trace blocks
#   noise       offsets 1, 3 (background mean, reporter mean)  -> fitted PER TRACE
#               offsets 2, 4 (background SD, reporter SD)      -> fitted once per sample
#   kinetics    one value per sample (shared by all traces of that sample)
#   ties        all Rshift rates equal (Rshift_1 fitted, the others tied to it);
#               Eject separate; all splice rates equal.
#               SG_TIE_RSHIFT=false fits every Rshift rate separately (folder gets "-freeR")
#   decay       not fitted
#
# Priors (rates per minute):
#   G transitions  0.01, CV 1.0            Initiate 0.2, CV 0.25
#   Rshift         1/SG_RSHIFT_MINUTES (default 1/2.5 min), CV 0.25
#   Eject          SG_EJECT_RATE (default 1.0 /min), CV 0.25
#   splice         0.05, CV 0.2            noise: per-sample priors from stage 05, CV 0.1
#
# Models (name = G R S insertstep topology): every base in SG_BASES x every topology in
# SG_TOPOLOGIES, i.e. by default 9 bases x 3 = 27 models per sample:
#   bases       3301 3302 3303 3401 3402 3403 3404 3331 3441
#   topologies  none = linear 1<->2<->3
#               cyc  = linear plus 3<->1 (fully reversible)
#               kp   = 1<->2, 2->3, 3->1 (kinetic proofreading)
#               gior = double-regime model (G=2 bases only, e.g. 2301gior): the promoter (unit 1,
#                      G=2, the R/S/insertstep of the base) plus a HIDDEN 2-state regime unit
#                      (unit 2, G=2, R=0, rates k_f, k_b). While the regime is in its high state,
#                      R12 of the promoter (OFF->ON) is multiplied by (1 + gamma), gamma > 0.
#                      Fitted as a coupled trace model (datatype tracejoint, only unit 1 observed);
#                      k_f, k_b get the G-rate prior, gamma SG_GIOR_GAMMA=0.1 (CV SG_GIOR_GAMMA_CV=10).
#   e.g. regular 2-state + hidden-unit versions:
#        SG_BASES=2301,2302,2303,2401,2403,2404 SG_TOPOLOGIES=none,gior
# SG_MODELS (full names, e.g. 3301kp,3441cyc) overrides the bases x topologies list.
# Splicing is staged only with insertstep 1: with insertstep > 1, fit() resets S (reset_S) and
# the splice rates never enter the likelihood. The script checks every model and refuses
# dead splice rates.
#
# Run length: SG_MAXTIME (default 43200 s = 12 h) is the stop condition; SG_SAMPLESTEPS
# (default 10^12) is never reached.
#
# Then run 13_continue_trace_fixnoise.jl on the result folder to freeze the noise and fit only
# the kinetic rates.
#
# Environment (defaults):
#   SG_ROOT, SG_PROJECT=/data/$USER/sg201, SG_CONDITION=enhancer, SG_SAMPLES_LIST=3Prime,5Prime
#   SG_DATA_3PRIME=traces/3Prime, SG_DATA_5PRIME=traces/5Prime
#   SG_BASES=3301,3302,3303,3401,3402,3403,3404,3331,3441  SG_TOPOLOGIES=none,cyc,kp
#   SG_MODELS (overrides bases x topologies), SG_TAG=<date>, SG_RESULTFOLDER=trace-separate-<condition>-noise-<tag>,
#   SG_SWARMDIR=swarm-<resultfolder>
#   SG_MAXTIME=43200 SG_SAMPLESTEPS=10^12 SG_SAMPLE_STRIDE=1000 SG_NCHAINS=16
#   SG_PROPCV_RATE=0.05 SG_PROPCV_NOISE=0.001 SG_WRITESAMPLES=true
#   SG_RSHIFT_MINUTES=2.5 SG_PRIORCV_R=0.25 SG_EJECT_RATE=1.0 SG_PRIORCV_EJECT=0.25
#   SG_PRIOR_G=0.01 SG_PRIORCV_G=1.0 SG_PRIOR_INITIATE=0.2 SG_PRIORCV_INITIATE=0.25
#   SG_SPLICE_PRIOR=0.05 SG_PRIORCV_SPLICE=0.2 SG_NOISE_INDIVIDUAL=1,3 SG_NOISE_SHARED=2,4
#   SG_TIE_RSHIFT=true

using StochasticGene
using Dates

envstr(v, d) = get(ENV, v, d)
envint(v, d) = parse(Int, get(ENV, v, string(d)))
envfloat(v, d) = parse(Float64, get(ENV, v, string(d)))
envbool(v, d) = lowercase(get(ENV, v, string(d))) in ("1", "true", "yes", "on")
csvlist(v, d) = [String(strip(s)) for s in split(get(ENV, v, d), ',') if !isempty(strip(s))]

const USER = get(ENV, "USER", "unknown")
const ROOT = abspath(envstr("SG_ROOT", "/data/Larsonlab/Nadya/StochasticGene"))
const PROJECT = envstr("SG_PROJECT", "/data/$USER/sg201")
const CONDITION = envstr("SG_CONDITION", "enhancer")
CONDITION in ("gene", "enhancer") || error("SG_CONDITION must be gene or enhancer")
const SAMPLES = csvlist("SG_SAMPLES_LIST", "3Prime,5Prime")
const TAG = envstr("SG_TAG", string(Dates.today()))
const TIE_RSHIFT = envbool("SG_TIE_RSHIFT", true)
const RSHIFT_SUFFIX = TIE_RSHIFT ? "" : "-freeR"
const RESULTFOLDER = envstr("SG_RESULTFOLDER", "trace-separate-$CONDITION-noise-$TAG$RSHIFT_SUFFIX")
const SWARMDIR = joinpath(ROOT, envstr("SG_SWARMDIR", "swarm-" * RESULTFOLDER))

const MAXTIME = envfloat("SG_MAXTIME", 43200.0)
const SAMPLESTEPS = envint("SG_SAMPLESTEPS", 10^12)
const STRIDE = envint("SG_SAMPLE_STRIDE", 1000)
const NCHAINS = envint("SG_NCHAINS", 16)
const PROPCV_RATE = envfloat("SG_PROPCV_RATE", 0.05)
const PROPCV_NOISE = envfloat("SG_PROPCV_NOISE", 0.001)
const WRITESAMPLES = envbool("SG_WRITESAMPLES", true)
const INTERVAL = 1.6666666666666667

const PRIOR_G = envfloat("SG_PRIOR_G", 0.01)
const PRIORCV_G = envfloat("SG_PRIORCV_G", 1.0)
const PRIOR_INITIATE = envfloat("SG_PRIOR_INITIATE", 0.2)
const PRIORCV_INITIATE = envfloat("SG_PRIORCV_INITIATE", 0.25)
const RSHIFT_MINUTES = envfloat("SG_RSHIFT_MINUTES", 2.5)
const PRIORCV_R = envfloat("SG_PRIORCV_R", 0.25)
const EJECT_RATE = envfloat("SG_EJECT_RATE", 1.0)
const PRIORCV_EJECT = envfloat("SG_PRIORCV_EJECT", 0.25)
const SPLICE_PRIOR = envfloat("SG_SPLICE_PRIOR", 0.05)
const PRIORCV_SPLICE = envfloat("SG_PRIORCV_SPLICE", 0.2)
const DECAY_PLACEHOLDER = 0.03165055618995184
const GIOR_GAMMA = envfloat("SG_GIOR_GAMMA", 0.1)
const GIOR_GAMMA_CV = envfloat("SG_GIOR_GAMMA_CV", 10.0)
const GIOR_COUPLING = ((1, 2), [(2, 2, 1, 1)], [:activate])   # unit 2 state 2 -> unit 1 transition 1 (R12)
const GIOR_REGIME = ([1, 2], [2, 1])                         # k_f (low->high), k_b (high->low)

# Noise offsets past the last rate: 1 background mean, 2 background SD, 3 reporter mean, 4 reporter SD
const NOISE_INDIVIDUAL = parse.(Int, csvlist("SG_NOISE_INDIVIDUAL", "1,3"))
const NOISE_SHARED = parse.(Int, csvlist("SG_NOISE_SHARED", "2,4"))
isempty(intersect(NOISE_INDIVIDUAL, NOISE_SHARED)) || error("a noise offset cannot be both per-trace and shared")
all(in(1:4), vcat(NOISE_INDIVIDUAL, NOISE_SHARED)) || error("noise offsets must be in 1:4")

# Per-sample noise priors (stage 05 values)
const NOISE_PRIORS = Dict(
    ("3Prime", "gene") => [-0.018007, 0.214861, 1.256466, 0.405046],
    ("5Prime", "gene") => [-0.004966, 0.118037, 0.607264, 0.223634],
    ("3Prime", "enhancer") => [-0.015733, 0.088230, 0.532594, 0.198461],
    ("5Prime", "enhancer") => [-0.011295, 0.053569, 0.322406, 0.124341],
)
datapath(sample) = envstr("SG_DATA_" * uppercase(sample), "traces/$sample")

const TRANSITIONS = Dict(
    (2, "none") => ([1, 2], [2, 1]),
    (3, "none") => ([1, 2], [2, 1], [2, 3], [3, 2]),
    (3, "cyc") => ([1, 2], [2, 1], [2, 3], [3, 2], [1, 3], [3, 1]),
    (3, "kp") => ([1, 2], [2, 1], [2, 3], [3, 1]),
)

function model_spec(name)
    m = match(r"^(\d)(\d)(\d)(\d)([a-z]*)$", name)
    m === nothing && error("model name must be GRSI<topology>, got $name")
    G, R, S, I = parse.(Int, m.captures[1:4])
    topo = isempty(m.captures[5]) ? "none" : m.captures[5]
    gior = topo == "gior"
    gior && G != 2 && error("$name: gior models use a 2-state promoter (G=2)")
    tkey = gior ? (2, "none") : (G, topo)
    haskey(TRANSITIONS, tkey) || error("$name: no transitions for G=$G topology=$topo")
    1 <= I <= R || error("$name: insertstep must be in 1:R")
    return (name="$(G)$(R)$(S)$(I)$(topo)", G=G, R=R, S=S, insertstep=I, transitions=TRANSITIONS[tkey], gior=gior)
end

const BASES = csvlist("SG_BASES", "3301,3302,3303,3401,3402,3403,3404,3331,3441")
const TOPOLOGIES = csvlist("SG_TOPOLOGIES", "none,cyc,kp")
const MODELS = [model_spec(n) for n in (haskey(ENV, "SG_MODELS") ? csvlist("SG_MODELS", "") :
                                         [b * t for b in BASES for t in TOPOLOGIES])]
isempty(MODELS) && error("no models selected")
length(unique(m.name for m in MODELS)) == length(MODELS) || error("duplicate models")

nrates(m) = num_rates(m.transitions, m.R, m.S, m.insertstep)
nsplice(m) = m.S == 0 ? 0 : min(m.S, m.R - m.insertstep + 1)

# Rate positions (G | Initiate | Rshift_1..Rshift_{R-1} | Eject | splice | Decay | noise 1-4)
# gior adds, after the promoter's noise: k_f, k_b, Eject, Decay of the hidden regime unit, then gamma.
function layout(m)
    nt = length(m.transitions); n = nrates(m)
    (G=collect(1:nt), initiate=nt + 1, rshift=collect(nt+2:nt+m.R), eject=nt + 1 + m.R,
     splice=collect(nt+2+m.R:nt+1+m.R+nsplice(m)), decay=n, noise=collect(n+1:n+4), n=n,
     regime=m.gior ? collect(n+5:n+8) : Int[], gamma=m.gior ? n + 9 : 0,
     nall=m.gior ? n + 9 : n + 4)
end

# Refuse splice rates that would never enter the likelihood (the reset_S / builder mismatch).
function check_splice_live(m)
    m.S == 0 && return
    S_eff = StochasticGene.reset_S(m.S, m.R, m.insertstep)
    idx = StochasticGene.set_indices(length(m.transitions), m.R, S_eff, m.insertstep)
    elements, _ = StochasticGene.set_elements_TGRS(m.transitions, m.G, m.R, S_eff, m.insertstep, idx, "")
    used = Set(e.index for e in elements)
    dead = [i for i in layout(m).splice if !(i in used)]
    isempty(dead) || error("""
        $(m.name): splice rate(s) $dead never enter the likelihood (fit() resets S to $S_eff and
        the matrix builder only splices at steps insertstep..S). Use insertstep 1 for splicing.""")
end

function priors(m, sample)
    L = layout(m)
    mean = zeros(L.nall); cv = zeros(L.nall)
    mean[L.G] .= PRIOR_G; cv[L.G] .= PRIORCV_G
    mean[L.initiate] = PRIOR_INITIATE; cv[L.initiate] = PRIORCV_INITIATE
    mean[L.rshift] .= 1 / RSHIFT_MINUTES; cv[L.rshift] .= PRIORCV_R
    mean[L.eject] = EJECT_RATE; cv[L.eject] = PRIORCV_EJECT
    mean[L.splice] .= SPLICE_PRIOR; cv[L.splice] .= PRIORCV_SPLICE
    mean[L.decay] = DECAY_PLACEHOLDER; cv[L.decay] = 0.1
    mean[L.noise] = NOISE_PRIORS[(sample, CONDITION)]; cv[L.noise] .= 0.1
    if m.gior
        mean[L.regime] = [PRIOR_G, PRIOR_G, 1.0, DECAY_PLACEHOLDER]   # Eject/Decay of R=0 unit: unused
        cv[L.regime] = [PRIORCV_G, PRIORCV_G, 0.1, 0.1]
        mean[L.gamma] = GIOR_GAMMA; cv[L.gamma] = GIOR_GAMMA_CV
    end
    # Second hyperparameter block (population spread of the per-trace parameters), the
    # StochasticGene default values: 1.0 for rates, 0.1 for noise. Only the entries of the
    # per-trace parameters are fitted; their prior CV is 1.0 (weak).
    hyper = vcat(fill(1.0, L.n), fill(0.1, 4), fill(1.0, L.nall - L.n - 4))
    return vcat(mean, hyper), vcat(cv, fill(1.0, L.nall))
end

function fitted_and_ties(m)
    L = layout(m)
    ties = Vector{Int}[]
    TIE_RSHIFT && length(L.rshift) > 1 && push!(ties, L.rshift)   # all Rshift rates equal
    length(L.splice) > 1 && push!(ties, L.splice)          # all splice rates equal
    rshift_fit = TIE_RSHIFT ? (isempty(L.rshift) ? Int[] : [L.rshift[1]]) : L.rshift
    kinetic = vcat(L.G, L.initiate, rshift_fit, L.eject,
                   isempty(L.splice) ? Int[] : [L.splice[1]])
    individual = L.n .+ NOISE_INDIVIDUAL
    shared_noise = L.n .+ NOISE_SHARED
    regime = m.gior ? [L.regime[1], L.regime[2], L.gamma] : Int[]   # k_f, k_b, gamma
    fitted = sort(vcat(kinetic, shared_noise, individual, regime))
    return fitted, Tuple(ties), individual
end

# Per-parameter proposal CVs for coupled (gior) runs. StochasticGene's split CVs
# (propcv_rate / propcv_noise) do not recognise per-trace noise parameters of COUPLED
# hierarchical models (block size taken as 0), so every per-trace noise mean would get the rate
# CV and nothing is accepted. The vector follows the sampled-parameter order of the classic
# hierarchy: fitted block-1 parameters, then the hyper copies of the per-trace parameters, then
# one copy per trace.
function proposal_vector(m, sample)
    L = layout(m)
    fitted, _, individual = fitted_and_ties(m)
    first = [i in L.noise ? PROPCV_NOISE : PROPCV_RATE for i in sort(union(fitted, individual))]
    return vcat(first, fill(PROPCV_NOISE, length(individual) * (1 + NTRACES[sample])))
end

function resolve_data(path)
    for p in (path, joinpath(ROOT, path), joinpath(ROOT, "data", path))
        isdir(p) && return p
    end
    error("trace folder not found: $path (tried as-is, under $ROOT and $ROOT/data)")
end

const NTRACES = Dict(s => length(StochasticGene.read_tracefiles(resolve_data(datapath(s)), CONDITION, 1, -1, 3))
                     for s in SAMPLES)
for (s, n) in NTRACES
    n > 0 || error("no '*$CONDITION*' trace files found for $s in $(datapath(s))")
end

const TRACE_SPECS = [(unit=1, interval=INTERVAL, start=1.0, t_end=-1.0, zeromedian=true)]

function run_row(m, sample)
    pm, pcv = priors(m, sample)
    fitted, ties, individual = fitted_and_ties(m)
    row = (
        root=ROOT,
        key="$(sample)-tr-$(m.name)-$(CONDITION)",
        datatype="trace",
        datapath=datapath(sample),
        datacond=CONDITION,
        datacol=3,
        zeromedian=true,
        trace_specs=TRACE_SPECS,
        gene="MYC", cell="HBEC", nalleles=1, ejectnumber=1,
        probfn=prob_Gaussian,
        G=m.G, R=m.R, S=m.S, insertstep=m.insertstep, transitions=m.transitions,
        fittedparam=fitted,
        fixedeffects=ties,
        hierarchical=(2, individual, tuple()),
        priormean=pm, priorcv=pcv,
        noisepriors=NOISE_PRIORS[(sample, CONDITION)],
        decayrate=-1.0,
        elongationtime=m.R * RSHIFT_MINUTES,
        method=(Tsit5(), true),
        resultfolder=RESULTFOLDER,
        ratetype="median",
        nchains=NCHAINS, samplesteps=SAMPLESTEPS, sample_stride=STRIDE, warmupsteps=0,
        maxtime=MAXTIME, temp=1.0, burst=false, writesamples=WRITESAMPLES,
        propcv=PROPCV_RATE, propcv_rate=PROPCV_RATE, propcv_noise=PROPCV_NOISE,
    )
    m.gior || return row
    return merge(row, (
        datatype="tracejoint", datacond=[CONDITION],
        G=(2, 2), R=(m.R, 0), S=(m.S, 0), insertstep=(m.insertstep, 1),
        transitions=(m.transitions, GIOR_REGIME), coupling=GIOR_COUPLING,
        noisepriors=(NOISE_PRIORS[(sample, CONDITION)], Float64[]),
        probfn=(prob_Gaussian, prob_Gaussian),
        propcv=proposal_vector(m, sample), propcv_rate=0.0, propcv_noise=0.0,
    ))
end

foreach(check_splice_live, MODELS)
const RUNS = [run_row(m, s) for s in SAMPLES for m in MODELS]

println("condition         : ", CONDITION, " (each sample fitted separately, nothing shared)")
println("traces            : ", join(["$s=$(NTRACES[s]) ($(datapath(s)))" for s in SAMPLES], ", "))
println("noise per trace   : offsets ", NOISE_INDIVIDUAL, "   per sample: offsets ", NOISE_SHARED)
println("priors            : G $PRIOR_G (CV $PRIORCV_G), Initiate $PRIOR_INITIATE (CV $PRIORCV_INITIATE), ",
        "Rshift 1/$RSHIFT_MINUTES min (CV $PRIORCV_R, $(TIE_RSHIFT ? "all tied" : "each free")), Eject $EJECT_RATE (CV $PRIORCV_EJECT), ",
        "splice $SPLICE_PRIOR (CV $PRIORCV_SPLICE, all tied)")
println("run length        : maxtime $MAXTIME s, samplesteps $SAMPLESTEPS (not limiting), stride $STRIDE")
for m in MODELS
    fitted, ties, individual = fitted_and_ties(m)
    L = layout(m)
    println("  ", rpad(m.name, 9), " nrates=", L.n, " fitted=", fitted, " ties=", ties, " per-trace=", individual)
end

isdefined(StochasticGene, :stage_write_run_specs) || error("needs StochasticGene.stage_write_run_specs")
out = StochasticGene.stage_write_run_specs(
    Any[r for r in RUNS];
    resultfolder=RESULTFOLDER, root=ROOT, filedir=SWARMDIR,
    juliafile="fitscript", swarmfile="fit", commandfile="fit.commands",
    nchains=NCHAINS, nthreads=1, project=PROJECT,
)

specdir = joinpath(ROOT, "results", RESULTFOLDER)
for r in RUNS
    spec = StochasticGene.read_run_spec(joinpath(specdir, "info_$(r.key).toml"))
    for f in (:fittedparam, :fixedeffects, :hierarchical, :priormean, :priorcv, :G, :R, :S, :insertstep,
              :transitions, :noisepriors, :datapath, :maxtime, :samplesteps)
        haskey(spec, f) || error("$(r.key): $f absent after staging")
        spec[f] == getproperty(r, f) || error("$(r.key): $f changed during staging")
    end
end
println("spec check        : all ", length(RUNS), " specs round-tripped ok")

for f in ("fit.swarm", "fit.commands")
    p = joinpath(SWARMDIR, f); isfile(p) || continue
    lines = [startswith(l, "julia ") ? "JULIA_WORKER_TIMEOUT=600 JULIA_PKG_PRECOMPILE_AUTO=0 " * l : l for l in readlines(p)]
    write(p, join(lines, "\n") * "\n")
end
mkpath(joinpath(SWARMDIR, "logs"))
write(joinpath(SWARMDIR, "expected_commands.txt"), string(length(RUNS)), "\n")
wall = ceil(Int, MAXTIME / 3600) + 3
println("keys              : ", join(out.keys, ", "))
println("results           : ", specdir)
println("submit            : cd $SWARMDIR && swarm -f fit.swarm -g 32 -t $(NCHAINS + 2) --time $(lpad(wall, 2, '0')):00:00 --module julialang --logdir logs")
println("next              : SG_FROM=$RESULTFOLDER julia --project=\$SG_PROJECT scripts/13_continue_trace_fixnoise.jl")
