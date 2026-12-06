# fig23_common.jl -- shared definitions for the Figure 2 / Figure 3 trace and dwell-time scripts.
#
# Included (never run on its own) by the 2x/3x scripts in this folder. Nothing here stages or
# writes anything. Every prior value, noise prior, tie and hierarchy setting is copied from the
# working trace staging script 12_stage_trace_separate_noise.jl (and its gene wrapper); the only
# additions are the expanded model list (reporter configurations x topologies) and the hidden-unit
# targets of the hidden-unit models, which reuse the existing 2-state "gior" (Giorgetti-style)
# construction unchanged: a hidden 2-state regime unit whose high state multiplies the targeted
# rate(s) of the promoter by (1 + gamma), gamma > 0 (:activate).
#
# Model names: <G><R><S><insertstep><topology>, numbers exactly as passed to StochasticGene.
#   reporter configurations (R, S, insertstep), no splicing:
#       301 401 501 / 302 403 504 / 303 404 505
#   topologies
#       none        G=2: 1<->2               G=3: 1<->2<->3 (linear)
#       cyc         G=3: linear + 3<->1 (fully reversible cycle)
#       kp          G=3: 1<->2, 2->3, 3->1 (kinetic proofreading)
#       gior        G=2: hidden regime unit -> R12           (existing Giorgetti-style model)
#       hIni        G=2 or 3 linear: hidden regime unit -> Initiate
#       hR12Ini     G=2: hidden regime unit -> R12 and Initiate (one gamma per target)
#       hR12        G=3 linear: hidden regime unit -> R12
#       hR23        G=3 linear: hidden regime unit -> R23
#       hR12R23     G=3 linear: hidden regime unit -> R12 and R23   (one gamma per target)
#       hR12R23Ini  G=3 linear: hidden regime unit -> R12, R23 and Initiate
#   R12 / R23 are PROMOTER transitions (G state 1->2, 2->3), never Rshift.
#
# Trace rate layout of one block (classic hierarchical path, as script 12):
#   single unit:  G transitions | Initiate | Rshift_1..Rshift_{R-1} | Eject | Decay | noise 1-4
#   hidden-unit:  unit 1 (promoter, observed): the single-unit block above (rates + 4 noise)
#                 unit 2 (hidden regime, G=2, R=0): k_f, k_b, Eject(unused), Decay(unused)
#                 then one gamma per target
#   noise offsets: 1 background mean, 2 background SD, 3 reporter mean, 4 reporter SD

using StochasticGene
using Dates

# ------------------------------------------------------------------------------------------
# environment helpers (same as the staging scripts)
# ------------------------------------------------------------------------------------------
envstr(v, d) = get(ENV, v, d)
envint(v, d) = parse(Int, get(ENV, v, string(d)))
envfloat(v, d) = parse(Float64, get(ENV, v, string(d)))
envbool(v, d) = lowercase(get(ENV, v, string(d))) in ("1", "true", "yes", "on")
csvlist(v, d) = [String(strip(s)) for s in split(get(ENV, v, d), ',') if !isempty(strip(s))]

const FIG23_USER = get(ENV, "USER", "unknown")
const ROOT = abspath(envstr("SG_ROOT", "/data/Larsonlab/Nadya/StochasticGene"))
const PROJECT = envstr("SG_PROJECT", "/data/$FIG23_USER/sg201")

# frame interval: 100 s, in minutes (all rates are per minute)
const INTERVAL = 1.6666666666666667

# ------------------------------------------------------------------------------------------
# priors: identical to 12_stage_trace_separate_noise.jl (rates per minute)
# ------------------------------------------------------------------------------------------
const PRIOR_G = envfloat("SG_PRIOR_G", 0.01)
const PRIORCV_G = envfloat("SG_PRIORCV_G", 1.0)
const PRIOR_INITIATE = envfloat("SG_PRIOR_INITIATE", 0.2)
const PRIORCV_INITIATE = envfloat("SG_PRIORCV_INITIATE", 0.25)
const RSHIFT_MINUTES = envfloat("SG_RSHIFT_MINUTES", 2.5)
const PRIORCV_R = envfloat("SG_PRIORCV_R", 0.25)
const EJECT_RATE = envfloat("SG_EJECT_RATE", 1.0)
const PRIORCV_EJECT = envfloat("SG_PRIORCV_EJECT", 0.25)
const DECAY_PLACEHOLDER = 0.03165055618995184
const GIOR_GAMMA = envfloat("SG_GIOR_GAMMA", 0.1)
const GIOR_GAMMA_CV = envfloat("SG_GIOR_GAMMA_CV", 10.0)
const HIDDEN_EJECT_PLACEHOLDER = 1.0                         # unused rate of the R=0 regime unit
const GIOR_REGIME = ([1, 2], [2, 1])                         # k_f (low->high), k_b (high->low)

# Per-sample noise priors (stage-05 values, as in script 12)
const NOISE_PRIORS = Dict(
    ("3Prime", "gene") => [-0.018007, 0.214861, 1.256466, 0.405046],
    ("5Prime", "gene") => [-0.004966, 0.118037, 0.607264, 0.223634],
    ("3Prime", "enhancer") => [-0.015733, 0.088230, 0.532594, 0.198461],
    ("5Prime", "enhancer") => [-0.011295, 0.053569, 0.322406, 0.124341],
)
const NOISE_PRIOR_CV = 0.1
# noise offsets fitted per trace / once per sample (script 12 defaults)
const NOISE_INDIVIDUAL = parse.(Int, csvlist("SG_NOISE_INDIVIDUAL", "1,3"))
const NOISE_SHARED = parse.(Int, csvlist("SG_NOISE_SHARED", "2,4"))
isempty(intersect(NOISE_INDIVIDUAL, NOISE_SHARED)) || error("a noise offset cannot be both per-trace and shared")

# Initial fits tie all internal Rshift rates (fixed R, as in the tied-R scripts).
const TIE_RSHIFT = envbool("SG_TIE_RSHIFT", true)

# ------------------------------------------------------------------------------------------
# model set
# ------------------------------------------------------------------------------------------
# (R, S, insertstep) reporter configurations of the plan, no splicing
const CONFIGS = [(3, 0, 1), (4, 0, 1), (5, 0, 1),
                 (3, 0, 2), (4, 0, 3), (5, 0, 4),
                 (3, 0, 3), (4, 0, 4), (5, 0, 5)]
config_code(R, S, I) = "$(R)$(S)$(I)"

const TRANSITIONS = Dict(
    (2, "none") => ([1, 2], [2, 1]),
    (3, "none") => ([1, 2], [2, 1], [2, 3], [3, 2]),
    (3, "cyc") => ([1, 2], [2, 1], [2, 3], [3, 2], [1, 3], [3, 1]),
    (3, "kp") => ([1, 2], [2, 1], [2, 3], [3, 1]),
)

# Hidden-unit topologies: allowed promoter G (an integer or tuple), promoter transitions, targets.
# Target names resolve to rate indices of unit 1: R12 = transition [1,2], R23 = transition [2,3],
# Ini = Initiate (index ntransitions + 1).
const HIDDEN_TOPOLOGIES = Dict(
    "gior" => (G=2, base="none", targets=["R12"]),
    "hR12" => (G=3, base="none", targets=["R12"]),
    "hR23" => (G=3, base="none", targets=["R23"]),
    "hIni" => (G=(2, 3), base="none", targets=["Ini"]),
    "hR12Ini" => (G=2, base="none", targets=["R12", "Ini"]),
    "hR12R23" => (G=3, base="none", targets=["R12", "R23"]),
    "hR12R23Ini" => (G=3, base="none", targets=["R12", "R23", "Ini"]),
)

# Topologies per promoter G, in the order models are listed
const TOPOLOGIES_G2 = ["none", "gior", "hIni", "hR12Ini"]
const TOPOLOGIES_G3 = ["none", "cyc", "kp", "hR12", "hR23", "hIni", "hR12R23", "hR12R23Ini"]
const ALL_TOPOLOGIES = vcat(TOPOLOGIES_G2, TOPOLOGIES_G3)

function target_index(transitions, t::AbstractString)
    t == "Ini" && return length(transitions) + 1
    pair = t == "R12" ? [1, 2] : t == "R23" ? [2, 3] : error("unknown hidden target $t")
    i = findfirst(==(pair), collect(transitions))
    i === nothing && error("transition $pair not in $transitions")
    return i
end

"""
    model_spec(name)

Parse `<G><R><S><I><topology>` (e.g. `3403hR12R23`) into a NamedTuple with the promoter
`G, R, S, insertstep, transitions`, `topology`, `hidden::Bool`, and for hidden-unit models the
target names and unit-1 rate indices.
"""
function model_spec(name::AbstractString)
    m = match(r"^(\d)(\d)(\d)(\d)([A-Za-z0-9]+)$", name)
    m === nothing && error("model name must be <G><R><S><I><topology>, got $name")
    G, R, S, I = parse.(Int, m.captures[1:4])
    topo = String(m.captures[5])
    S == 0 || error("$name: splicing models are not part of this analysis")
    1 <= I <= R || error("$name: insertstep must be in 1:R")
    if haskey(HIDDEN_TOPOLOGIES, topo)
        h = HIDDEN_TOPOLOGIES[topo]
        allowed_G = h.G isa Integer ? (h.G,) : h.G
        G in allowed_G || error("$name: topology $topo needs G in $allowed_G")
        tr = TRANSITIONS[(G, h.base)]
        targets = copy(h.targets)
        return (name=String(name), G=G, R=R, S=S, insertstep=I, topology=topo, transitions=tr,
                hidden=true, targets=targets, target_rates=[target_index(tr, t) for t in targets])
    end
    haskey(TRANSITIONS, (G, topo)) || error("$name: no transitions for G=$G topology=$topo")
    return (name=String(name), G=G, R=R, S=S, insertstep=I, topology=topo, transitions=TRANSITIONS[(G, topo)],
            hidden=false, targets=String[], target_rates=Int[])
end

"""
    model_list(; configs=CONFIGS, topologies=ALL_TOPOLOGIES)

Every applicable model: for each configuration, the G=2 topologies then the G=3 topologies.
`SG_MODELS` (comma list of full names) overrides everything; `SG_CONFIGS` (e.g. 301,403) and
`SG_TOPOLOGIES` filter the default list.
"""
function model_list(; configs=CONFIGS, topologies=ALL_TOPOLOGIES)
    haskey(ENV, "SG_MODELS") && !isempty(strip(ENV["SG_MODELS"])) &&
        return [model_spec(n) for n in csvlist("SG_MODELS", "")]
    want_cfg = csvlist("SG_CONFIGS", join([config_code(c...) for c in configs], ','))
    want_top = csvlist("SG_TOPOLOGIES", join(topologies, ','))
    bad = setdiff(want_top, ALL_TOPOLOGIES)
    isempty(bad) || error("unknown topologies $(bad); known: $(join(ALL_TOPOLOGIES, ','))")
    out = []
    for c in configs
        code = config_code(c...)
        code in want_cfg || continue
        for t in TOPOLOGIES_G2
            t in want_top && push!(out, model_spec("2$code$t"))
        end
        for t in TOPOLOGIES_G3
            t in want_top && push!(out, model_spec("3$code$t"))
        end
    end
    isempty(out) && error("no models selected (SG_CONFIGS / SG_TOPOLOGIES)")
    length(unique(m.name for m in out)) == length(out) || error("duplicate models")
    return out
end

nrates(m) = num_rates(m.transitions, m.R, m.S, m.insertstep)

"""
    layout(m)

Parameter positions within one block of the trace rate vector (see the header).
"""
function layout(m)
    nt = length(m.transitions); n = nrates(m)
    ngamma = m.hidden ? length(m.target_rates) : 0
    (G=collect(1:nt), initiate=nt + 1, rshift=collect(nt+2:nt+m.R), eject=nt + 1 + m.R,
     decay=n, noise=collect(n+1:n+4), n=n,
     regime=m.hidden ? collect(n+5:n+8) : Int[],                     # k_f, k_b, Eject, Decay
     gamma=m.hidden ? collect(n+9:n+8+ngamma) : Int[],
     nall=m.hidden ? n + 8 + ngamma : n + 4)
end

"""
    trace_priors(m, sample, condition)

Prior mean and CV, both blocks of the classic hierarchical vector, exactly as script 12.
"""
function trace_priors(m, sample, condition)
    L = layout(m)
    mean = zeros(L.nall); cv = zeros(L.nall)
    mean[L.G] .= PRIOR_G; cv[L.G] .= PRIORCV_G
    mean[L.initiate] = PRIOR_INITIATE; cv[L.initiate] = PRIORCV_INITIATE
    mean[L.rshift] .= 1 / RSHIFT_MINUTES; cv[L.rshift] .= PRIORCV_R
    mean[L.eject] = EJECT_RATE; cv[L.eject] = PRIORCV_EJECT
    mean[L.decay] = DECAY_PLACEHOLDER; cv[L.decay] = 0.1
    mean[L.noise] = NOISE_PRIORS[(sample, condition)]; cv[L.noise] .= NOISE_PRIOR_CV
    if m.hidden
        mean[L.regime] = [PRIOR_G, PRIOR_G, HIDDEN_EJECT_PLACEHOLDER, DECAY_PLACEHOLDER]
        cv[L.regime] = [PRIORCV_G, PRIORCV_G, 0.1, 0.1]
        mean[L.gamma] .= GIOR_GAMMA; cv[L.gamma] .= GIOR_GAMMA_CV
    end
    hyper = vcat(fill(1.0, L.n), fill(0.1, 4), fill(1.0, L.nall - L.n - 4))
    return vcat(mean, hyper), vcat(cv, fill(1.0, L.nall))
end

"""
    fitted_and_ties(m)

Initial (Task 1) fit: fitted indices, ties and per-trace parameters of one block, as script 12
(G, Initiate, Rshift_1 with the other Rshift tied to it, Eject, noise; hidden: k_f, k_b, gammas).
"""
function fitted_and_ties(m)
    L = layout(m)
    ties = Vector{Int}[]
    TIE_RSHIFT && length(L.rshift) > 1 && push!(ties, L.rshift)
    rshift_fit = TIE_RSHIFT ? (isempty(L.rshift) ? Int[] : [L.rshift[1]]) : L.rshift
    kinetic = vcat(L.G, L.initiate, rshift_fit, L.eject)
    individual = L.n .+ NOISE_INDIVIDUAL
    shared_noise = L.n .+ NOISE_SHARED
    regime = m.hidden ? vcat(L.regime[1], L.regime[2], L.gamma) : Int[]
    fitted = sort(vcat(kinetic, shared_noise, individual, regime))
    return fitted, Tuple(ties), individual
end

"""
    refit_indices(m)

Second-round (Task 2A / 2B) fitted indices of one block: G transitions, Initiate and the hidden-
unit parameters (k_f, k_b, gammas). Noise, every Rshift rate and Eject are frozen.
"""
function refit_indices(m)
    L = layout(m)
    return sort(vcat(L.G, L.initiate, m.hidden ? vcat(L.regime[1], L.regime[2], L.gamma) : Int[]))
end

"Frozen parameters of one block in the second round: Rshift (all), Eject, noise 1-4."
function frozen_indices(m)
    L = layout(m)
    return sort(vcat(L.rshift, L.eject, L.noise))
end

"Coupling tuple of a hidden-unit trace model: unit 2 (hidden) state 2 -> each target rate of unit 1."
hidden_coupling(m) = ((1, 2), [(2, 2, 1, t) for t in m.target_rates], fill(:activate, length(m.target_rates)))

# ------------------------------------------------------------------------------------------
# data
# ------------------------------------------------------------------------------------------
"Resolve a data folder as fit() does: as-is, under ROOT, under ROOT/data."
function resolve_data(path)
    for p in (path, joinpath(ROOT, path), joinpath(ROOT, "data", path))
        ispath(p) && return p
    end
    error("data path not found: $path (tried as-is, under $ROOT and $ROOT/data)")
end

# Convergence: ALL of max Rhat < SG_RHAT_MAX [1.1], min ESS > SG_ESS_MIN [100], max |Geweke z| < SG_GEWEKE_MAX [3]
# (rows 9-11 of measures_<key>.txt, or the per-parameter rows 5-7). A missing / non-finite value fails its check.
const CONV_RHAT_MAX = envfloat("SG_RHAT_MAX", 1.1)
const CONV_ESS_MIN = envfloat("SG_ESS_MIN", 100.0)
const CONV_GEWEKE_MAX = envfloat("SG_GEWEKE_MAX", 3.0)

"""(converged, failed): converged only if Rhat, ESS and Geweke all pass; failed lists the checks that did not
(e.g. "Rhat;ESS"), empty when converged."""
function convergence_check(max_rhat, min_ess, max_geweke)
    failed = String[]
    (isfinite(max_rhat) && max_rhat < CONV_RHAT_MAX) || push!(failed, "Rhat")
    (isfinite(min_ess) && min_ess > CONV_ESS_MIN) || push!(failed, "ESS")
    (isfinite(max_geweke) && abs(max_geweke) < CONV_GEWEKE_MAX) || push!(failed, "Geweke")
    return isempty(failed), join(failed, ";")
end
const CONVERGENCE_RULE = "max Rhat < $(CONV_RHAT_MAX), min ESS > $(CONV_ESS_MIN), max |Geweke| < $(CONV_GEWEKE_MAX)"

"Trace folder of a sample: SG_DATA_3PRIME / SG_DATA_5PRIME (default traces/<sample>)."
trace_datapath(sample) = envstr("SG_DATA_" * uppercase(sample), "traces/$sample")

"Number of '*<condition>*' trace files of a folder, read exactly as the fits read them."
ntraces_in(path, condition) = length(StochasticGene.read_tracefiles(resolve_data(path), condition, 1, -1, 3))

"Swarm worker guard used by every earlier staging script."
function guard_swarm!(swarmdir)
    for f in ("fit.swarm", "fit.commands")
        p = joinpath(swarmdir, f); isfile(p) || continue
        lines = [startswith(l, "julia ") ? "JULIA_WORKER_TIMEOUT=600 JULIA_PKG_PRECOMPILE_AUTO=0 " * l : l for l in readlines(p)]
        write(p, join(lines, "\n") * "\n")
    end
    mkpath(joinpath(swarmdir, "logs"))
end
