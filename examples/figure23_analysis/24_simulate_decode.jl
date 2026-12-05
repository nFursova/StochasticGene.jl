# 24_simulate_decode.jl -- simulate every fitted trace model, decode the simulations with the same
# model, and compare with the decoded experimental traces (Figure 2/3, Task 3, steps 3-6 and 9).
#
#   julia --project=$SG_PROJECT -t 8 24_simulate_decode.jl RESULTFOLDER            run (all finished keys)
#   julia --project=$SG_PROJECT 24_simulate_decode.jl RESULTFOLDER --swarm          write a swarm file instead
#   then:  Rscript 25_fcs.R fcs_multitau_xcor_final.R <OUTDIR>/<key> 200 1e-7 1.6666666666666667
#          julia --project=$SG_PROJECT 26_collect_long_table.jl RESULTFOLDER
#
# RESULTFOLDER: absolute, or a name/path under $SG_ROOT or $SG_ROOT/results (as 05_postprocess.jl).
# Works on the result folder of any task (Task 1 initial fits, Task 2A / 2B refits): every key with
# an info_<key>.jld2 and a rates_<key>.txt is processed.
#
# For every key (one fitted model of one sample/condition):
#   1. The run spec (info_<key>.jld2) is passed to StochasticGene's own make_structures, so the
#      experimental traces are loaded exactly as the fit loaded them (datapath, datacond, datacol,
#      trace window, zeromedian), and the rate row SG_RATETYPE of rates_<key>.txt is split by the
#      package's own prepare_rates into the population kinetic rates and each trace's 4 noise
#      parameters (classic hierarchical: per-trace offsets from the trace blocks, shared offsets from
#      the population block). For Task 2A/2B these rows hold the frozen noise / Rshift / Eject values.
#   2. Counts check: number of traces and frames per trace, printed against the planned numbers
#      (SG_PLANNED_3PRIME=137, SG_PLANNED_5PRIME=145, SG_PLANNED_FRAMES=216) and recorded in
#      meta_<key>.toml and cells_<key>.csv (cell index -> trace file, nframes, median, ...).
#   3. Simulation (SG_NSIM repeats, deterministic seed per key and simulation): simulated cell i has
#      the length of experimental trace i and uses trace i's noise parameters. The hidden state
#      sequence is drawn from the exact frame-to-frame Markov chain of the fitted model (one-frame
#      transition matrix A = exp(Q * interval) and the stationary start p0 -- the same a, p0 the HMM
#      likelihood uses), and the intensity of each frame from the model's emission distribution of
#      that state. This is the fitted generative model itself, sampled exactly at the frame times
#      (equivalent in distribution to a Gillespie run read out every frame). Intensities are in the
#      fit's zero-median space (not median-shifted again).
#   4. Decoding of every simulated and experimental trace with the same model and the cell's own
#      noise: Viterbi path (as predictedtraces) -> decoded reporter count of the observed unit, and
#      forward-backward posterior P(reporters > 0). AUROC (score = posterior, truth = simulated
#      reporters > 0) per cell and pooled per simulation.
#   5. ON/OFF dwell times (ON = reporter count of the observed unit > 0; one frame resolution,
#      minutes) from the simulated truth, the decoded simulations and the decoded experimental traces:
#      every dwell with its cell and a censored flag (dwell touching the first or last frame); PDF,
#      CDF, survival over all dwells, censored included (SG_DWELL_INCLUDE_CENSORED=false: uncensored only), on a
#      one-frame grid out to the longest trace; per-cell ON fraction, mean reporter count, OFF-time CV
#      and number of dwells. Model theory: the ON/OFF dwell PDFs of 05_postprocess.jl's onoff step
#      (StochasticGene.write_ONOFFhistograms, continuous time, one bin per frame; hidden-unit models:
#      the same first-passage calculation on the coupled chain, see theory_continuous) with CDF and
#      survival derived from them, plus the exact frame-sampled dwell distribution of the model
#      (statistics pdf_sampled / cdf_sampled / survival_sampled), and the stationary ON fraction and
#      mean reporter count.
#
# Output (SG_OUTDIR, default <RESULTFOLDER>/simulations), one folder per key:
#   <key>/rows_<key>.csv.gz     long rows (schema below), without FCS
#   <key>/traces_<key>.csv.gz   sim, cell, frame, intensity, signal, reporters_true, reporters_decoded,
#                               posterior_on (sim 0 = experimental; signal = raw intensity for the FCS
#                               step, see signal below)
#   <key>/cells_<key>.csv       cell, trace_file, nframes, raw_median, ... (cell index map)
#   <key>/meta_<key>.toml       counts check, settings, rates used; written last (= key finished)
# Long-row schema (shared with 25_fcs.R and 26_collect_long_table.jl):
#   task, condition, sample, model, key, sim, cell, source, observable, statistic, x, value, censored
#   sim 0 = experimental and model_theory, 1..SG_NSIM simulations; cell 1-based trace index or "all";
#   source experimental | sim_truth | sim_decoded | model_theory
#   observable / statistic:
#     on, off      dwell (x = dwell index in the cell, value minutes, censored), pdf / cdf / survival
#                  (x = minutes; pdf = fraction of dwells in that one-frame bin), n_dwell, off_cv (off),
#                  model_theory also pdf_sampled / cdf_sampled / survival_sampled
#     binary       on_fraction, auroc (sim_decoded only)
#     reporter     mean_reporters
#     (25_fcs.R adds reporter / binary / signal with statistic G, and G_se for experimental)
#   Missing values are written NA, undefined numbers NaN.
#
# signal (raw-intensity scale, for the FCS of the intensity): the loader's zero-median transform is
#   y_i = (raw_i - median(raw_i)) / scale,  scale = max(1, max_j median(raw_j))   (StochasticGene
#   zero_median, over all traces of the sample). The fitted noise lives in y space, so simulated
#   intensities are y-space values; signal = y_sim * scale + median(raw_i) of the PAIRED experimental
#   trace i is the exact inverse of the fit's own transform. Experimental signal = the raw column
#   the fit read. The script checks that the loaded traces equal (raw - median)/scale before using it.
#
# Settings (environment variables, defaults in brackets):
#   SG_ROOT                project root                                [/data/Larsonlab/Nadya/StochasticGene]
#   SG_PROJECT             julia project for swarm lines               [/data/$USER/sg201]
#   SG_ONLY                comma list of key substrings to process     [all]
#   SG_KEYS                comma list of exact keys (used by swarm)    [all]
#   SG_NSIM                simulations per key                         [100]
#   SG_RATETYPE            rate row: ml, mean, median, last            [median]
#   SG_TASK                task label in the table                     [result folder name]
#   SG_OUTDIR              output folder                               [<RESULTFOLDER>/simulations]
#   SG_SEED                base seed (per key and sim seeds derive)    [20261204]
#   SG_DWELL_INCLUDE_CENSORED  censored dwells in pdf/cdf/survival     [true]
#   SG_PLANNED_3PRIME / SG_PLANNED_5PRIME / SG_PLANNED_FRAMES          [137 / 145 / 216]
#   SG_WRITE_TRACES        write traces_<key>.csv.gz (needed by FCS)   [true]
#   SG_GZIP                gzip the long files (needs gzip on PATH)    [true]
#   SG_OVERWRITE           redo keys that already have meta_<key>.toml [false]
#   SG_EXACT_A             one-frame matrix as exp(interval*Q), as 05  [true]
#   SG_DATAPATH_OVERRIDE   read the traces from here instead           [""]
#   SG_QUIET_LOAD          silence make_structures' printing           [true]
#   SG_STAGE_SWARM         same as --swarm                             [false]
#   swarm: SG_SWARM_THREADS [8], SG_SWARM_MEM (GB) [16], SG_SWARM_TIME [04:00:00],
#          SG_FCS_R (path to fcs_multitau_xcor_final.R: also run 25_fcs.R in each line) [""],
#          SG_FCS_BOOT [200], SG_FCS_EPS [1e-7]
#
# Joint keys (3Prime-5Prime-trs-<model>-<condition>, shared-parameter path): each sample is
# simulated with the shared kinetic block and its own per-trace noise columns, read from the rate
# file header (noiseparam_<p>_..._<dataset>_trace...), as 05_postprocess.jl projects them; the
# outputs of such a key are written once per sample, as key <key>-<sample>. Keys whose layout cannot
# be resolved are skipped with a printed reason.
#
# Threads: simulations of one key run in parallel (one per thread, BLAS on one thread each).

include(joinpath(@__DIR__, "fig23_common.jl"))
const SG = StochasticGene
const LA = SG.LinearAlgebra
const RND = SG.Random
const DST = SG.Distributions
const STATS = SG.Statistics

# ------------------------------------------------------------------------------------------
# settings
# ------------------------------------------------------------------------------------------
const SWARM = ("--swarm" in ARGS) || envbool("SG_STAGE_SWARM", false)
const POSARGS = filter(a -> !startswith(a, "--"), ARGS)
isempty(POSARGS) && error("usage: julia --project=\$SG_PROJECT -t 8 24_simulate_decode.jl RESULTFOLDER [--swarm]")
const NSIM = envint("SG_NSIM", 100)
NSIM >= 1 || error("SG_NSIM must be >= 1")
const RATETYPE = envstr("SG_RATETYPE", "median")
RATETYPE in ("ml", "mean", "median", "last") || error("SG_RATETYPE must be ml, mean, median or last")
const ONLY = csvlist("SG_ONLY", "")
const EXACT_KEYS = csvlist("SG_KEYS", "")
const SEED = envint("SG_SEED", 20261204)
const INCLUDE_CENSORED = envbool("SG_DWELL_INCLUDE_CENSORED", true)
const PLANNED = Dict("3Prime" => envint("SG_PLANNED_3PRIME", 137), "5Prime" => envint("SG_PLANNED_5PRIME", 145))
const PLANNED_FRAMES = envint("SG_PLANNED_FRAMES", 216)
const WRITE_TRACES = envbool("SG_WRITE_TRACES", true)
const GZIP = envbool("SG_GZIP", true)
const OVERWRITE = envbool("SG_OVERWRITE", false)
const EXACT_A = envbool("SG_EXACT_A", true)
const DATAPATH_OVERRIDE = envstr("SG_DATAPATH_OVERRIDE", "")
GZIP && Sys.which("gzip") === nothing && error("SG_GZIP=true but gzip is not on PATH; set SG_GZIP=false")
const EXT = GZIP ? ".csv.gz" : ".csv"

# exact one-frame transition matrix, as 05_postprocess.jl (process-local; same equation, no ODE)
if EXACT_A
    @eval StochasticGene kolmogorov_forward(Q, interval, method=Tsit5(), save=false) = kolmogorov_forward_ad(Q, interval)
end

"""Absolute path to the result folder: absolute, or relative to ROOT or ROOT/results (05_postprocess)."""
function resolve_result_folder(arg::AbstractString)
    isabspath(arg) && isdir(arg) && return String(arg)
    for cand in (joinpath(ROOT, arg), joinpath(ROOT, "results", arg), abspath(arg))
        isdir(cand) && return cand
    end
    error("result folder not found: $arg (looked under $ROOT and $(joinpath(ROOT, "results")))")
end

const FOLDER = resolve_result_folder(POSARGS[1])
const TASK = envstr("SG_TASK", basename(rstrip(FOLDER, '/')))
const OUTDIR = abspath(envstr("SG_OUTDIR", joinpath(FOLDER, "simulations")))

# ------------------------------------------------------------------------------------------
# small utilities
# ------------------------------------------------------------------------------------------
"FNV-1a hash of a string (stable across Julia versions; seeds must not depend on Base.hash)."
function fnv1a(s::AbstractString)
    h = 0xcbf29ce484222325
    for b in codeunits(s)
        h = (h ⊻ UInt64(b)) * 0x00000100000001b3
    end
    h
end
sim_seed(key, sim) = fnv1a(key) ⊻ (UInt64(SEED) * 0x9e3779b97f4a7c15) + UInt64(sim) * 0x2545f4914f6cdd1d

fmt(x::Integer) = string(x)
fmt(x::Bool) = x ? "true" : "false"
fmt(::Nothing) = "NA"
fmt(::Missing) = "NA"
fmt(x::AbstractString) = x
function fmt(x::Real)
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    return string(round(Float64(x), sigdigits=8))
end

"Open a (possibly gzip-compressed) output file and call f(io)."
function open_out(f, path)
    if endswith(path, ".gz")
        open(pipeline(`gzip -c -6`, stdout=path), "w") do io
            f(io)
        end
    else
        open(f, path, "w")
    end
end

const HEADER = "task,condition,sample,model,key,sim,cell,source,observable,statistic,x,value,censored"
const TRACE_HEADER = "sim,cell,frame,intensity,signal,reporters_true,reporters_decoded,posterior_on"

"Row writer: prefix = task,condition,sample,model,key"
struct RowCtx
    prefix::String
end
@inline function row!(io, c::RowCtx, sim, cell, source, observable, statistic, x, value, censored=nothing)
    print(io, c.prefix, ',', sim, ',', fmt(cell), ',', source, ',', observable, ',', statistic, ',',
          fmt(x), ',', fmt(value), ',', fmt(censored), '\n')
end

"Key -> (sample, model, condition) for <sample>-tr-<model>-<condition>; nothing when it does not parse."
function parse_key(key)
    m = match(r"^(.+)-trs?-(.+)-([^-]+)$", key)
    m === nothing && return nothing
    return (sample=String(m.captures[1]), model=String(m.captures[2]), condition=String(m.captures[3]))
end

datacond_label(d) = d isa AbstractString ? String(d) : String(first(d))

"Resolve a datapath anchored at ROOT (as 05_postprocess.jl), never at the launch directory."
function resolve_datapath(dp::AbstractString)
    isabspath(dp) && return ispath(dp) ? String(dp) : nothing
    for cand in (joinpath(ROOT, dp), joinpath(ROOT, "data", dp))
        ispath(cand) && return cand
    end
    return nothing
end

# ------------------------------------------------------------------------------------------
# HMM pieces. Forward-backward is local: StochasticGene's backward_scaled (src/hmm.jl) starts the
# backward recursion from ones and ADDS the sum, which mixes the filtered distribution into the
# smoothed posterior, so posterior_state_probabilities / posterior_burst_probability are not used.
# ------------------------------------------------------------------------------------------
"""Scaled forward-backward: posterior state probabilities gamma[N, T] (columns sum to 1)."""
function posterior_gamma(a::Matrix{Float64}, b::Matrix{Float64}, p0::Vector{Float64})
    N, T = size(b)
    α = zeros(N, T); β = ones(N, T); c = zeros(T)
    at = Matrix(transpose(a))
    @views α[:, 1] .= p0 .* b[:, 1]
    c[1] = max(sum(@view α[:, 1]), floatmin(Float64)); @views α[:, 1] ./= c[1]
    tmp = zeros(N)
    for t in 2:T
        LA.mul!(tmp, at, @view α[:, t-1])
        @views α[:, t] .= tmp .* b[:, t]
        c[t] = max(sum(@view α[:, t]), floatmin(Float64)); @views α[:, t] ./= c[t]
    end
    for t in T-1:-1:1
        @views tmp .= b[:, t+1] .* β[:, t+1]
        LA.mul!(view(β, :, t), a, tmp)
        @views β[:, t] ./= c[t+1]
    end
    γ = α .* β
    for t in 1:T
        s = sum(@view γ[:, t])
        @views γ[:, t] ./= (s > 0 && isfinite(s) ? s : 1.0)
    end
    γ
end

"ROC AUC with average ranks for ties (StochasticGene.auc_binary_score when present)."
function auc_local(scores, truth)
    s = Float64.(vec(scores)); y = Bool.(vec(truth))
    npos = count(y); nneg = length(y) - npos
    (npos == 0 || nneg == 0) && return NaN
    order = sortperm(s); ranks = zeros(length(s)); i = 1
    while i <= length(s)
        j = i
        while j < length(s) && s[order[j+1]] == s[order[i]]
            j += 1
        end
        ranks[order[i:j]] .= (i + j) / 2
        i = j + 1
    end
    (sum(ranks[y]) - npos * (npos + 1) / 2) / (npos * nneg)
end
const AUC = isdefined(SG, :auc_binary_score) ? SG.auc_binary_score : auc_local

"Emission matrix b[N, T]: StochasticGene.set_b when it accepts (trace, d), else pdf directly."
emission_b(x::Vector{Float64}, d) = SG.set_b(x, d)

"Sample a state path of length T from the chain (cumulative rows of a, columns = from-state)."
function sample_states!(s::Vector{Int}, cumA::Matrix{Float64}, cp0::Vector{Float64}, rng)
    N = length(cp0)
    s[1] = min(searchsortedfirst(cp0, rand(rng) * cp0[end]), N)
    for t in 2:length(s)
        col = @view cumA[:, s[t-1]]
        s[t] = min(searchsortedfirst(col, rand(rng) * col[end]), N)
    end
    s
end

# ------------------------------------------------------------------------------------------
# dwell statistics
# ------------------------------------------------------------------------------------------
"Runs of a Bool vector: (on, length, censored) with censored = run touches frame 1 or frame T."
function runs(on::AbstractVector{Bool})
    out = Tuple{Bool,Int,Bool}[]
    T = length(on); T == 0 && return out
    start = 1
    for t in 2:T+1
        if t == T + 1 || on[t] != on[start]
            push!(out, (on[start], t - start, start == 1 || t - 1 == T))
            start = t
        end
    end
    out
end

"""
Statistics of one source for one simulation (or the experiment): reporter count paths per cell.
Writes dwell rows, per-cell on_fraction / mean_reporters / off_cv / n_dwell, pooled pdf/cdf/survival
on the one-frame grid 1..K (minutes k*dt), and pooled on_fraction / mean_reporters / off_cv / n_dwell.
"""
function dwell_rows!(io, ctx, sim, source, reporters::Vector{Vector{Int}}, dt, K)
    pooled = Dict(true => Int[], false => Int[])        # all (or only uncensored) dwell lengths in frames
    nframes_total = 0; non = 0; nrep = 0
    for (cell, rep) in enumerate(reporters)
        on = rep .> 0
        rs = runs(on)
        k = Dict(true => 0, false => 0)
        cellstat = Dict(true => Float64[], false => Float64[])
        for (state, len, cens) in rs
            obs = state ? "on" : "off"
            k[state] += 1
            row!(io, ctx, sim, cell, source, obs, "dwell", k[state], len * dt, cens)
            if !cens || INCLUDE_CENSORED
                push!(pooled[state], len)
                push!(cellstat[state], len * dt)
            end
        end
        row!(io, ctx, sim, cell, source, "binary", "on_fraction", nothing, STATS.mean(on))
        row!(io, ctx, sim, cell, source, "reporter", "mean_reporters", nothing, STATS.mean(rep))
        offs = cellstat[false]
        row!(io, ctx, sim, cell, source, "off", "off_cv", nothing,
             length(offs) >= 2 ? STATS.std(offs) / STATS.mean(offs) : NaN)
        row!(io, ctx, sim, cell, source, "on", "n_dwell", nothing, length(cellstat[true]))
        row!(io, ctx, sim, cell, source, "off", "n_dwell", nothing, length(cellstat[false]))
        nframes_total += length(rep); non += count(on); nrep += sum(rep)
    end
    row!(io, ctx, sim, "all", source, "binary", "on_fraction", nothing, non / nframes_total)
    row!(io, ctx, sim, "all", source, "reporter", "mean_reporters", nothing, nrep / nframes_total)
    offs = pooled[false] .* dt
    row!(io, ctx, sim, "all", source, "off", "off_cv", nothing,
         length(offs) >= 2 ? STATS.std(offs) / STATS.mean(offs) : NaN)
    for state in (true, false)
        obs = state ? "on" : "off"
        lens = pooled[state]; n = length(lens)
        row!(io, ctx, sim, "all", source, obs, "n_dwell", nothing, n)
        counts = zeros(Int, K)
        for l in lens
            l <= K && (counts[l] += 1)
        end
        cum = 0
        for j in 1:K
            cum += counts[j]
            x = j * dt
            row!(io, ctx, sim, "all", source, obs, "pdf", x, n == 0 ? NaN : counts[j] / n)
            row!(io, ctx, sim, "all", source, obs, "cdf", x, n == 0 ? NaN : cum / n)
            row!(io, ctx, sim, "all", source, obs, "survival", x, n == 0 ? NaN : 1 - cum / n)
        end
    end
end

# ------------------------------------------------------------------------------------------
# model theory
# ------------------------------------------------------------------------------------------
"""
Exact dwell distribution of the frame-sampled chain (infinite trace): a run of state set S starts
at a frame in S preceded by a frame outside S; P(run >= k) = e' A_SS^(k-1) 1 with the entrance
distribution e ∝ p0[Sc]' A[Sc, S]. Returns pmf[1:K] and survival P(run > k) for k = 1..K.
"""
function theory_sampled(a, p0, S::BitVector, K)
    Sc = .!S
    e = vec(transpose(p0[Sc]) * a[Sc, S])
    se = sum(e); se > 0 || return fill(NaN, K), fill(NaN, K)
    e ./= se
    ASS = a[S, S]
    ge = zeros(K + 1); v = copy(e)
    for k in 1:K+1
        ge[k] = sum(v)                    # P(run >= k)
        v = transpose(ASS) * v
    end
    pmf = [ge[k] - ge[k+1] for k in 1:K]
    surv = ge[2:K+1]
    pmf, surv
end

"""
Continuous-time ON/OFF dwell PDFs binned one frame wide, normalised over the grid (the
05_postprocess onoff convention, i.e. StochasticGene's offonCDF + pdf_from_cdf), for any generator
Q (rows = from-state): survival S(t) = e' exp(Q_SS t) 1 with entrance flux e ∝ p0[Sc]' Q[Sc, S].
Used for hidden-unit (coupled) models, whose ON/OFF histograms the package does not write.
"""
function theory_continuous(Q, p0, S::BitVector, dt, K)
    Sc = .!S
    e = vec(transpose(p0[Sc]) * Q[Sc, S])
    e = max.(e, 0.0); se = sum(e); se > 0 || return fill(NaN, K)
    e ./= se
    E = exp(dt * Matrix(Q[S, S]))
    surv = zeros(K + 1); v = copy(e)
    for k in 1:K+1
        surv[k] = sum(v)                  # S((k-1) dt)
        v = transpose(E) * v
    end
    mass = [surv[k] - surv[k+1] for k in 1:K]
    mass ./ sum(mass)
end

# ------------------------------------------------------------------------------------------
# per-key setup: data, rates, transition matrices
# ------------------------------------------------------------------------------------------
"""Build data and model exactly as fit() does for this run spec, with `r` as the rate vector."""
function build_structures(spec, r, datapath)
    g(k, d=nothing) = get(spec, k, d)
    kw = (; legacy_traceinfo=g(:traceinfo), legacy_dttype=g(:dttype),
          shared_parameters=g(:shared_parameters), recursive_hierarchy=g(:recursive_hierarchy))
    quiet = envbool("SG_QUIET_LOAD", true)
    data, model, _ = quiet ? redirect_stdout(() -> _make(spec, r, datapath, g, kw), devnull) : _make(spec, r, datapath, g, kw)
    return data, model
end
function _make(spec, r, datapath, g, kw)
    return SG.make_structures(r, g(:datatype), datapath, g(:gene), g(:cell), g(:datacond),
        FOLDER, String(g(:key, "")), g(:fittedparam), g(:fixedeffects, tuple()), g(:transitions),
        g(:G), g(:R), g(:S), g(:insertstep), g(:coupling, tuple()), g(:grid), ROOT,
        g(:maxtime, 60), g(:elongationtime, 6.0), g(:priormean, Float64[]), g(:priorcv, 10.0),
        g(:nalleles, 1), g(:onstates, Int[]), g(:decayrate, -1.0), g(:splicetype, ""),
        g(:probfn, prob_Gaussian), g(:noisepriors, []), g(:hierarchical, tuple()), RATETYPE,
        g(:propcv, 0.01), 1, 0, 1.0, 1.0, g(:method, Tsit5()), g(:zeromedian, true), g(:datacol, 3),
        g(:ejectnumber, 1), Float64(g(:yieldfactor, 1.0)), g(:trace_specs, []), g(:dwell_specs, []); kw...)
end

"""
Transition structures and per-trace emissions of a loaded model.
Returns (a_list, p0_list, Q_list, cellsetup) where cellsetup[i] = index into the a/p0 lists, and
noise[i] = noise vector of the observed unit, reporter_obs = HMMReporter of the observed unit,
per_state = reporter count of the observed unit per (joint) state.
"""
function model_setup(model, ntraces, interval)
    coupled = SG.hastrait(model, :coupling)
    hier = SG.hastrait(model, :hierarchical)
    param = SG.get_param(model)
    pr = SG.prepare_rates(param, model)
    method = model.method
    shared_kinetics = !(method isa Tuple) || method[2] === true
    comps = model.components
    if coupled
        obs_units = findall(rp -> rp.n > 0, model.reporter)
        length(obs_units) == 1 || error("expected exactly one observed unit, found $(length(obs_units))")
        u = only(obs_units)
        reporter_obs = model.reporter[u]
        if hier
            rshared, rindividual, _, noiseindividual, _, _, couplingshared, couplingindividual = pr
            noise = [Float64.(ni[u]) for ni in noiseindividual]
            krates = shared_kinetics ? fill((rshared[1], couplingshared[1]), ntraces) :
                     [(rindividual[i], couplingindividual[i]) for i in 1:ntraces]
        else
            rates, noiseparams, coup = pr
            noise = fill(Float64.(noiseparams[u]), ntraces)
            krates = fill((rates, coup), ntraces)
        end
        function coupled_ap(rc)
            rr, cs = rc
            cr = comps isa SG.TCoupledFullComponents ?
                 [cs[k] * rr[comps.targets[k][1]][comps.targets[k][2]] for k in eachindex(comps.targets)] : cs
            a, p0 = SG.make_ap(rr, cr, interval, comps, Tsit5())
            Q = try
                Matrix(transpose(Matrix(SG.make_mat_TC(comps, rr, cr))))
            catch
                nothing
            end
            a, p0, Q
        end
        setupf = coupled_ap
    else
        reporter_obs = model.reporter
        if hier
            rshared, rindividual, _, noiseindividual, _, _ = pr
            noise = [Float64.(ni) for ni in noiseindividual]
            krates = shared_kinetics ? fill(rshared[1], ntraces) : [rindividual[i] for i in 1:ntraces]
        else
            rates, noiseparams = pr
            noise = fill(Float64.(noiseparams), ntraces)
            krates = fill(rates, ntraces)
        end
        function single_ap(rr)
            a, p0 = SG.make_ap(rr, interval, comps, Tsit5())
            Q = try
                Matrix(transpose(Matrix(SG.make_mat_T(comps, rr))))
            catch
                nothing
            end
            a, p0, Q
        end
        setupf = single_ap
    end
    length(noise) == ntraces || error("rates give $(length(noise)) trace noise blocks for $ntraces loaded traces")
    # one transition setup per distinct kinetic rate set
    uniq = unique(krates)
    setups = map(setupf, uniq)
    idx = [findfirst(==(k), uniq) for k in krates]
    per_state = Int.(reporter_obs.per_state)
    return (coupled=coupled, setups=setups, idx=idx, noise=noise, reporter=reporter_obs,
            per_state=per_state, kinetic=uniq[1])
end

"Experimental trace as a Vector{Float64} of the observed unit."
function obs_vector(t)
    t isa AbstractMatrix || return Vector{Float64}(t)
    size(t, 2) == 1 && return Vector{Float64}(vec(t))
    error("trace matrix with $(size(t, 2)) columns: only one observed unit is supported")
end

"""
Raw traces in the loaded order with their file names (the walkdir order of read_tracefiles),
checked against the loaded (zero-median) traces. Returns (files, raw, medians, scale) or a message.
"""
function raw_traces(spec, datapath, loaded::Vector{Vector{Float64}})
    cond = spec[:datacond]
    cond isa AbstractVector && length(cond) == 1 && (cond = cond[1])
    cond isa AbstractString || return "joint datacond $(cond): raw-signal mapping not supported"
    col = get(spec, :datacol, 3)
    ts = get(spec, :trace_specs, [])
    interval = isempty(ts) ? Float64(get(spec, :traceinfo, (INTERVAL,))[1]) : Float64(first(ts).interval)
    tstart = isempty(ts) ? Float64(get(spec, :traceinfo, (INTERVAL, 1.0))[2]) : Float64(get(first(ts), :start, 1.0))
    tend = isempty(ts) ? Float64(get(spec, :traceinfo, (INTERVAL, 1.0, -1.0))[3]) : Float64(get(first(ts), :t_end, -1.0))
    start = max(round(Int, tstart / interval), 1)
    stop = (tend < 0 || tend >= 1e20) ? -1 : max(round(Int, tend / interval), 1)
    zm = isempty(ts) ? get(spec, :zeromedian, true) : first(ts).zeromedian
    function collect_from(path)
        files = String[]; raw = Vector{Float64}[]
        for (root, _, fs) in walkdir(path), f in fs
            (occursin(cond, f) && !occursin(".DS_Store", f)) || continue
            t = SG.read_tracefile(joinpath(root, f), start, stop, col)
            (t === nothing || isempty(t)) && continue
            push!(files, relpath(joinpath(root, f), datapath)); push!(raw, Float64.(t))
        end
        files, raw
    end
    files, raw = collect_from(datapath)
    if isempty(raw) && isdir(joinpath(datapath, String(get(spec, :gene, ""))))
        files, raw = collect_from(joinpath(datapath, String(spec[:gene])))
    end
    length(raw) == length(loaded) || return "found $(length(raw)) raw trace files, the loader gave $(length(loaded))"
    meds = [STATS.median(t) for t in raw]
    scale = zm ? max(1.0, maximum(meds)) : 1.0
    for i in eachindex(raw)
        length(raw[i]) == length(loaded[i]) || return "trace $i ($(files[i])): raw length $(length(raw[i])) != loaded $(length(loaded[i]))"
        y = zm ? (raw[i] .- meds[i]) ./ scale : raw[i]
        maximum(abs.(y .- loaded[i])) <= 1e-8 * max(1.0, maximum(abs.(y))) ||
            return "trace $i ($(files[i])): loaded values are not (raw - median)/scale of the file"
    end
    return (files=files, raw=raw, medians=zm ? meds : zeros(length(raw)), scale=scale, zeromedian=zm)
end

# ------------------------------------------------------------------------------------------
# one simulation
# ------------------------------------------------------------------------------------------
struct CellModel
    a::Matrix{Float64}
    p0::Vector{Float64}
    cumA::Matrix{Float64}
    cp0::Vector{Float64}
    d::Vector                     # emission distributions per state (observed unit)
end

"Decode one intensity vector: (viterbi reporters, posterior P(reporters>0))."
function decode(x::Vector{Float64}, cm::CellModel, per_state, onstate::BitVector)
    b = emission_b(x, cm.d)
    N, T = size(b)
    path = SG.viterbi(cm.a, b, cm.p0, N, T)
    γ = posterior_gamma(cm.a, b, cm.p0)
    pon = vec(sum(γ[onstate, :]; dims=1))
    per_state[path], pon
end

function simulate_one(sim, key, cells::Vector{CellModel}, lengths, per_state, onstate, signal_map, ctx, dt, K)
    rng = RND.Xoshiro(sim_seed(key, sim))
    rows = IOBuffer(); tr = IOBuffer()
    true_rep = Vector{Vector{Int}}(undef, length(cells))
    dec_rep = Vector{Vector{Int}}(undef, length(cells))
    scores = Float64[]; truth = Bool[]
    cell_auc = zeros(length(cells))
    for (i, cm) in enumerate(cells)
        T = lengths[i]
        s = sample_states!(Vector{Int}(undef, T), cm.cumA, cm.cp0, rng)
        x = [rand(rng, cm.d[st]) for st in s]
        rt = per_state[s]
        rd, pon = decode(x, cm, per_state, onstate)
        true_rep[i] = rt; dec_rep[i] = rd
        y = rt .> 0
        append!(scores, pon); append!(truth, y)
        cell_auc[i] = AUC(pon, y)
        if WRITE_TRACES
            for t in 1:T
                sig = signal_map === nothing ? NaN : x[t] * signal_map.scale + signal_map.medians[i]
                print(tr, sim, ',', i, ',', t, ',', fmt(x[t]), ',', fmt(sig), ',', rt[t], ',', rd[t], ',', fmt(pon[t]), '\n')
            end
        end
    end
    for i in eachindex(cells)
        row!(rows, ctx, sim, i, "sim_decoded", "binary", "auroc", nothing, cell_auc[i])
    end
    row!(rows, ctx, sim, "all", "sim_decoded", "binary", "auroc", nothing, AUC(scores, truth))
    dwell_rows!(rows, ctx, sim, "sim_truth", true_rep, dt, K)
    dwell_rows!(rows, ctx, sim, "sim_decoded", dec_rep, dt, K)
    String(take!(rows)), String(take!(tr))
end

# ------------------------------------------------------------------------------------------
# one key (or one dataset of a joint key)
# ------------------------------------------------------------------------------------------
"""
Everything for one key: `unit` describes what to simulate:
  (outkey, sample, condition, model, spec, data, model_obj, setup, files, signal_map, rates_used)
"""
function run_unit(u)
    outkey = u.outkey
    dir = joinpath(OUTDIR, outkey); mkpath(dir)
    meta_path = joinpath(dir, "meta_$outkey.toml")
    # a rerun invalidates the earlier outputs of this key (incl. the FCS file of 25_fcs.R)
    for f in readdir(dir)
        any(p -> startswith(f, p * outkey * "."), ("meta_", "fcs_", "rows_", "traces_", "cells_")) && rm(joinpath(dir, f))
    end
    dt = u.interval
    loaded = u.traces
    n = length(loaded)
    lengths = length.(loaded)
    K = maximum(lengths)
    st = u.setup
    onstate = BitVector(st.per_state .> 0)
    ctx = RowCtx(join([TASK, u.condition, u.sample, u.model, outkey], ','))

    # counts check
    planned_n = get(PLANNED, u.sample, missing)
    ok_n = planned_n === missing ? "no plan" : (n == planned_n ? "OK" : "DIFFERS")
    ok_f = all(==(PLANNED_FRAMES), lengths) ? "OK" : "DIFFERS"
    println("    counts check: $(u.sample) $(u.condition): $n traces (planned $(planned_n === missing ? "-" : planned_n)) $ok_n; ",
            "frames min $(minimum(lengths)) max $(maximum(lengths)) (planned $PLANNED_FRAMES) $ok_f")

    # per-cell models
    cells = Vector{CellModel}(undef, n)
    for i in 1:n
        a, p0, _ = st.setups[st.idx[i]]
        a = Matrix{Float64}(a); p0 = Vector{Float64}(p0)
        ac = max.(a, 0.0)
        cumA = cumsum(Matrix(transpose(ac)); dims=1)      # column j = cumulative row j of a
        pc = max.(p0, 0.0)
        d = SG.set_d(st.noise[i], st.reporter)
        d isa AbstractVector && eltype(d) <: AbstractVector && (d = d[1])
        cells[i] = CellModel(a, p0, cumA, cumsum(pc), collect(d))
    end

    t0 = time()
    rows_path = joinpath(dir, "rows_$outkey$EXT")
    traces_path = joinpath(dir, "traces_$outkey$EXT")
    tracewriter = WRITE_TRACES ? traces_path : nothing
    sm = u.signal_map
    # experimental: decode with each trace's own noise
    exp_rows = IOBuffer(); exp_tr = IOBuffer()
    exp_rep = Vector{Vector{Int}}(undef, n)
    for i in 1:n
        rd, pon = decode(loaded[i], cells[i], st.per_state, onstate)
        exp_rep[i] = rd
        if WRITE_TRACES
            for t in 1:lengths[i]
                sig = sm === nothing ? NaN : sm.raw[i][t]
                print(exp_tr, 0, ',', i, ',', t, ',', fmt(loaded[i][t]), ',', fmt(sig), ",NA,", rd[t], ',', fmt(pon[t]), '\n')
            end
        end
    end
    dwell_rows!(exp_rows, ctx, 0, "experimental", exp_rep, dt, K)

    # theory (from the first cell's kinetics; kinetics are shared in all fits of this analysis)
    th = IOBuffer()
    a1, p01, Q1 = st.setups[1]
    row!(th, ctx, 0, "all", "model_theory", "binary", "on_fraction", nothing, sum(p01[onstate]))
    row!(th, ctx, 0, "all", "model_theory", "reporter", "mean_reporters", nothing, sum(p01 .* st.per_state))
    theory_note = ""
    for (S, obs) in ((onstate, "on"), (.!onstate, "off"))
        pmf, surv = theory_sampled(a1, p01, S, K)
        for k in 1:K
            row!(th, ctx, 0, "all", "model_theory", obs, "pdf_sampled", k * dt, pmf[k])
            row!(th, ctx, 0, "all", "model_theory", obs, "cdf_sampled", k * dt, 1 - surv[k])
            row!(th, ctx, 0, "all", "model_theory", obs, "survival_sampled", k * dt, surv[k])
        end
    end
    cont = nothing
    if !st.coupled
        try
            sp = u.spec
            df = SG.write_ONOFFhistograms(Float64.(st.kinetic), sp[:transitions], sp[:G], sp[:R], sp[:S],
                                           sp[:insertstep], collect(dt .* (1:K)))
            cont = Dict("on" => Float64.(df.ON), "off" => Float64.(df.OFF))
            theory_note = "write_ONOFFhistograms"
        catch e
            theory_note = "write_ONOFFhistograms failed: " * first(sprint(showerror, e), 200)
        end
    end
    if cont === nothing && Q1 !== nothing
        cont = Dict("on" => theory_continuous(Q1, p01, onstate, dt, K), "off" => theory_continuous(Q1, p01, .!onstate, dt, K))
        theory_note *= (isempty(theory_note) ? "" : "; ") * "first-passage on the coupled generator"
    end
    if cont !== nothing
        for obs in ("on", "off")
            pdf = cont[obs]; cdf = cumsum(pdf)
            for k in 1:K
                row!(th, ctx, 0, "all", "model_theory", obs, "pdf", k * dt, pdf[k])
                row!(th, ctx, 0, "all", "model_theory", obs, "cdf", k * dt, cdf[k])
                row!(th, ctx, 0, "all", "model_theory", obs, "survival", k * dt, 1 - cdf[k])
            end
        end
    else
        println("    model theory (continuous): not available ($theory_note)")
    end

    # simulations, threaded, written in order
    nthreads = Threads.nthreads()
    chunk = max(2 * nthreads, 4)
    open_out(rows_path) do rio
        println(rio, HEADER)
        write(rio, take!(exp_rows)); write(rio, take!(th))
        trfun = io -> begin
            WRITE_TRACES && (println(io, TRACE_HEADER); write(io, take!(exp_tr)))
            for block in Iterators.partition(1:NSIM, chunk)
                res = Vector{Tuple{String,String}}(undef, length(block))
                Threads.@threads for j in eachindex(block)
                    res[j] = simulate_one(block[j], outkey, cells, lengths, st.per_state, onstate, sm, ctx, dt, K)
                end
                for (rr, tt) in res
                    write(rio, rr)
                    io === nothing || write(io, tt)
                end
                println("    simulations: $(last(block)) / $NSIM   ($(round(time() - t0, digits=1)) s)")
                flush(stdout)
            end
        end
        WRITE_TRACES ? open_out(trfun, traces_path) : trfun(nothing)
    end

    # cell map
    open(joinpath(dir, "cells_$outkey.csv"), "w") do io
        println(io, "cell,trace_file,nframes,raw_median,noise_1,noise_2,noise_3,noise_4")
        for i in 1:n
            nz = st.noise[i]
            println(io, i, ',', u.files === nothing ? "NA" : u.files[i], ',', lengths[i], ',',
                    sm === nothing ? "NA" : fmt(sm.medians[i]), ',', join(fmt.(nz), ','))
        end
    end
    meta = Dict{String,Any}(
        "key" => outkey, "source_key" => u.key, "task" => TASK, "sample" => u.sample,
        "condition" => u.condition, "model" => u.model, "resultfolder" => FOLDER,
        "ratetype" => RATETYPE, "nsim" => NSIM, "seed" => SEED, "interval_min" => dt,
        "ntraces" => n, "planned_ntraces" => planned_n === missing ? -1 : planned_n,
        "ntraces_check" => ok_n, "frames_min" => minimum(lengths), "frames_max" => maximum(lengths),
        "planned_frames" => PLANNED_FRAMES, "frames_check" => ok_f,
        "nstates" => length(onstate), "coupled" => st.coupled,
        "signal" => sm === nothing ? "unavailable: $(u.signal_note)" : "raw = y*scale + median_i",
        "signal_scale" => sm === nothing ? NaN : sm.scale,
        "theory_continuous" => cont === nothing ? "unavailable: $theory_note" : theory_note,
        "include_censored" => INCLUDE_CENSORED, "exact_A" => EXACT_A,
        "rates_used" => u.rates_used, "stochasticgene" => string(pkgversion(SG)),
        "seconds" => round(time() - t0, digits=1), "threads" => nthreads,
        "files" => [basename(rows_path), WRITE_TRACES ? basename(traces_path) : "", "cells_$outkey.csv"],
    )
    open(io -> SG.TOML.print(io, meta), meta_path, "w")
    println("    done in $(round(time() - t0, digits=1)) s -> $dir")
end

"""Load one key: spec, rates, structures; returns a vector of units (one; joint keys one per sample)."""
function prepare_key(key, dir)
    spec = SG.read_run_spec(joinpath(dir, "info_$key.jld2"))
    ratefile = joinpath(dir, "rates_$key.txt")
    r = SG.readrates(ratefile, SG.get_row(RATETYPE))
    all(isfinite, r) || error("rates_$key.txt row $RATETYPE contains NaN/Inf")
    pk = parse_key(key)
    joint = get(spec, :shared_parameters, nothing) !== nothing || get(spec, :recursive_hierarchy, nothing) !== nothing
    joint && return prepare_joint(key, dir, spec, ratefile, pk)
    dp_raw = isempty(DATAPATH_OVERRIDE) ? spec[:datapath] : DATAPATH_OVERRIDE
    dp_raw isa AbstractString || error("datapath $(repr(dp_raw)) is not a single folder")
    dp = resolve_datapath(dp_raw)
    dp === nothing && error("data folder not found under $ROOT: $dp_raw (set SG_ROOT or SG_DATAPATH_OVERRIDE)")
    data, model = build_structures(spec, r, dp)
    loaded = [obs_vector(t) for t in data.trace[1]]
    # rate-file layout check (classic hierarchical: (nhyper + ntraces) blocks)
    h = get(spec, :hierarchical, tuple())
    if h isa Tuple && length(h) == 3
        length(r) % (Int(h[1]) + length(loaded)) == 0 ||
            error("rates_$key.txt has $(length(r)) values; with $(h[1]) hyper blocks and $(length(loaded)) loaded traces " *
                  "this is not a whole number of blocks (did the data change after the fit?)")
    end
    interval = Float64(data.interval)
    isapprox(interval, INTERVAL; rtol=1e-6) || @warn "$key was fitted at $interval min/frame, not $INTERVAL"
    setup = model_setup(model, length(loaded), interval)
    # [review] Shared noise offsets (SG_NOISE_SHARED, default 2 and 4 = noise SDs): when FITTED (Task 1)
    # StochasticGene's prepare_rates copies the population value into every trace (the trace-block
    # columns of the rates file keep their starting values); when FROZEN (Task 2A/2B) the likelihood
    # takes each trace block's own column. setup.noise follows the package in both cases (verified:
    # per-trace log-likelihood == StochasticGene's to 1e-13). Warn if a frozen shared offset differs
    # between trace blocks and the population block (e.g. an init file made by copying every block as
    # is): the simulation then follows the fit's likelihood, i.e. the trace-block values.
    if h isa Tuple && length(h) == 3
        bl = length(r) ÷ (Int(h[1]) + length(loaded))
        nr1 = model.nrates isa AbstractVector ? Int(model.nrates[1]) : Int(model.nrates)
        for p in NOISE_SHARED, i in eachindex(loaded)
            pop = r[nr1+p]; blk = r[(Int(h[1]) + i - 1) * bl + nr1 + p]
            if !isapprox(setup.noise[i][p], pop; rtol=1e-9, atol=1e-12)
                @warn "$key: noise offset $p of trace $i is $(setup.noise[i][p]) (trace block; not fitted in this run), population block has $pop"
                break
            end
        end
    end
    rawinfo = raw_traces(spec, dp, loaded)
    sm = rawinfo isa AbstractString ? nothing : rawinfo
    sample = pk === nothing ? basename(dp) : pk.sample
    cond = pk === nothing ? datacond_label(spec[:datacond]) : pk.condition
    mname = pk === nothing ? key : pk.model
    files = sm === nothing ? nothing : sm.files
    # population block of the rate row (the whole row for non-hierarchical fits)
    rates_used = h isa Tuple && length(h) == 3 ? Float64.(r[1:length(r) ÷ (Int(h[1]) + length(loaded))]) : Float64.(r)
    return [(outkey=String(key), key=String(key), sample=sample, condition=cond, model=mname, spec=spec,
             traces=loaded, interval=interval, setup=setup, files=files, signal_map=sm,
             signal_note=sm === nothing ? rawinfo : "", rates_used=rates_used)]
end

# ------------------------------------------------------------------------------------------
# joint (shared-parameter) keys: kinetic block + each dataset's per-trace noise columns
# ------------------------------------------------------------------------------------------
spec_field(x, name::Symbol, default=nothing) = x === nothing ? default :
    x isa AbstractDict ? get(x, name, get(x, String(name), default)) :
    (try hasproperty(x, name) ? getproperty(x, name) : default catch; default end)

function joint_datasets(spec)
    raw = nothing
    for k in (:shared_parameters, :recursive_hierarchy)
        s = get(spec, k, nothing)
        (s === nothing || s === false) && continue
        raw = spec_field(s, :datasets, spec_field(s, :dataset_specs, nothing))
        raw === nothing || break
    end
    raw === nothing && (raw = get(spec, :data_conditions, nothing))
    raw === nothing && return NamedTuple[]
    out = NamedTuple[]
    for ds in raw
        name = string(spec_field(ds, :name, ""))
        isempty(name) && continue
        cond = string(spec_field(ds, :datacond, ""))
        md = spec_field(ds, :metadata, nothing)
        smp = spec_field(md, :sample, nothing)
        label = smp !== nothing ? string(smp) : (endswith(name, "_" * cond) ? name[1:end-length(cond)-1] : name)
        push!(out, (name=name, label=label, datapath=string(spec_field(ds, :datapath, "")), datacond=cond,
                    trace_specs=spec_field(ds, :trace_specs, nothing)))
    end
    out
end

"""Rate files of a shared fit as (group, file): :shared_rate_outputs / :shared_rate_manifest, else
rates_<key>-*.txt, else rates_<key>.txt (the 05_postprocess.jl rule)."""
function joint_rate_files(spec, dir, key)
    out = NamedTuple[]
    for k in (:shared_rate_outputs, :shared_rate_manifest)
        entries = get(spec, k, nothing)
        entries === nothing && continue
        for e in entries
            f = spec_field(e, :file, spec_field(e, :ratefile, nothing))
            f === nothing && continue
            path = joinpath(dir, basename(String(f)))
            isfile(path) || continue
            any(o -> o.file == path, out) || push!(out, (group=string(spec_field(e, :group, "")), file=path))
        end
        isempty(out) || return out
    end
    for f in sort(readdir(dir))
        (startswith(f, "rates_$key-") && endswith(f, ".txt")) &&
            push!(out, (group=replace(f, "rates_$key-" => "", ".txt" => ""), file=joinpath(dir, f)))
    end
    isempty(out) && isfile(joinpath(dir, "rates_$key.txt")) && push!(out, (group="top", file=joinpath(dir, "rates_$key.txt")))
    out
end

"""
Joint (shared-parameter) key: for every (rate file, dataset) pair whose header carries that
dataset's per-trace noise columns (noiseparam_<p>_<dataset>_trace<i>), the kinetic block (the
dataset's own group, else top, else unsuffixed, exactly num_rates wide) plus those noise columns,
as 05_postprocess.jl projects them. Each dataset is loaded exactly as the shared fit loaded it
(its own datapath, datacond and trace_specs, zeromedian over that dataset only).
"""
function prepare_joint(key, dir, spec, ratefile, pk)
    spec[:G] isa Int || error("joint key with a coupled model: not supported (no shared path for coupled models)")
    datasets = joint_datasets(spec)
    isempty(datasets) && error("joint key, but the run spec lists no datasets")
    rfs = joint_rate_files(spec, dir, key)
    isempty(rfs) && error("joint key: no rate file found")
    nr = num_rates(spec[:transitions], spec[:R], spec[:S], spec[:insertstep])
    units = []
    for rf in rfs, ds in datasets
        raw = SG.DelimitedFiles.readdlm(rf.file, ',', Any)
        raw[1, 1] isa Number && error("$(basename(rf.file)) has no header; cannot split per dataset")
        header = String.(strip.(string.(raw[1, :])))
        row = Float64.(raw[1 + SG.get_row(RATETYPE), :])
        token = nothing
        for cand in unique([ds.name, ds.label, ds.label * "_" * ds.datacond])
            any(h -> startswith(h, "noiseparam_") && occursin("_" * cand * "_trace", h), header) && (token = "_" * cand * "_trace"; break)
        end
        token === nothing && continue                     # this rate file does not hold this dataset
        cols = [findall(h -> startswith(h, "noiseparam_$(p)_") && occursin(token, h), header) for p in 1:4]
        length(unique(length.(cols))) == 1 && !isempty(cols[1]) ||
            error("$(basename(rf.file)) / $(ds.name): unequal per-trace noise column counts $(length.(cols))")
        ntr = length(cols[1])
        rate_idx = findall(h -> !startswith(h, "noiseparam_"), header)
        kin = nothing
        for sfx in (ds.label, ds.name, "top", "")
            idx = isempty(sfx) ? rate_idx : filter(i -> endswith(header[i], "_" * sfx), rate_idx)
            length(idx) == nr && (kin = idx; break)
        end
        kin === nothing && error("$(basename(rf.file)): no $nr-column kinetic block for $(ds.label)")
        kinetic = row[kin]
        noiseblocks = [[row[cols[p][i]] for p in 1:4] for i in 1:ntr]
        dp = resolve_datapath(isempty(DATAPATH_OVERRIDE) ? ds.datapath : DATAPATH_OVERRIDE)
        dp === nothing && error("$(ds.name): data folder not found: $(ds.datapath)")
        sub = copy(spec)
        for k in (:shared_parameters, :recursive_hierarchy)
            sub[k] = nothing
        end
        sub[:datapath] = ds.datapath; sub[:datacond] = ds.datacond; sub[:datatype] = "trace"
        ds.trace_specs === nothing || isempty(ds.trace_specs) || (sub[:trace_specs] = ds.trace_specs)
        sub[:hierarchical] = tuple(); sub[:fittedparam] = collect(1:nr); sub[:fixedeffects] = tuple()
        data, model = build_structures(sub, vcat(kinetic, noiseblocks[1]), dp)
        loaded = [obs_vector(t) for t in data.trace[1]]
        length(loaded) == ntr || error("$(ds.name): $ntr noise blocks in $(basename(rf.file)), but $(length(loaded)) traces load")
        st = merge(model_setup(model, ntr, Float64(data.interval)), (noise=noiseblocks,))
        rawinfo = raw_traces(sub, dp, loaded)
        sm = rawinfo isa AbstractString ? nothing : rawinfo
        outkey = length(rfs) > 1 && rf.group != ds.label ? "$key-$(rf.group)-$(ds.label)" : "$key-$(ds.label)"
        push!(units, (outkey=outkey, key=String(key), sample=ds.label, condition=ds.datacond,
                      model=pk === nothing ? key : pk.model, spec=sub, traces=loaded,
                      interval=Float64(data.interval), setup=st, files=sm === nothing ? nothing : sm.files,
                      signal_map=sm, signal_note=sm === nothing ? rawinfo : "", rates_used=kinetic))
    end
    isempty(units) && error("joint key: no (rate file, dataset) pair carries per-trace noise columns; rate files: " *
                            join(basename.(getfield.(rfs, :file)), ", ") * "; datasets: " * join(getfield.(datasets, :name), ", "))
    units
end

# ------------------------------------------------------------------------------------------
# main
# ------------------------------------------------------------------------------------------
"True when the outputs of a key (or of every dataset of a joint key) are complete (meta file written last)."
key_done(key) = isfile(joinpath(OUTDIR, key, "meta_$key.toml")) ||
    (isdir(OUTDIR) && any(d -> startswith(d, key * "-") && isfile(joinpath(OUTDIR, d, "meta_$d.toml")), readdir(OUTDIR)))

function list_keys()
    out = Tuple{String,String}[]
    for (root, dirs, files) in walkdir(FOLDER)
        startswith(root, OUTDIR) && continue
        for f in sort(files)
            (startswith(f, "info_") && endswith(f, ".jld2")) || continue
            key = String(f[6:end-5])
            isempty(ONLY) || any(o -> occursin(o, key), ONLY) || continue
            isempty(EXACT_KEYS) || key in EXACT_KEYS || continue
            push!(out, (key, root))
        end
    end
    out
end

function write_swarm(keylist)
    sdir = joinpath(OUTDIR, "swarm"); mkpath(joinpath(sdir, "logs"))
    threads = envint("SG_SWARM_THREADS", 8)
    mem = envint("SG_SWARM_MEM", 16)
    wall = envstr("SG_SWARM_TIME", "04:00:00")
    fcs_r = envstr("SG_FCS_R", "")
    boot = envint("SG_FCS_BOOT", 200); epsilon = envstr("SG_FCS_EPS", "1e-7")
    passenv = sort([k for k in keys(ENV) if startswith(k, "SG_") &&
                    !(k in ("SG_ONLY", "SG_KEYS", "SG_STAGE_SWARM", "SG_OUTDIR", "SG_TASK"))])
    q(s) = "'" * replace(s, "'" => "'\\''") * "'"
    envs = join(["$k=$(q(ENV[k]))" for k in passenv], " ")
    script = abspath(@__FILE__)
    rscript = joinpath(@__DIR__, "25_fcs.R")
    lines = String[]
    done = 0
    already = 0
    for (key, root) in keylist
        isfile(joinpath(root, "rates_$key.txt")) || continue
        if !OVERWRITE && key_done(key)
            already += 1; continue
        end
        cmd = "cd $(q(ROOT)) && JULIA_PKG_PRECOMPILE_AUTO=0 $envs SG_OUTDIR=$(q(OUTDIR)) SG_TASK=$(q(TASK)) SG_KEYS=$(q(key)) " *
              "julia --project=$(q(PROJECT)) -t $threads $(q(script)) $(q(FOLDER))"
        if !isempty(fcs_r)
            cmd *= " && for d in $(q(OUTDIR))/$(key) $(q(OUTDIR))/$(key)-*; do [ -d \"\$d\" ] || continue; Rscript $(q(rscript)) $(q(abspath(fcs_r))) \"\$d\" $boot $epsilon $INTERVAL || exit 1; done"
        end
        push!(lines, cmd)
        done += 1
    end
    already > 0 && println("already simulated (skipped; SG_OVERWRITE=true to redo): $already keys")
    isempty(lines) && error("no finished keys (with rates_<key>.txt) left to put in the swarm file")
    path = joinpath(sdir, "simulations_$TASK.swarm")
    write(path, join(lines, "\n") * "\n")
    println("swarm file : $path ($done keys)")
    println("submit     : cd $sdir && swarm -f $(basename(path)) -g $mem -t $threads --time $wall --module julialang$(isempty(fcs_r) ? "" : ",R") --logdir logs")
    isempty(fcs_r) && println("FCS        : set SG_FCS_R=<path to fcs_multitau_xcor_final.R> to run 25_fcs.R in each line, or run it afterwards")
end

# main (guarded so that the functions above can be included by tests)
function main()
    println("StochasticGene : ", pkgversion(SG), "   threads: ", Threads.nthreads())
    println("result folder  : ", FOLDER)
    println("task           : ", TASK, "   output: ", OUTDIR)
    println("rate row       : ", RATETYPE, "   simulations: ", NSIM, "   seed: ", SEED,
            "   censored dwells in distributions: ", INCLUDE_CENSORED)
    KEYS = list_keys()
    isempty(KEYS) && error("no info_<key>.jld2 in $FOLDER" * (isempty(ONLY) ? "" : " matching SG_ONLY=$(join(ONLY, ','))"))
    mkpath(OUTDIR)
    if SWARM
        write_swarm(KEYS)
        return 0
    end
    Threads.nthreads() > 1 && LA.BLAS.set_num_threads(1)

    failures = String[]; skipped = String[]
    for (key, root) in KEYS
        println("\n[$key]")
        if !isfile(joinpath(root, "rates_$key.txt"))
            println("    skipped: no rates_$key.txt (fit not finished)"); push!(skipped, "$key (no rates file)"); continue
        end
        if !OVERWRITE && key_done(key)
            println("    skipped: already done (SG_OVERWRITE=true to redo)"); push!(skipped, "$key (done)"); continue
        end
        try
            units = prepare_key(key, root)
            for u in units
                u.outkey == key || println("  dataset $(u.sample) -> $(u.outkey)")
                println("    model: ", u.setup.coupled ? "coupled (hidden unit)" : "single unit", ", ", length(u.setup.per_state),
                        " states, ", length(u.traces), " traces; signal: ", u.signal_map === nothing ? "UNAVAILABLE ($(u.signal_note))" : "ok")
                run_unit(u)
            end
        catch e
            println("    FAILED: ", first(sprint(showerror, e), 600))
            push!(failures, key)
        end
    end
    isempty(skipped) || (println("\nskipped:"); foreach(s -> println("  - ", s), skipped))
    isempty(failures) || (println("\nFAILED: ", join(failures, ", ")); return 1)
    println("\nnext: Rscript 25_fcs.R <fcs_multitau_xcor_final.R> $OUTDIR <bootstrap reps> <epsilon> $INTERVAL ; julia 26_collect_long_table.jl $(POSARGS[1])")
    return 0
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && exit(main())
