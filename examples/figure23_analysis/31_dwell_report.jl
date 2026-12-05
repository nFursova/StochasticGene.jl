#=
Report of the ON/OFF dwell times of the Figure 2/3 fits, in two SEPARATE analyses:

  A. dwell-time fits (30_stage_dwell_expanded.jl, also older dwell folders): the experimental ON/OFF dwell-time
     histograms against the fitted models, the models ranked within each set of histograms (AIC, WAIC, KS, Rhat),
     and the posterior-median rates (SG_RATETYPE) mapped onto the trace-fit rate order and labels.
  B. trace fits (Task 1 / 2A / 2B, after 24_simulate_decode.jl): the ON/OFF dwells of the Viterbi-decoded
     experimental traces against the dwells of the simulated reporter counts of each fitted model
     (StochasticGene.simulate_trace_vector; same trace lengths and censoring), a simulation-based log likelihood / AIC_sim and Monte-Carlo
     goodness-of-fit tests.

    julia --project=$SG_PROJECT 31_dwell_report.jl RESULTFOLDER [RESULTFOLDER ...] [--dwell | --trace]

RESULTFOLDER: a results folder under $SG_ROOT/results (default root /data/Larsonlab/Nadya/StochasticGene) or an
absolute path. Each folder is analysed as a trace-fit folder (B) when it has a simulations/ subfolder (or is itself an
output folder of 24_simulate_decode.jl, i.e. holds <key>/meta_<key>.toml), otherwise as a dwell-time-fit folder (A).
--trace / --dwell force one analysis for every folder. The two analyses never mix: their outputs, deltas and ranks
are separate. Plots of both: 31_dwell_report.py.

---------------------------------------------------------------------------------------------------------------
A. Dwell-time fits
---------------------------------------------------------------------------------------------------------------
Every fit with info_<key>.jld2 and rates_<key>.txt is rebuilt from its saved run spec, exactly as fit(; key)
builds it, and evaluated with StochasticGene's own dwell-time likelihood, twice:
  - with the rates of row SG_RATETYPE [median] of rates_<key>.txt (ml, mean, median, last): the predicted
    distributions (distributions.csv, the plots), KS, loglik_ratetype and rates.csv / rates_ratetype;
  - with the maximum-likelihood rates (row "ml"): loglik and AIC (AIC is defined at the maximum likelihood). Hidden-unit (coupled) fits are rebuilt with
stochasticgene_coupled_dwell_patch.jl loaded (it does nothing on a StochasticGene that already has the fix).
Written into <RESULTFOLDER>/dwelltime_report/:

  fits.csv  one row per fit:
    folder, analysis ("dwelltime"), key, source, sample, condition, model, config (R S insertstep), topology,
    hidden_targets (e.g. R12+R23), G, R, S, insertstep,
    parameters      number of fitted parameters (tied rates count once)
    loglik          sum over the bins of both dwell types of (events in bin) x log(model probability of bin), the
                    model probabilities of each type summing to 1 over the histogram's bins (the fit's likelihood),
                    at the maximum-likelihood rates
    AIC             2 x parameters - 2 x loglik
    WAIC, WAIC_SE   from measures_<key>.txt (row 1, as written by write_measures), NA if absent
    delta_AIC, delta_WAIC, rank_AIC, rank_WAIC, n_models
                    within each set of histograms (source x sample x condition); with several folders on the
                    command line the set spans all of them (e.g. trace-prior and elongation-prior folders)
    events_ON, events_OFF, KS_ON, KS_OFF (largest gap between the data and model CDFs)
    max_rhat, min_ess, max_geweke, converged, convergence_failed, acceptance (accepted / total proposals), from
    measures_<key>.txt
    loglik_measures (largest log-likelihood recorded by the sampler; equals loglik up to rounding)
    data (the histogram files), rates_ml (all ML rates, ';'-separated, tied rates included),
    ratetype (SG_RATETYPE, default median), loglik_ratetype (loglik at those rates),
    rates_ratetype (those rates, ';'-separated; used for the curves, KS and rates.csv)
  distributions.csv  one row per fit, dwell type and bin:
    folder, key, dttype, time, data_pdf, model_pdf, data_cdf, model_cdf, data_survival, model_survival,
    data_q025_<s>, data_q975_<s> for <s> = pdf, cdf, survival: 95% band of the data, bootstrap over individual
    dwells (the histograms have no cell identity; SG_EXP_BOOT replicates [1000], SG_EXP_BOOT_SEED [1234])
    (pdf = probability of the bin; cdf = fraction in this bin or earlier; survival = fraction in this bin or
    later, i.e. 1 - cdf + pdf)
  rates.csv  every rate (row SG_RATETYPE, default median) of every dwell fit, in TRACE-FIT order with TRACE-FIT
    labels (long form):
    key, model, dwell_label, dwell_index, trace_label, trace_index, value_<ratetype> (value_median by default)
    dwell_label / dwell_index: column label and position in the dwell fit's rates_<key>.txt (StochasticGene's
      rlabels, as written in the file header; checked against it).
    trace_label / trace_index: the label and position of the same rate in ONE block of the trace-fit rate vector
      of the same model (fig23_common.jl layout; in a hierarchical trace rates file the population block is
      columns 1..n_block, labelled hyper_<trace_label>, and every trace block repeats <trace_label>).
    Single-unit models: identical order and labels (Rate_12, ..., Initiate, Rshift_i, Eject, Decay).
    Hidden-unit models: the dwell fit has the hidden unit as unit 1 and the promoter as unit 2; the trace fit has
      the promoter as unit 1 (followed by its 4 noise parameters) and the hidden unit as unit 2, then the gammas:
        dwell  Rate1_12 Rate1_21 Eject1 Decay1 | Rate2_12 ... Initiate2 Rshift2_i Eject2 Decay2 | Coupling_1..n
        trace  Rate1_12 ... Initiate1 Rshift1_i Eject1 Decay1 | noiseparam1_1..4 | Rate2_12 Rate2_21 Eject2 Decay2
               | Coupling_1..n           (Coupling_j = gamma of target j, same target order in both)
      e.g. 3301hR12: dwell Rate1_12 (hidden k_f, dwell_index 1) -> trace Rate2_12 (trace_index 14);
                     dwell Initiate2 (9) -> trace Initiate1 (5); dwell Coupling_1 (14) -> trace Coupling_1 (18).
    The trace noise parameters (noiseparam_1..4 / noiseparam1_1..4) have no dwell counterpart: their rows are
    written with dwell_label, dwell_index and value_<ratetype> EMPTY, so trace_index runs 1..n_block without gaps.
    SG_CHECK_TRACE_FOLDER=<trace results folder>: also compare the trace labels with the header of
    rates_<sample>-tr-<model>-<condition>.txt there (first block, hyper_ prefix removed) and print the result.

converged = ALL of max Rhat < 1.1, min ESS > 100, max |Geweke z| < 3 (SG_RHAT_MAX, SG_ESS_MIN, SG_GEWEKE_MAX);
convergence_failed names the checks that failed. AIC/WAIC of fits that are not converged are not reliable yet.

---------------------------------------------------------------------------------------------------------------
B. Trace fits (dwells of the decoded experiment vs the simulated reporter counts, 24_simulate_decode.jl)
---------------------------------------------------------------------------------------------------------------
For every finished key of <RESULTFOLDER>/simulations (<key>/meta_<key>.toml and rows_<key>.csv.gz; joint keys as
their <key>-<sample> folders) the individual dwells (statistic dwell) are streamed from rows_<key>.csv.gz
(gzip -dc). All dwells are used, censored ones (touching the first or last frame) included, as in the
pdf/cdf/survival rows of 24 and in the dwell-time histograms (SG_DWELL_INCLUDE_CENSORED=false: uncensored
only). The simulations have the same trace lengths, so they are censored like the data. Dwell lengths are binned on the one-frame grid k = 1..K,
k = round(minutes / interval), K = the longest trace (meta frames_max). ON and OFF are treated separately.
Notation, for one dwell type: n_k = experimental (source experimental, sim 0 = Viterbi-decoded experimental
traces) dwells of k frames, N = sum_k n_k; m_sk = simulated dwells (sim_truth; sim_decoded in older runs) of k frames in simulation s = 1..S
(S = nsim, normally 100), M_s = sum_k m_sk, M_k = sum_s m_sk, M = sum_k M_k.

  pooled simulated pmf   p_k = (M_k + 0.5) / (M + 0.5 K)                 (pseudocount 0.5 per bin)
  LL_ON, LL_OFF          sum_k n_k log p_k;  LL = LL_ON + LL_OFF;  events = N_ON + N_OFF;
                         LL_per_event = LL / events (also per type: LL_per_event_ON/OFF = LL_type / N_type)
  AIC_sim                -2 LL + 2 n_params  (n_params of the trace fit: fig23_fit_table.csv column n_params,
                         else measures_<key>.txt row 1 column 4). The simulation-based analogue of the dwell fits'
                         AIC (-2 sum_k n_k log p_k(theta) + 2k with p from the fitted model). delta_AIC_sim and
                         rank_AIC_sim within the dataset (condition x sample x joint) of the folder. Joint keys
                         (<key>-<sample>) use the n_params of the whole joint fit. Note: each model decodes the
                         experimental traces with its own decoder, so n_k (and N) can differ slightly between models.
  Monte-Carlo goodness of fit (parametric bootstrap, per dwell type), over the S' simulations with M_s > 0:
    leave-one-out pmf    p^(-s)_k = (M_k - m_sk + 0.5) / (M - M_s + 0.5 K)
    LL test              LLpe_s = sum_k m_sk log p^(-s)_k / M_s;  LLpe_exp = sum_k n_k log p_k / N
                         p_LL = (1 + #{s: LLpe_s <= LLpe_exp}) / (1 + S')
    KS test              F = cumulative fractions on the grid; KS_exp = max_k |F_exp(k) - F_pooled(k)| with F_pooled
                         from M_k (no pseudocount); KS_s = max_k |F_s(k) - F^(-s)_pooled(k)|
                         p_KS = (1 + #{s: KS_s >= KS_exp}) / (1 + S')
    Small p (e.g. < 0.05) = the experimental dwells are less likely / further from the model's simulations than
    the model's own simulations are; p is limited to >= 1/(1+S').
  coverage               survival(k) = fraction of the dwells of k frames or longer. Over the bins with pooled
                         simulated survival > 1e-3: the fraction of bins in which the experimental survival lies
                         inside [2.5%, 97.5%] quantiles over the S' simulations of the per-simulation survival.
  KS_truth               max_k |F_exp(k) - F_truth(k)|, F_truth from the pooled sim_truth dwells (the simulated
                         reporter paths before decoding), for information only.
Written into <simdir>/dwell_report/ (<simdir> = <RESULTFOLDER>/simulations):
  trace_dwell_fits.csv  one row per key:
    folder, task, key, source_key (the fit key; differs for joint keys), condition, sample, joint, dataset, model,
    config, topology, ntraces, nsim, n_params, n_params_source, events_ON_exp, events_OFF_exp, censored_ON_exp,
    censored_OFF_exp (censored experimental dwells; included unless SG_DWELL_INCLUDE_CENSORED=false), mean_events_ON_sim, mean_events_OFF_sim (M / S),
    LL_ON, LL_OFF, LL, LL_per_event, LL_per_event_ON, LL_per_event_OFF, AIC_sim, delta_AIC_sim, rank_AIC_sim,
    n_models, KS_ON, KS_OFF, p_KS_ON, p_KS_OFF, p_LL_ON, p_LL_OFF, nsim_used_ON, nsim_used_OFF (S'),
    coverage_ON, coverage_OFF, coverage_bins_ON, coverage_bins_OFF, KS_truth_ON, KS_truth_OFF,
    trace_AIC, trace_delta_AIC, trace_rank_AIC, trace_max_rhat (from fig23_fit_table.csv, NA if absent)
  trace_dwell_distributions.csv  one row per key, dwell type (ON/OFF) and one-frame bin (time = k x interval,
    minutes; bins after the last bin holding any dwell are left out):
    folder, key, dttype, time, exp_pdf, exp_cdf, exp_survival,
    sim_mean_<s>, sim_q025_<s>, sim_q975_<s> for <s> = pdf, cdf, survival (mean and 2.5/97.5% quantiles over the
      S' simulations of the per-simulation distribution),
    pooled_pdf, pooled_cdf, pooled_survival (all simulated dwells pooled, no pseudocount),
    truth_pdf, truth_cdf, truth_survival (all sim_truth dwells pooled),
    exp_q025_<s>, exp_q975_<s>: 95% band of the experimental curve, bootstrap over CELLS (cells with a dwell of
      that type; SG_EXP_BOOT replicates [1000], SG_EXP_BOOT_SEED [1234])
  pdf = fraction of the dwells in the bin, cdf = in this bin or earlier, survival = in this bin or later.

Environment: SG_ROOT, SG_REPORT_QUIET=false, SG_CHECK_TRACE_FOLDER (A only).
=#
include(joinpath(@__DIR__, "fig23_common.jl"))          # ROOT, model_spec (no staging happens there)
using DelimitedFiles

const USAGE = "usage: julia --project=\$SG_PROJECT 31_dwell_report.jl RESULTFOLDER [RESULTFOLDER ...] [--dwell | --trace]"
const POSARGS = filter(a -> !startswith(a, "--"), ARGS)
isempty(POSARGS) && error(USAGE)
for a in filter(a -> startswith(a, "--"), ARGS)
    a in ("--dwell", "--trace") || error("unknown option $a; ", USAGE)
end
("--dwell" in ARGS && "--trace" in ARGS) && error("--dwell and --trace exclude each other")
const MODE = "--trace" in ARGS ? :trace : "--dwell" in ARGS ? :dwell : :auto
const PATCH = joinpath(@__DIR__, "stochasticgene_coupled_dwell_patch.jl")
const QUIET = envbool("SG_REPORT_QUIET", false)

resultdir_of(folder) = isabspath(folder) ? folder : joinpath(ROOT, "results", folder)

"Keys of the finished fits of a folder: info_<key>.jld2 together with rates_<key>.txt."
function finished_keys(resultdir)
    isdir(resultdir) || error("results folder not found: $resultdir")
    staged = [String(m[1]) for m in (match(r"^info_(.+)\.jld2$", f) for f in readdir(resultdir)) if m !== nothing]
    keys = sort([k for k in staged if isfile(joinpath(resultdir, "rates_$k.txt"))])
    # review fix: a folder without finished fits used to abort the whole multi-folder report (error);
    # now it is reported and skipped, and staged-but-unfinished fits are counted.
    length(keys) < length(staged) &&
        println("$resultdir: $(length(staged) - length(keys)) of $(length(staged)) staged fits have no rates file yet (unfinished), skipped")
    isempty(keys) && println("$resultdir: no finished fits (info_<key>.jld2 with rates_<key>.txt), folder skipped")
    return keys
end

include(joinpath(@__DIR__, "fig23_trace_dwell.jl"))   # B: trace-fit dwell report (trace_sim_dirs, trace_dwell_report)

# Which analysis each folder gets: B (trace fits) when it has 24_simulate_decode.jl output, else A; or forced.
is_trace_folder(dir) = MODE == :trace || (MODE == :auto && trace_sim_dirs(dir) !== nothing)
const TRACE_FOLDERS = [(folder=f, dir=resultdir_of(f)) for f in POSARGS if is_trace_folder(resultdir_of(f))]
for F in TRACE_FOLDERS
    isdir(F.dir) || error("results folder not found: $(F.dir)")
end

# The patch must be loaded at top level, before any fit is rebuilt: scan the specs first.
const FOLDERS = [(folder=f, dir=resultdir_of(f), keys=finished_keys(resultdir_of(f))) for f in POSARGS
                 if !is_trace_folder(resultdir_of(f))]
const ANY_COUPLED = any(f -> any(k -> !isempty(get(StochasticGene.read_run_spec(joinpath(f.dir, "info_$k.jld2")), :coupling, ())),
                                 f.keys), FOLDERS)
if ANY_COUPLED
    isfile(PATCH) || error("coupled fits found but the patch is missing: $PATCH")
    include(PATCH)
end

"""The dwell types of a fit: the spec's dttype if it is there, else the end of each data file name
(<sample>_<condition>_ON.csv -> ON). fit() drops dttype from the run spec it saves."""
function dwell_types(spec)
    haskey(spec, :dttype) && return String.(collect(spec[:dttype]))
    [String(match(r"_([A-Za-z]+)\.[A-Za-z]+$", basename(string(path)))[1]) for path in spec[:datapath]]
end

const REPORT_RATETYPE = String(strip(envstr("SG_RATETYPE", "median")))
REPORT_RATETYPE in ("ml", "mean", "median", "last") || error("SG_RATETYPE must be ml|mean|median|last, got $(repr(REPORT_RATETYPE))")

"""Data and model of one fit, rebuilt from its run spec with the rates of row `row` ("ml", "mean", "median",
"last") of rates_<key>.txt, as fit(; key) builds them."""
function data_and_model(resultdir, key, spec, row="ml")
    s = merge(StochasticGene.fit_default_spec(), spec)
    rinit = StochasticGene.readrates(joinpath(resultdir, "rates_$key.txt"), StochasticGene.get_row(row))
    all(isfinite, rinit) || error("rates_$key.txt row $row contains NaN/Inf")
    data, model, _ = StochasticGene.make_structures(rinit, s[:datatype], s[:datapath], s[:gene], s[:cell], s[:datacond],
        resultdir, key, s[:fittedparam], s[:fixedeffects], s[:transitions], s[:G], s[:R], s[:S], s[:insertstep],
        s[:coupling], s[:grid], ROOT, s[:maxtime], s[:elongationtime], s[:priormean], s[:priorcv], s[:nalleles],
        s[:onstates], s[:decayrate], s[:splicetype], s[:probfn], s[:noisepriors], s[:hierarchical], row, s[:propcv],
        1, 0, s[:temp], s[:temprna], s[:method], s[:zeromedian], s[:datacol], s[:ejectnumber], s[:yieldfactor],
        s[:trace_specs], s[:dwell_specs]; legacy_dttype=dwell_types(spec))
    return data, model, rinit
end

"Numbers of one row of measures_<key>.txt (empty if absent)."
function measures_row(rows, i)
    length(rows) >= i || return Float64[]
    [something(tryparse(Float64, strip(x)), NaN) for x in split(rows[i], ',')]
end

"""From measures_<key>.txt: loglik (llml), WAIC, WAIC SE (row 1 columns 1, 10, 11), acceptance (row 3),
largest Rhat (row 5), smallest ESS (row 6) and largest |Geweke z| (row 7). NaN where absent."""
function measures(resultdir, key)
    file = joinpath(resultdir, "measures_$key.txt")
    out = (loglik=NaN, waic=NaN, waic_se=NaN, acceptance=NaN, max_rhat=NaN, min_ess=NaN, max_geweke=NaN)
    isfile(file) || return out
    rows = readlines(file)
    r1 = measures_row(rows, 1)
    r3 = measures_row(rows, 3)
    rhat = filter(isfinite, measures_row(rows, 5))
    ess = filter(isfinite, measures_row(rows, 6))
    gew = filter(isfinite, measures_row(rows, 7))
    return (loglik=length(r1) >= 1 ? r1[1] : NaN,
            waic=length(r1) >= 11 ? r1[10] : NaN,
            waic_se=length(r1) >= 11 ? r1[11] : NaN,
            acceptance=length(r3) >= 2 && r3[2] > 0 ? r3[1] / r3[2] : NaN,
            max_rhat=isempty(rhat) ? NaN : maximum(rhat),
            min_ess=isempty(ess) ? NaN : minimum(ess),
            max_geweke=isempty(gew) ? NaN : maximum(abs.(gew)))
end

"Model description from the key/model name (fig23 names), falling back on the spec."
function describe_model(model, spec)
    last_(x) = x isa Tuple || x isa AbstractVector ? x[end] : x
    G, R, S, I = last_(spec[:G]), last_(spec[:R]), last_(spec[:S]), last_(spec[:insertstep])
    topology, targets = "", String[]
    m = match(r"^(\d)(\d)(\d)(\d)([A-Za-z0-9]+)$", model)
    if m !== nothing
        topology = String(m.captures[5])
        try
            ms = model_spec(model)
            targets = ms.targets
        catch
            topology == "gior" && (targets = ["R12"])     # older gior names with splicing etc.
        end
    end
    return (G=G, R=R, S=S, insertstep=I, config="$(R)$(S)$(I)", topology=topology, targets=join(targets, '+'))
end

"(sample, model, condition) from <sample>-dt-<model>-<condition>, else from the data file names."
function parse_key(key, spec)
    m = match(r"^(.+?)-dt-(.+)-([^-]+)$", key)
    m !== nothing && return String(m[1]), String(m[2]), String(m[3])
    parts = split(key, '-')
    file = split(splitext(basename(string(first(spec[:datapath]))))[1], '_')
    return String(file[1]), length(parts) >= 3 ? join(parts[3:end-1], '-') : key,
           length(file) >= 2 ? String(file[2]) : string(get(spec, :datacond, ""))
end

csv(x::AbstractString) = occursin(r"[,\"\n]", x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
csv(x::Integer) = string(x)
csv(x::Real) = isfinite(x) ? string(round(x; sigdigits=10)) : "NA"

# ------------------------------------------------------------------------------------------
# A. ML rates of the dwell fits in trace-fit order with trace-fit labels (rates.csv)
# ------------------------------------------------------------------------------------------
"Rate labels of one unit exactly as StochasticGene writes them (rlabels_GRSM without a reporter: no noise labels)."
unit_labels(transitions, R, S, unit) = vec(String.(StochasticGene.rlabels_GRSM(transitions, R, S, nothing, unit)))
noise_labels(unit) = ["noiseparam$(unit)_$i" for i in 1:4]     # the 4 HMM noise parameters of a trace fit

"""Trace-order entries (trace_label, dwell_index; 0 = noise, no dwell counterpart) of one dwell fit, and the
dwell-fit labels in dwell order. Single unit: identity plus the 4 trace noise parameters. Hidden unit (dwell: unit 1
hidden regime with R = 0, unit 2 promoter): promoter as unit 1 + noise, hidden as unit 2, then the couplings."""
function rate_mapping(spec)
    coupling = get(spec, :coupling, ())
    if isempty(coupling)
        dl = unit_labels(spec[:transitions], spec[:R], spec[:S], Symbol(""))
        return vcat([(l, i) for (i, l) in enumerate(dl)], [(l, 0) for l in noise_labels("")]), dl
    end
    G, R, S, tr = spec[:G], spec[:R], spec[:S], spec[:transitions]
    (length(G) == 2 && R[1] == 0 && R[2] > 0) ||
        error("coupled layout not recognised (expected unit 1 = hidden regime with R = 0, unit 2 = promoter)")
    hidden = unit_labels(tr[1], R[1], S[1], 1)
    promoter = unit_labels(tr[2], R[2], S[2], 2)
    nh, np, nc = length(hidden), length(promoter), length(coupling[2])
    coup = ["Coupling_$j" for j in 1:nc]
    dl = vcat(hidden, promoter, coup)
    trace = vcat([(l, nh + i) for (i, l) in enumerate(unit_labels(tr[2], R[2], S[2], 1))],
                 [(l, 0) for l in noise_labels(1)],
                 [(l, i) for (i, l) in enumerate(unit_labels(tr[1], R[1], S[1], 2))],
                 [(l, nh + np + j) for (j, l) in enumerate(coup)])
    return trace, dl
end

"""rates.csv lines of one dwell fit (key, model, dwell_label, dwell_index, trace_label, trace_index, value_<ratetype>),
after checking the generated dwell labels against the header of rates_<key>.txt."""
function rate_lines(resultdir, key, modelname, spec, rml)
    header = String.(strip.(split(readline(joinpath(resultdir, "rates_$key.txt")), ',')))
    trace, dl = rate_mapping(spec)
    dl == header || error("generated dwell labels $(join(dl, ' ')) differ from the rates file header $(join(header, ' '))")
    length(rml) == length(dl) || error("$(length(rml)) rates for $(length(dl)) labels")
    check_trace_header(key, modelname, first.(trace))
    return [join((csv(key), csv(modelname), j == 0 ? "" : dl[j], j == 0 ? "" : string(j), l, string(i),
                  j == 0 ? "" : csv(Float64(rml[j]))), ',') for (i, (l, j)) in enumerate(trace)]
end

const CHECK_TRACE = envstr("SG_CHECK_TRACE_FOLDER", "")
"SG_CHECK_TRACE_FOLDER: compare the trace labels with the first block of the trace fit's rates file header."
function check_trace_header(key, modelname, labels)
    isempty(CHECK_TRACE) && return
    f = joinpath(resultdir_of(CHECK_TRACE), "rates_" * replace(key, "-dt-" => "-tr-") * ".txt")
    isfile(f) || return
    h = String.(strip.(split(readline(f), ',')))
    block = replace.(h[1:min(length(labels), length(h))], r"^hyper_" => "")
    println("  trace-label check $key vs $(basename(f)): ", block == labels ? "OK" :
            "DIFFERS\n    mapped: $(join(labels, ' '))\n    file:   $(join(block, ' '))")
end

# ------------------------------------------------------------------------------------------
# A. evaluate every dwell-time fit
# ------------------------------------------------------------------------------------------
setkey(r) = (r.source, r.sample, r.condition)
function delta_rank(vals)
    ok = isfinite.(vals)
    best = any(ok) ? minimum(vals[ok]) : NaN
    order = sortperm(vals; by=v -> isfinite(v) ? v : Inf)
    rank = zeros(Int, length(vals))
    for (i, j) in enumerate(order)
        rank[j] = ok[j] ? i : 0
    end
    return vals .- best, rank
end

const HEADER = "folder,analysis,key,source,sample,condition,model,config,topology,hidden_targets,G,R,S,insertstep," *
               "parameters,loglik,AIC,WAIC,WAIC_SE,delta_AIC,delta_WAIC,rank_AIC,rank_WAIC,n_models," *
               "events_ON,events_OFF,KS_ON,KS_OFF,max_rhat,min_ess,max_geweke,converged,convergence_failed,acceptance," *
               "loglik_measures,data,rates_ml,ratetype,loglik_ratetype,rates_ratetype"

"Analysis A: evaluate the dwell-time fits of FOLDERS and write <folder>/dwelltime_report/{fits,distributions,rates}.csv."
function dwell_fit_report(FOLDERS)
    rows = NamedTuple[]
    dists = Dict{String,Vector{String}}()                    # folder => distribution lines
    ratel = Dict{String,Vector{String}}()                    # folder => rates.csv lines
    hist_band = Dict{Any,Any}()                              # data bootstrap band, once per histogram
    for F in FOLDERS
        dists[F.dir] = String[]
        ratel[F.dir] = String[]
        for key in F.keys
            spec = StochasticGene.read_run_spec(joinpath(F.dir, "info_$key.jld2"))
            if get(spec, :datatype, "") != "dwelltime"
                println("skip $key: not a dwell-time fit (datatype $(get(spec, :datatype, "?")))")
                continue
            end
            local data, model, rml, param, ll, predicted, rrt, llrt
            try
                # ML rates: loglik and AIC
                data, model, rml = data_and_model(F.dir, key, spec, "ml")
                # review fix: evaluation moved inside the try, so one fit that cannot be evaluated is skipped
                # instead of aborting the report of every folder
                param = StochasticGene.get_param(model)
                ll = StochasticGene.loglikelihood(param, data, model)[1]
                # SG_RATETYPE rates (median by default): predicted distributions, KS, rates.csv
                data_rt, model_rt, rrt = data_and_model(F.dir, key, spec, REPORT_RATETYPE)
                param_rt = StochasticGene.get_param(model_rt)
                llrt = StochasticGene.loglikelihood(param_rt, data_rt, model_rt)[1]
                predicted = StochasticGene.predictedfn(param_rt, data_rt, model_rt)
                length(predicted) == sum(length, data.DwellTimes) ||
                    error("$key: $(length(predicted)) predicted bins for $(sum(length, data.DwellTimes)) data bins")
            catch err
                println("skip $key: could not rebuild or evaluate the fit: ", sprint(showerror, err))
                continue
            end
            events, ks = Dict{String,Float64}(), Dict{String,Float64}()
            start = 1
            for (i, dttype) in enumerate(data.DTtypes)
                counts = Float64.(data.DwellTimes[i])
                p = Float64.(predicted[start:start+length(counts)-1])
                start += length(counts)
                q = counts ./ sum(counts)
                cq, cp = cumsum(q), cumsum(p)
                sq, sp = reverse(cumsum(reverse(q))), reverse(cumsum(reverse(p)))
                events[dttype] = sum(counts)
                ks[dttype] = maximum(abs.(cq .- cp))
                eb = get!(() -> boot_band_hist(counts), hist_band, (F.dir, string(data.bins[i]), counts))
                for b in eachindex(counts)
                    push!(dists[F.dir], join((csv(F.folder), csv(key), dttype, csv(data.bins[i][b]), csv(q[b]), csv(p[b]),
                                              csv(cq[b]), csv(cp[b]), csv(sq[b]), csv(sp[b]),
                                              csv(eb[1][1][b]), csv(eb[1][2][b]), csv(eb[2][1][b]), csv(eb[2][2][b]),
                                              csv(eb[3][1][b]), csv(eb[3][2][b])), ','))
                end
            end
            sample, modelname, condition = parse_key(key, spec)
            try
                append!(ratel[F.dir], rate_lines(F.dir, key, modelname, spec, rrt))
            catch err
                println("$key: rates.csv rows not written: ", sprint(showerror, err))
            end
            d = describe_model(modelname, spec)
            meas = measures(F.dir, key)
            k = length(param)
            source = basename(dirname(string(first(spec[:datapath]))))
            push!(rows, (folder=F.folder, dir=F.dir, key=key, source=source, sample=sample, condition=condition,
                         model=modelname, d..., parameters=k, loglik=ll, AIC=2k - 2ll, WAIC=meas.waic, WAIC_SE=meas.waic_se,
                         events_ON=get(events, "ON", NaN), events_OFF=get(events, "OFF", NaN),
                         KS_ON=get(ks, "ON", NaN), KS_OFF=get(ks, "OFF", NaN), max_rhat=meas.max_rhat, min_ess=meas.min_ess,
                         max_geweke=meas.max_geweke, conv=convergence_check(meas.max_rhat, meas.min_ess, meas.max_geweke),
                         acceptance=meas.acceptance, loglik_measures=meas.loglik,
                         data=join(string.(spec[:datapath]), ';'), rates_ml=join(csv.(Float64.(rml)), ';'),
                         loglik_rt=llrt, rates_rt=join(csv.(Float64.(rrt)), ';')))
            QUIET || println(rpad(key, 36), " k=", lpad(k, 2), "  loglik ", lpad(round(ll; digits=2), 12),
                             "  AIC ", lpad(round(2k - 2ll; digits=2), 12), "  WAIC ", lpad(round(meas.waic; digits=2), 12),
                             "  KS ON/OFF ", round(get(ks, "ON", NaN); digits=4), "/", round(get(ks, "OFF", NaN); digits=4))
        end
    end
    isempty(rows) && error("no dwell-time fits could be evaluated in $(join(getfield.(FOLDERS, :folder), ", "))")

    # ------------------------------------------------------------------------------------------
    # deltas and ranks within each set of histograms (source x sample x condition)
    # ------------------------------------------------------------------------------------------
    delta = Dict{Int,NTuple{4,Any}}()
    nset = Dict{Int,Int}()
    for s in unique(setkey.(rows))
        idx = findall(r -> setkey(r) == s, rows)
        dA, rA = delta_rank([rows[i].AIC for i in idx])
        dW, rW = delta_rank([rows[i].WAIC for i in idx])
        for (j, i) in enumerate(idx)
            delta[i] = (dA[j], dW[j], rA[j], rW[j])
            nset[i] = length(idx)
        end
    end

    for F in FOLDERS
        idx = findall(r -> r.dir == F.dir, rows)
        isempty(idx) && (println("no dwell-time fits evaluated in $(F.dir)"); continue)
        sort!(idx; by=i -> (setkey(rows[i])..., delta[i][3] == 0 ? typemax(Int) : delta[i][3]))
        out = mkpath(joinpath(F.dir, "dwelltime_report"))
        open(joinpath(out, "fits.csv"), "w") do io
            println(io, HEADER)
            for i in idx
                r = rows[i]
                dA, dW, rA, rW = delta[i]
                println(io, join((csv(r.folder), "dwelltime", csv(r.key), csv(r.source), csv(r.sample), csv(r.condition),
                                  csv(r.model), csv(r.config), csv(r.topology), csv(r.targets), csv(r.G), csv(r.R), csv(r.S),
                                  csv(r.insertstep), csv(r.parameters), csv(r.loglik), csv(r.AIC), csv(r.WAIC), csv(r.WAIC_SE),
                                  csv(dA), csv(dW), rA == 0 ? "NA" : string(rA), rW == 0 ? "NA" : string(rW), string(nset[i]),
                                  csv(r.events_ON), csv(r.events_OFF), csv(r.KS_ON), csv(r.KS_OFF), csv(r.max_rhat),
                                  csv(r.min_ess), csv(r.max_geweke), string(r.conv[1]), csv(r.conv[2]), csv(r.acceptance), csv(r.loglik_measures), csv(r.data), csv(r.rates_ml),
                                  REPORT_RATETYPE, csv(r.loglik_rt), csv(r.rates_rt)), ','))
            end
        end
        open(joinpath(out, "distributions.csv"), "w") do io
            println(io, "folder,key,dttype,time,data_pdf,model_pdf,data_cdf,model_cdf,data_survival,model_survival,",
                    "data_q025_pdf,data_q975_pdf,data_q025_cdf,data_q975_cdf,data_q025_survival,data_q975_survival")
            foreach(l -> println(io, l), dists[F.dir])
        end
        open(joinpath(out, "rates.csv"), "w") do io
            println(io, "key,model,dwell_label,dwell_index,trace_label,trace_index,value_$(REPORT_RATETYPE)")
            foreach(l -> println(io, l), ratel[F.dir])
        end
        println("wrote ", joinpath(out, "fits.csv"), " (", length(idx), " fits), distributions.csv and rates.csv")
    end

    # Best model of every set (by AIC), for a quick look.
    println("\nbest by AIC within each set of histograms:")
    for s in sort(unique(setkey.(rows)))
        idx = findall(r -> setkey(r) == s, rows)
        i = idx[argmin([delta[j][3] == 0 ? typemax(Int) : delta[j][3] for j in idx])]
        nc = count(j -> !rows[j].conv[1], idx)
        println("  ", rpad(join(s, '/'), 28), rpad(rows[i].model, 16), " AIC ", round(rows[i].AIC; digits=1),
                "  (", length(idx), " models", nc > 0 ? ", $nc not converged" : "", ")")
    end
end   # dwell_fit_report

# ------------------------------------------------------------------------------------------
# run: A for the dwell-time-fit folders, B for the trace-fit folders (separate outputs)
# ------------------------------------------------------------------------------------------
isempty(FOLDERS) || dwell_fit_report(FOLDERS)
if !isempty(TRACE_FOLDERS)
    isempty(FOLDERS) || println("\n==== trace fits: dwells of the decoded experiment vs the simulations ====")
    trace_dwell_report(TRACE_FOLDERS; quiet=QUIET)
end
