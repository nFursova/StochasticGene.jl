#=
Report of the ON/OFF dwell-time fits (30_stage_dwell_expanded.jl, also older dwell folders):
data against the fitted models, and the models ranked within each set of histograms.
Extends dwelltime_report.jl to the expanded model set and to the coupled hidden-unit fits.

    julia --project=$SG_PROJECT 31_dwell_report.jl RESULTFOLDER [RESULTFOLDER ...]

RESULTFOLDER: a results folder under $SG_ROOT/results (default root /data/Larsonlab/Nadya/StochasticGene) or an
absolute path. Every fit with info_<key>.jld2 and rates_<key>.txt is rebuilt from its saved run spec with its
maximum-likelihood rates (rates file row 1, "ml"), exactly as fit(; key) builds it, and evaluated with
StochasticGene's own dwell-time likelihood. Hidden-unit (coupled) fits are rebuilt with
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
    max_rhat, min_ess, acceptance (accepted / total proposals), from measures_<key>.txt
    loglik_measures (largest log-likelihood recorded by the sampler; equals loglik up to rounding)
    data (the histogram files), rates_ml (all ML rates, ';'-separated, tied rates included)
  distributions.csv  one row per fit, dwell type and bin:
    folder, key, dttype, time, data_pdf, model_pdf, data_cdf, model_cdf, data_survival, model_survival
    (pdf = probability of the bin; cdf = fraction in this bin or earlier; survival = fraction in this bin or
    later, i.e. 1 - cdf + pdf)

Rows with max_rhat above 1.1 are not converged: their AIC/WAIC are not reliable yet.
Environment: SG_ROOT, SG_REPORT_QUIET=false.
=#
include(joinpath(@__DIR__, "fig23_common.jl"))          # ROOT, model_spec (no staging happens there)
using DelimitedFiles

isempty(ARGS) && error("usage: julia --project=\$SG_PROJECT 31_dwell_report.jl RESULTFOLDER [RESULTFOLDER ...]")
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

# The patch must be loaded at top level, before any fit is rebuilt: scan the specs first.
const FOLDERS = [(folder=f, dir=resultdir_of(f), keys=finished_keys(resultdir_of(f))) for f in ARGS]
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

"""Data and model of one fit, rebuilt from its run spec with the maximum-likelihood rates (rates file row "ml"),
as fit(; key) builds them."""
function data_and_model(resultdir, key, spec)
    s = merge(StochasticGene.fit_default_spec(), spec)
    rinit = StochasticGene.readrates(joinpath(resultdir, "rates_$key.txt"), StochasticGene.get_row("ml"))
    data, model, _ = StochasticGene.make_structures(rinit, s[:datatype], s[:datapath], s[:gene], s[:cell], s[:datacond],
        resultdir, key, s[:fittedparam], s[:fixedeffects], s[:transitions], s[:G], s[:R], s[:S], s[:insertstep],
        s[:coupling], s[:grid], ROOT, s[:maxtime], s[:elongationtime], s[:priormean], s[:priorcv], s[:nalleles],
        s[:onstates], s[:decayrate], s[:splicetype], s[:probfn], s[:noisepriors], s[:hierarchical], "ml", s[:propcv],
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
largest Rhat (row 5) and smallest ESS (row 6). NaN where absent."""
function measures(resultdir, key)
    file = joinpath(resultdir, "measures_$key.txt")
    out = (loglik=NaN, waic=NaN, waic_se=NaN, acceptance=NaN, max_rhat=NaN, min_ess=NaN)
    isfile(file) || return out
    rows = readlines(file)
    r1 = measures_row(rows, 1)
    r3 = measures_row(rows, 3)
    rhat = filter(isfinite, measures_row(rows, 5))
    ess = filter(isfinite, measures_row(rows, 6))
    return (loglik=length(r1) >= 1 ? r1[1] : NaN,
            waic=length(r1) >= 11 ? r1[10] : NaN,
            waic_se=length(r1) >= 11 ? r1[11] : NaN,
            acceptance=length(r3) >= 2 && r3[2] > 0 ? r3[1] / r3[2] : NaN,
            max_rhat=isempty(rhat) ? NaN : maximum(rhat),
            min_ess=isempty(ess) ? NaN : minimum(ess))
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
# evaluate every fit
# ------------------------------------------------------------------------------------------
rows = NamedTuple[]
dists = Dict{String,Vector{String}}()                    # folder => distribution lines
for F in FOLDERS
    dists[F.dir] = String[]
    for key in F.keys
        spec = StochasticGene.read_run_spec(joinpath(F.dir, "info_$key.jld2"))
        if get(spec, :datatype, "") != "dwelltime"
            println("skip $key: not a dwell-time fit (datatype $(get(spec, :datatype, "?")))")
            continue
        end
        local data, model, rml, param, ll, predicted
        try
            data, model, rml = data_and_model(F.dir, key, spec)
            # review fix: evaluation moved inside the try, so one fit that cannot be evaluated is skipped
            # instead of aborting the report of every folder
            param = StochasticGene.get_param(model)
            ll = StochasticGene.loglikelihood(param, data, model)[1]
            predicted = StochasticGene.predictedfn(param, data, model)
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
            for b in eachindex(counts)
                push!(dists[F.dir], join((csv(F.folder), csv(key), dttype, csv(data.bins[i][b]), csv(q[b]), csv(p[b]),
                                          csv(cq[b]), csv(cp[b]), csv(sq[b]), csv(sp[b])), ','))
            end
        end
        sample, modelname, condition = parse_key(key, spec)
        d = describe_model(modelname, spec)
        meas = measures(F.dir, key)
        k = length(param)
        source = basename(dirname(string(first(spec[:datapath]))))
        push!(rows, (folder=F.folder, dir=F.dir, key=key, source=source, sample=sample, condition=condition,
                     model=modelname, d..., parameters=k, loglik=ll, AIC=2k - 2ll, WAIC=meas.waic, WAIC_SE=meas.waic_se,
                     events_ON=get(events, "ON", NaN), events_OFF=get(events, "OFF", NaN),
                     KS_ON=get(ks, "ON", NaN), KS_OFF=get(ks, "OFF", NaN), max_rhat=meas.max_rhat, min_ess=meas.min_ess,
                     acceptance=meas.acceptance, loglik_measures=meas.loglik,
                     data=join(string.(spec[:datapath]), ';'), rates_ml=join(csv.(Float64.(rml)), ';')))
        QUIET || println(rpad(key, 36), " k=", lpad(k, 2), "  loglik ", lpad(round(ll; digits=2), 12),
                         "  AIC ", lpad(round(2k - 2ll; digits=2), 12), "  WAIC ", lpad(round(meas.waic; digits=2), 12),
                         "  KS ON/OFF ", round(get(ks, "ON", NaN); digits=4), "/", round(get(ks, "OFF", NaN); digits=4))
    end
end
isempty(rows) && error("no dwell-time fits could be evaluated in $(join(ARGS, ", "))")

# ------------------------------------------------------------------------------------------
# deltas and ranks within each set of histograms (source x sample x condition)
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

const HEADER = "folder,analysis,key,source,sample,condition,model,config,topology,hidden_targets,G,R,S,insertstep," *
               "parameters,loglik,AIC,WAIC,WAIC_SE,delta_AIC,delta_WAIC,rank_AIC,rank_WAIC,n_models," *
               "events_ON,events_OFF,KS_ON,KS_OFF,max_rhat,min_ess,acceptance,loglik_measures,data,rates_ml"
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
                              csv(r.min_ess), csv(r.acceptance), csv(r.loglik_measures), csv(r.data), csv(r.rates_ml)), ','))
        end
    end
    open(joinpath(out, "distributions.csv"), "w") do io
        println(io, "folder,key,dttype,time,data_pdf,model_pdf,data_cdf,model_cdf,data_survival,model_survival")
        foreach(l -> println(io, l), dists[F.dir])
    end
    println("wrote ", joinpath(out, "fits.csv"), " (", length(idx), " fits) and distributions.csv")
end

# Best model of every set (by AIC), for a quick look.
println("\nbest by AIC within each set of histograms:")
for s in sort(unique(setkey.(rows)))
    idx = findall(r -> setkey(r) == s, rows)
    i = idx[argmin([delta[j][3] == 0 ? typemax(Int) : delta[j][3] for j in idx])]
    nc = count(j -> rows[j].max_rhat > 1.1, idx)
    println("  ", rpad(join(s, '/'), 28), rpad(rows[i].model, 16), " AIC ", round(rows[i].AIC; digits=1),
            "  (", length(idx), " models", nc > 0 ? ", $nc with max Rhat > 1.1" : "", ")")
end
