# fig23_trace_dwell.jl -- ON/OFF dwell times of the TRACE fits against their simulations (helper of
# 31_dwell_report.jl; included, never run on its own). Reads the per-key outputs of 24_simulate_decode.jl
# (<folder>/simulations/<key>/rows_<key>.csv.gz + meta_<key>.toml) and writes
# <folder>/simulations/dwell_report/trace_dwell_fits.csv and trace_dwell_distributions.csv.
# The metrics are defined in the header of 31_dwell_report.jl.
#
# Needs from the including script: csv(x) (CSV cell formatting) and delta_rank(vals).

const TD_STATS = StochasticGene.Statistics
const TD_PSEUDO = 0.5           # pseudocount per one-frame bin of the pooled simulated pmf
const TD_SURVMIN = 1e-3         # band coverage: bins where the pooled simulated survival exceeds this
const TD_DTTYPES = ("ON", "OFF")
# Censored dwells (touching the first or last frame) are used by default, like every run in the dwell-time
# histograms; the simulations have the same trace lengths, so they are censored in the same way.
const TD_INCLUDE_CENSORED = envbool("SG_DWELL_INCLUDE_CENSORED", true)
# 95% bootstrap band of the experimental curves, as in your R plotting scripts: trace fits resample CELLS
# (the dwells of one cell are not independent); dwell-time histograms carry no cell identity, so they
# resample individual dwells. Pointwise 2.5 / 97.5% quantiles, fixed seed.
const TD_BOOT = envint("SG_EXP_BOOT", 1000)
const TD_BOOT_SEED = envint("SG_EXP_BOOT_SEED", 1234)
using Random

"pdf, cdf, survival (in this bin or later) of a count vector; NaN when empty."
function boot_curves!(P, Cc, Sv, b, tot)
    n = sum(tot)
    if n > 0
        p = tot ./ n
        P[:, b] = p; Cc[:, b] = cumsum(p); Sv[:, b] = reverse(cumsum(reverse(p)))
    else
        P[:, b] .= NaN; Cc[:, b] .= NaN; Sv[:, b] .= NaN
    end
end

"Pointwise 2.5% and 97.5% quantiles over the finite bootstrap replicates (columns)."
function boot_quantiles(X)
    K = size(X, 1)
    lo, hi = fill(NaN, K), fill(NaN, K)
    for k in 1:K
        v = filter(isfinite, X[k, :])
        isempty(v) && continue
        lo[k] = TD_STATS.quantile(v, 0.025); hi[k] = TD_STATS.quantile(v, 0.975)
    end
    lo, hi
end

"""Cell bootstrap: `C` is K x cells (dwell counts of each cell in one-frame bins); cells without a dwell of
this type are left out (as split(durations, Track) in the R scripts). Returns ((lo, hi) of pdf, cdf, survival)."""
function boot_band_cells(C::AbstractMatrix{<:Real}; B=TD_BOOT, seed=TD_BOOT_SEED)
    K = size(C, 1)
    cols = [j for j in axes(C, 2) if sum(@view C[:, j]) > 0]
    U = length(cols)
    (U == 0 || B < 2) && return ntuple(_ -> (fill(NaN, K), fill(NaN, K)), 3)
    rng = MersenneTwister(seed)
    P, Cc, Sv = (Matrix{Float64}(undef, K, B) for _ in 1:3)
    tot = zeros(K)
    for b in 1:B
        fill!(tot, 0.0)
        for _ in 1:U
            @views tot .+= C[:, cols[rand(rng, 1:U)]]
        end
        boot_curves!(P, Cc, Sv, b, tot)
    end
    (boot_quantiles(P), boot_quantiles(Cc), boot_quantiles(Sv))
end

"Dwell bootstrap of a histogram (counts per bin): N dwells resampled with replacement."
function boot_band_hist(counts::AbstractVector{<:Real}; B=TD_BOOT, seed=TD_BOOT_SEED)
    K = length(counts)
    c = round.(Int, counts)
    N = sum(c)
    (N == 0 || B < 2) && return ntuple(_ -> (fill(NaN, K), fill(NaN, K)), 3)
    cum = cumsum(c)
    rng = MersenneTwister(seed)
    P, Cc, Sv = (Matrix{Float64}(undef, K, B) for _ in 1:3)
    tot = zeros(K)
    for b in 1:B
        fill!(tot, 0.0)
        for _ in 1:N
            tot[searchsortedfirst(cum, rand(rng, 1:N))] += 1
        end
        boot_curves!(P, Cc, Sv, b, tot)
    end
    (boot_quantiles(P), boot_quantiles(Cc), boot_quantiles(Sv))
end

"Simulation subfolder names of 24_simulate_decode.jl: `simulations` (current) and `fig23_sim` (earlier runs)."
const SIM_SUBDIRS = ("simulations", "fig23_sim")

"""(simdir, resultdir) of a trace-fit folder: <dir>/simulations (or <dir>/fig23_sim), or <dir> itself when it holds per-key output
folders (<key>/meta_<key>.toml), e.g. a simulations folder or an SG_OUTDIR of 24. `nothing` otherwise."""
function trace_sim_dirs(dir)
    isdir(dir) || return nothing
    for name in SIM_SUBDIRS
        sim = joinpath(dir, name)
        isdir(sim) && return (simdir=sim, resultdir=dir)
    end
    any(d -> isfile(joinpath(dir, d, "meta_$d.toml")), readdir(dir)) &&
        return (simdir=dir, resultdir=basename(rstrip(dir, '/')) in SIM_SUBDIRS ? dirname(rstrip(dir, '/')) : "")
    return nothing
end

"Finished keys of a sim folder: <key>/meta_<key>.toml (written last by 24) and rows_<key>.csv(.gz)."
function finished_sim_keys(simdir)
    out = Tuple{String,String}[]
    for d in sort(readdir(simdir))
        isfile(joinpath(simdir, d, "meta_$d.toml")) || continue
        f = joinpath(simdir, d, "rows_$d.csv.gz")
        isfile(f) || (f = joinpath(simdir, d, "rows_$d.csv"))
        isfile(f) ? push!(out, (d, f)) : println("skip $d: meta but no rows file")
    end
    return out
end

"Fields of one CSV line, honouring double quotes."
function td_splitcsv(l::AbstractString)
    out = String[]; buf = IOBuffer(); q = false
    cs = collect(l); i = 1
    while i <= length(cs)
        c = cs[i]
        if q
            if c == '"' && i < length(cs) && cs[i+1] == '"'
                write(buf, '"'); i += 1
            elseif c == '"'
                q = false
            else
                write(buf, c)
            end
        elseif c == '"'
            q = true
        elseif c == ','
            push!(out, String(take!(buf)))
        else
            write(buf, c)
        end
        i += 1
    end
    push!(out, String(take!(buf)))
    return out
end

"fig23_fit_table.csv of a result folder (23_fit_table.jl) as key => row Dict; empty if absent."
function read_fit_table(resultdir)
    f = joinpath(resultdir, "fig23_fit_table.csv")
    (isempty(resultdir) || !isfile(f)) && return Dict{String,Dict{String,String}}()
    lines = readlines(f)
    hdr = td_splitcsv(lines[1])
    out = Dict{String,Dict{String,String}}()
    for l in lines[2:end]
        isempty(l) && continue
        r = Dict(zip(hdr, td_splitcsv(l)))
        haskey(r, "key") && (out[r["key"]] = r)
    end
    return out
end

td_num(d, k) = (v = tryparse(Float64, get(d, k, "")); v === nothing ? NaN : v)

"Number of fitted parameters: fig23_fit_table.csv (n_params), else measures_<key>.txt row 1 column 4."
function n_params_of(fittable, resultdirs, source_key)
    haskey(fittable, source_key) && isfinite(td_num(fittable[source_key], "n_params")) &&
        return td_num(fittable[source_key], "n_params"), "fit_table"
    for dir in resultdirs
        f = joinpath(dir, "measures_$source_key.txt")
        (isempty(dir) || !isfile(f)) && continue
        r1 = split(readline(f), ',')
        length(r1) >= 4 && (v = tryparse(Float64, strip(r1[4]))) !== nothing && return v, "measures"
    end
    return NaN, "NA"
end

"""Dwell counts (censored included unless SG_DWELL_INCLUDE_CENSORED=false) in one-frame bins 1..K, streamed from a rows file (gzip -dc for .gz):
experimental (sim 0) as a K-vector, sim_decoded and sim_truth as K x nsim matrices, per dwell type. Without
sim_decoded rows (current 24_simulate_decode.jl: simulated reporter counts only) the first is sim_truth."""
function read_dwell_counts(file, K, dt, nsim)
    expc = Dict(t => zeros(Int, K) for t in TD_DTTYPES)
    expcell = Dict(t => Dict{String,Vector{Int}}() for t in TD_DTTYPES)   # experimental counts per cell
    dec = Dict(t => zeros(Int, K, nsim) for t in TD_DTTYPES)
    tru = Dict(t => zeros(Int, K, nsim) for t in TD_DTTYPES)
    ncens = Dict(t => 0 for t in TD_DTTYPES)
    nout = 0
    lines = endswith(file, ".gz") ? eachline(`gzip -dc $file`) : eachline(file)
    first = true
    for line in lines
        if first
            startswith(line, "task,condition,sample,model,key,sim,cell,source,observable,statistic") ||
                error("$file: header is not the long-row schema")
            first = false; continue
        end
        occursin(",dwell,", line) || continue
        f = split(line, ',')
        length(f) == 13 && f[10] == "dwell" || continue
        dttype = f[9] == "on" ? "ON" : f[9] == "off" ? "OFF" : continue
        if f[13] == "true"
            f[8] == "experimental" && (ncens[dttype] += 1)
            TD_INCLUDE_CENSORED || continue
        end
        k = round(Int, parse(Float64, f[12]) / dt)
        if !(1 <= k <= K)
            nout += 1; continue
        end
        src = f[8]
        if src == "experimental"
            expc[dttype][k] += 1
            get!(() -> zeros(Int, K), expcell[dttype], String(f[7]))[k] += 1
        elseif src == "sim_decoded" || src == "sim_truth"
            s = parse(Int, f[6])
            1 <= s <= nsim || error("$file: sim $s outside 1:$nsim")
            (src == "sim_decoded" ? dec : tru)[dttype][k, s] += 1
        end
    end
    nout > 0 && println("  $(basename(file)): $nout dwells longer than $K frames ignored")
    # 24_simulate_decode.jl now simulates reporter counts only (no decoded simulations): the simulated
    # dwells (sim_truth) are then the simulations the experiment is compared with, and the separate
    # "truth" curves / KS_truth (truth before decoding) do not apply (left NaN)
    if all(t -> sum(dec[t]) == 0, TD_DTTYPES)
        dec = tru
        tru = Dict(t => zeros(Int, K, nsim) for t in TD_DTTYPES)
    end
    cellmat = Dict(t => (isempty(expcell[t]) ? zeros(Int, K, 0) : reduce(hcat, values(expcell[t]))) for t in TD_DTTYPES)
    return expc, dec, tru, ncens, cellmat
end

pdf_cdf_surv(c::AbstractVector) = (n = sum(c); p = n > 0 ? c ./ n : fill(NaN, length(c));
                                   (p, cumsum(p), reverse(cumsum(reverse(p)))))

"""All metrics of one dwell type: experimental counts n (K), sim_decoded counts m (K x S), sim_truth
counts t (K x S). See the header of 31_dwell_report.jl for the definitions."""
function dwell_metrics(n::Vector{Int}, m::Matrix{Int}, t::Matrix{Int})
    K, S = size(m)
    N = sum(n)
    Ms = vec(sum(m; dims=1)); Mk = vec(sum(m; dims=2)); M = sum(Mk)
    p = (Mk .+ TD_PSEUDO) ./ (M + TD_PSEUDO * K)                 # pooled pmf with pseudocount
    LL = sum(n[k] * log(p[k]) for k in 1:K if n[k] > 0; init=0.0)
    LLpe = N > 0 ? LL / N : NaN
    pe, ce, se = pdf_cdf_surv(n)
    pp, cp, sp = pdf_cdf_surv(Mk)                                 # pooled sims, no pseudocount
    KS = N > 0 && M > 0 ? maximum(abs.(ce .- cp)) : NaN
    # leave-one-out reference distribution of the per-event log likelihood and of KS
    LLs, KSs = Float64[], Float64[]
    for s in 1:S
        Ms[s] > 0 || continue
        Mk_ = Mk .- m[:, s]; M_ = M - Ms[s]
        M_ > 0 || continue
        p_ = (Mk_ .+ TD_PSEUDO) ./ (M_ + TD_PSEUDO * K)
        push!(LLs, sum(m[k, s] * log(p_[k]) for k in 1:K if m[k, s] > 0; init=0.0) / Ms[s])
        push!(KSs, maximum(abs.(cumsum(m[:, s]) ./ Ms[s] .- cumsum(Mk_) ./ M_)))
    end
    Sv = length(LLs)
    pLL = N > 0 && Sv > 0 ? (1 + count(<=(LLpe), LLs)) / (1 + Sv) : NaN
    pKS = N > 0 && Sv > 0 ? (1 + count(>=(KS), KSs)) / (1 + Sv) : NaN
    # per-simulation pdf / cdf / survival: mean and 2.5-97.5% band over the simulations with events
    valid = findall(>(0), Ms)
    P = m[:, valid] ./ reshape(Ms[valid], 1, :)
    C = cumsum(P; dims=1)
    SU = reverse(cumsum(reverse(P; dims=1); dims=1); dims=1)
    band(X) = isempty(valid) ? (fill(NaN, K), fill(NaN, K), fill(NaN, K)) :
              ([TD_STATS.mean(X[k, :]) for k in 1:K], [TD_STATS.quantile(X[k, :], 0.025) for k in 1:K],
               [TD_STATS.quantile(X[k, :], 0.975) for k in 1:K])
    bp, bc, bs = band(P), band(C), band(SU)
    bins = findall(>(TD_SURVMIN), sp)
    tol = 1e-12
    coverage = N > 0 && !isempty(valid) && !isempty(bins) ?
               count(k -> bs[2][k] - tol <= se[k] <= bs[3][k] + tol, bins) / length(bins) : NaN
    Tk = vec(sum(t; dims=2))
    pt, ct, st = pdf_cdf_surv(Tk)
    KSt = N > 0 && sum(Tk) > 0 ? maximum(abs.(ce .- ct)) : NaN
    return (N=N, mean_events_sim=S > 0 ? M / S : NaN, LL=LL, LLpe=LLpe, KS=KS, pKS=pKS, pLL=pLL,
            coverage=coverage, coverage_bins=length(bins), KS_truth=KSt, nsim_used=Sv,
            exp=(pe, ce, se), pooled=(pp, cp, sp), truth=(pt, ct, st), band=(bp, bc, bs))
end

"Model name -> (config, topology), e.g. 3403hR12 -> (403, hR12)."
function td_model_parts(model)
    mm = match(r"^(\d)(\d)(\d)(\d)([A-Za-z0-9]+)$", model)
    mm === nothing ? ("", "") : (mm[2] * mm[3] * mm[4], String(mm[5]))
end

"""Trace-fit dwell report of one or more trace-fit folders; each folder's outputs are written into
<simdir>/dwell_report/. Ranks are within (folder, condition, sample, joint)."""
function trace_dwell_report(folders; quiet=false)
    for F in folders
        dirs = trace_sim_dirs(F.dir)
        dirs === nothing && (println("$(F.dir): no simulations output of 24_simulate_decode.jl, skipped"); continue)
        keys_ = finished_sim_keys(dirs.simdir)
        isempty(keys_) && (println("$(dirs.simdir): no finished keys (meta_<key>.toml + rows_<key>.csv.gz), skipped"); continue)
        fittable = read_fit_table(dirs.resultdir)
        isempty(fittable) && println("$(dirs.resultdir): no fig23_fit_table.csv (run 23_fit_table.jl for the trace-fit ",
                                     "AIC columns); n_params from measures_<key>.txt")
        rows = NamedTuple[]
        dists = String[]
        for (key, file) in keys_
            t0 = time()
            meta = StochasticGene.TOML.parsefile(joinpath(dirs.simdir, key, "meta_$key.toml"))
            dt = Float64(get(meta, "interval_min", INTERVAL))
            K = Int(get(meta, "frames_max", 0))
            nsim = Int(get(meta, "nsim", 0))
            (K > 0 && nsim > 0) || (println("skip $key: meta has no frames_max / nsim"); continue)
            local counts
            try
                counts = read_dwell_counts(file, K, dt, nsim)
            catch err
                println("skip $key: ", sprint(showerror, err)); continue
            end
            expc, dec, tru, ncens, cellmat = counts
            met = Dict(t => dwell_metrics(expc[t], dec[t], tru[t]) for t in TD_DTTYPES)
            eband = Dict(t => boot_band_cells(cellmat[t]) for t in TD_DTTYPES)   # experimental 95% cell bootstrap
            source_key = string(get(meta, "source_key", key))
            resultdirs = unique(filter(!isempty, [dirs.resultdir, string(get(meta, "resultfolder", ""))]))
            np, npsrc = n_params_of(fittable, resultdirs, source_key)
            LL = met["ON"].LL + met["OFF"].LL
            ev = met["ON"].N + met["OFF"].N
            model = string(get(meta, "model", ""))
            config, topology = td_model_parts(model)
            ft = get(fittable, source_key, Dict{String,String}())
            joint = occursin("-trs-", source_key)
            push!(rows, (folder=F.folder, task=string(get(meta, "task", "")), key=key, source_key=source_key,
                         condition=string(get(meta, "condition", "")), sample=string(get(meta, "sample", "")),
                         joint=joint, model=model, config=config, topology=topology, ntraces=get(meta, "ntraces", 0),
                         nsim=nsim, n_params=np, n_params_source=npsrc, met=met, ncens=ncens, LL=LL, events=ev,
                         LLpe=ev > 0 ? LL / ev : NaN, AIC=-2LL + 2np,
                         trace_AIC=td_num(ft, "AIC"), trace_delta_AIC=td_num(ft, "delta_AIC"),
                         trace_rank_AIC=td_num(ft, "rank_AIC"), trace_max_rhat=td_num(ft, "max_rhat"),
                         trace_converged=get(ft, "converged", "NA"), trace_convergence_failed=get(ft, "convergence_failed", "")))
            # distributions, trimmed after the last bin with any dwell (beyond it pdf 0, cdf 1, survival 0)
            kmax = maximum(t -> something(findlast(>(0), vec(sum(dec[t]; dims=2)) .+ expc[t] .+ vec(sum(tru[t]; dims=2))), 1),
                           TD_DTTYPES)
            for t in TD_DTTYPES, k in 1:kmax
                M = met[t]
                vals = (M.exp[1][k], M.exp[2][k], M.exp[3][k],
                        M.band[1][1][k], M.band[1][2][k], M.band[1][3][k],
                        M.band[2][1][k], M.band[2][2][k], M.band[2][3][k],
                        M.band[3][1][k], M.band[3][2][k], M.band[3][3][k],
                        M.pooled[1][k], M.pooled[2][k], M.pooled[3][k],
                        M.truth[1][k], M.truth[2][k], M.truth[3][k],
                        eband[t][1][1][k], eband[t][1][2][k], eband[t][2][1][k], eband[t][2][2][k],
                        eband[t][3][1][k], eband[t][3][2][k])
                push!(dists, join((csv(F.folder), csv(key), t, csv(k * dt), csv.(vals)...), ','))
            end
            quiet || println(rpad(key, 44), " LL ", lpad(round(LL; digits=2), 10), "  AIC_sim ", lpad(round(-2LL + 2np; digits=1), 9),
                             "  KS ON/OFF ", round(met["ON"].KS; digits=3), "/", round(met["OFF"].KS; digits=3),
                             "  p_KS ", round(met["ON"].pKS; digits=3), "/", round(met["OFF"].pKS; digits=3),
                             "  ($(round(time() - t0; digits=1)) s)")
        end
        isempty(rows) && (println("$(dirs.simdir): no key could be evaluated"); continue)
        # deltas and ranks within dataset = condition x sample x joint, within this folder
        dsk(r) = (r.condition, r.sample, r.joint)
        delta = Dict{Int,Tuple{Float64,Int,Int}}()
        for s in unique(dsk.(rows))
            idx = findall(r -> dsk(r) == s, rows)
            d, rk = delta_rank([rows[i].AIC for i in idx])
            for (j, i) in enumerate(idx)
                delta[i] = (d[j], rk[j], length(idx))
            end
        end
        order = sort(collect(eachindex(rows)); by=i -> (dsk(rows[i])..., delta[i][2] == 0 ? typemax(Int) : delta[i][2]))
        out = mkpath(joinpath(dirs.simdir, "dwell_report"))
        open(joinpath(out, "trace_dwell_fits.csv"), "w") do io
            println(io, "folder,task,key,source_key,condition,sample,joint,dataset,model,config,topology,ntraces,nsim,",
                    "n_params,n_params_source,events_ON_exp,events_OFF_exp,censored_ON_exp,censored_OFF_exp,",
                    "mean_events_ON_sim,mean_events_OFF_sim,LL_ON,LL_OFF,LL,LL_per_event,LL_per_event_ON,LL_per_event_OFF,",
                    "AIC_sim,delta_AIC_sim,rank_AIC_sim,n_models,KS_ON,KS_OFF,p_KS_ON,p_KS_OFF,p_LL_ON,p_LL_OFF,",
                    "nsim_used_ON,nsim_used_OFF,coverage_ON,coverage_OFF,coverage_bins_ON,coverage_bins_OFF,",
                    "KS_truth_ON,KS_truth_OFF,trace_AIC,trace_delta_AIC,trace_rank_AIC,trace_max_rhat,trace_converged,",
                    "trace_convergence_failed")
            for i in order
                r = rows[i]; on, off = r.met["ON"], r.met["OFF"]
                d, rk, nm = delta[i]
                dataset = "$(r.condition)/$(r.sample)" * (r.joint ? "/joint" : "")
                println(io, join((csv(r.folder), csv(r.task), csv(r.key), csv(r.source_key), csv(r.condition), csv(r.sample),
                                  string(r.joint), csv(dataset), csv(r.model), csv(r.config), csv(r.topology), csv(r.ntraces),
                                  csv(r.nsim), isfinite(r.n_params) ? string(round(Int, r.n_params)) : "NA", r.n_params_source, csv(on.N), csv(off.N),
                                  csv(r.ncens["ON"]), csv(r.ncens["OFF"]), csv(on.mean_events_sim), csv(off.mean_events_sim),
                                  csv(on.LL), csv(off.LL), csv(r.LL), csv(r.LLpe), csv(on.LLpe), csv(off.LLpe),
                                  csv(r.AIC), csv(d), rk == 0 ? "NA" : string(rk), string(nm),
                                  csv(on.KS), csv(off.KS), csv(on.pKS), csv(off.pKS), csv(on.pLL), csv(off.pLL),
                                  csv(on.nsim_used), csv(off.nsim_used), csv(on.coverage), csv(off.coverage),
                                  csv(on.coverage_bins), csv(off.coverage_bins), csv(on.KS_truth), csv(off.KS_truth),
                                  csv(r.trace_AIC), csv(r.trace_delta_AIC), csv(r.trace_rank_AIC), csv(r.trace_max_rhat),
                                  csv(r.trace_converged), csv(r.trace_convergence_failed)), ','))
            end
        end
        open(joinpath(out, "trace_dwell_distributions.csv"), "w") do io
            println(io, "folder,key,dttype,time,exp_pdf,exp_cdf,exp_survival,",
                    "sim_mean_pdf,sim_q025_pdf,sim_q975_pdf,sim_mean_cdf,sim_q025_cdf,sim_q975_cdf,",
                    "sim_mean_survival,sim_q025_survival,sim_q975_survival,",
                    "pooled_pdf,pooled_cdf,pooled_survival,truth_pdf,truth_cdf,truth_survival,",
                    "exp_q025_pdf,exp_q975_pdf,exp_q025_cdf,exp_q975_cdf,exp_q025_survival,exp_q975_survival")
            foreach(l -> println(io, l), dists)
        end
        println("wrote ", joinpath(out, "trace_dwell_fits.csv"), " (", length(rows), " keys) and trace_dwell_distributions.csv")
        println("best by AIC_sim within each dataset:")
        for s in sort(unique(dsk.(rows)))
            idx = findall(r -> dsk(r) == s, rows)
            i = idx[argmin([delta[j][2] == 0 ? typemax(Int) : delta[j][2] for j in idx])]
            println("  ", rpad("$(s[1])/$(s[2])" * (s[3] ? "/joint" : ""), 24), rpad(rows[i].model, 16),
                    " AIC_sim ", round(rows[i].AIC; digits=1), "  (", length(idx), " models)")
        end
    end
end
