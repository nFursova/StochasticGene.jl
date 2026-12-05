# 26_collect_long_table.jl -- merge the per-key outputs of 24_simulate_decode.jl and 25_fcs.R of ONE
# task (one result folder) into one long table and a summary table (Figure 2/3, Task 3, step 8-9).
#
#   julia --project=$SG_PROJECT 26_collect_long_table.jl RESULTFOLDER
#
# RESULTFOLDER as for 24_simulate_decode.jl. Reads <OUTDIR>/<key>/ for every finished key of the
# folder (info_<key>.jld2 + rates_<key>.txt; joint keys: their <key>-<sample> folders) and checks that
# each key has all pieces: meta_<key>.toml, rows_<key>.csv.gz, traces_<key>.csv.gz, cells_<key>.csv,
# fcs_<key>.csv.gz. Missing pieces are listed; keys with rows + meta are merged regardless (their
# FCS rows are simply absent) unless SG_STRICT=true, which stops on anything missing.
#
# Writes into OUTDIR:
#   fig23_long_<task>.csv.gz      every row of every key (rows + FCS), schema
#                                 task, condition, sample, model, key, sim, cell, source, observable,
#                                 statistic, x, value, censored
#                                 (individual ON/OFF dwells: statistic dwell, cell = trace index,
#                                 x = dwell index in the cell, value = minutes, censored flag)
#   fig23_summary_<task>.csv      for every pooled row group (cell = all) (key, source, observable,
#                                 statistic, x): n (finite values over simulations), mean, sd, q025,
#                                 q975, and next to it the experimental value (and the experimental
#                                 bootstrap SE for FCS, from G_se) of the same (key, observable,
#                                 statistic, x)
#   fig23_counts_<task>.csv       per key: traces, frames, planned numbers and the check results
#   fig23_cells_<task>.csv        every key's cell map (cell -> trace file, nframes, median, noise)
#
# Environment: SG_ROOT, SG_OUTDIR [<RESULTFOLDER>/simulations], SG_TASK [result folder name],
#   SG_ONLY [all keys], SG_STRICT [false], SG_GZIP [true]

include(joinpath(@__DIR__, "fig23_common.jl"))
const SG = StochasticGene
const STATS = SG.Statistics

isempty(ARGS) && error("usage: julia --project=\$SG_PROJECT 26_collect_long_table.jl RESULTFOLDER")
function resolve_result_folder(arg::AbstractString)
    isabspath(arg) && isdir(arg) && return String(arg)
    for cand in (joinpath(ROOT, arg), joinpath(ROOT, "results", arg), abspath(arg))
        isdir(cand) && return cand
    end
    error("result folder not found: $arg (looked under $ROOT and $(joinpath(ROOT, "results")))")
end
const FOLDER = resolve_result_folder(ARGS[1])
const TASK = envstr("SG_TASK", basename(rstrip(FOLDER, '/')))
const OUTDIR = abspath(envstr("SG_OUTDIR", joinpath(FOLDER, "simulations")))
const ONLY = csvlist("SG_ONLY", "")
const STRICT = envbool("SG_STRICT", false)
const GZIP = envbool("SG_GZIP", true)
isdir(OUTDIR) || error("output folder of 24_simulate_decode.jl not found: $OUTDIR")
GZIP && Sys.which("gzip") === nothing && error("gzip not on PATH; set SG_GZIP=false")
const HEADER = "task,condition,sample,model,key,sim,cell,source,observable,statistic,x,value,censored"

fmt(x::Integer) = string(x)
function fmt(x::Real)
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    string(round(Float64(x), sigdigits=8))
end

"Lines of a (possibly gzipped) text file."
readlines_any(f) = endswith(f, ".gz") ? eachline(`gzip -dc $f`) : eachline(f)
findfile(dir, stem) = (p = joinpath(dir, stem * ".csv.gz"); isfile(p) ? p : (p = joinpath(dir, stem * ".csv"); isfile(p) ? p : nothing))

# ------------------------------------------------------------------------------------------
# expected keys and their pieces
# ------------------------------------------------------------------------------------------
expected = String[]          # output keys expected from the result folder
notfinished = String[]
for (root, _, files) in walkdir(FOLDER)
    startswith(root, OUTDIR) && continue
    for f in sort(files)
        (startswith(f, "info_") && endswith(f, ".jld2")) || continue
        key = f[6:end-5]
        isempty(ONLY) || any(o -> occursin(o, key), ONLY) || continue
        if !isfile(joinpath(root, "rates_$key.txt"))
            push!(notfinished, key); continue
        end
        subs = filter(d -> startswith(d, key * "-") && isdir(joinpath(OUTDIR, d)), readdir(OUTDIR))
        if isdir(joinpath(OUTDIR, key)) || isempty(subs)
            push!(expected, key)
        else
            append!(expected, subs)    # joint key, one folder per sample
        end
    end
end
isempty(expected) && error("no finished keys in $FOLDER" * (isempty(ONLY) ? "" : " matching SG_ONLY"))

pieces = ["meta", "rows", "traces", "cells", "fcs"]
missingp = Dict{String,Vector{String}}()
files = Dict{Tuple{String,String},String}()
for k in expected
    d = joinpath(OUTDIR, k)
    for p in pieces
        f = p == "meta" ? (isfile(joinpath(d, "meta_$k.toml")) ? joinpath(d, "meta_$k.toml") : nothing) : findfile(d, "$(p)_$k")
        f === nothing ? push!(get!(missingp, k, String[]), p) : (files[(k, p)] = f)
    end
end
println("task          : $TASK")
println("result folder : $FOLDER   ($(length(expected)) keys, $(length(notfinished)) not finished)")
isempty(notfinished) || println("not finished (no rates file, not expected): ", join(notfinished, ", "))
if !isempty(missingp)
    println("\nMISSING pieces:")
    for k in sort(collect(keys(missingp)))
        println("  ", rpad(k, 44), join(missingp[k], ", "))
    end
    STRICT && error("SG_STRICT=true and pieces are missing")
end
usable = [k for k in expected if haskey(files, (k, "rows")) && haskey(files, (k, "meta"))]
isempty(usable) && error("no key has rows + meta yet; run 24_simulate_decode.jl first")

# ------------------------------------------------------------------------------------------
# merge + summary (streamed, one key at a time)
# ------------------------------------------------------------------------------------------
const longpath = joinpath(OUTDIR, "fig23_long_$TASK" * (GZIP ? ".csv.gz" : ".csv"))
const sumpath = joinpath(OUTDIR, "fig23_summary_$TASK.csv")
nrows_total = 0
sumio = open(sumpath * ".tmp", "w")
println(sumio, "task,condition,sample,model,key,source,observable,statistic,x,n,mean,sd,q025,q975,experimental,experimental_se")

function summarize_key!(sumio, groups, expval, expse, prefix)
    for gk in sort(collect(keys(groups)); by=g -> (g[1], g[2], g[3], something(tryparse(Float64, g[4]), Inf)))
        src, obs, stat, x = gk
        v = filter(isfinite, groups[gk]); n = length(v)
        m = n == 0 ? NaN : STATS.mean(v)
        s = n < 2 ? NaN : STATS.std(v)
        q1 = n == 0 ? NaN : STATS.quantile(v, 0.025); q2 = n == 0 ? NaN : STATS.quantile(v, 0.975)
        e = get(expval, (obs, stat, x), NaN); es = get(expse, (obs, stat, x), NaN)
        println(sumio, prefix, ',', src, ',', obs, ',', stat, ',', x, ',', n, ',', fmt(m), ',', fmt(s), ',',
                fmt(q1), ',', fmt(q2), ',', fmt(e), ',', fmt(es))
    end
end

out_cmd = GZIP ? pipeline(`gzip -c -6`, stdout=longpath * ".tmp") : nothing
outio = GZIP ? open(out_cmd, "w") : open(longpath * ".tmp", "w")
println(outio, HEADER)
counts = String[]; cellrows = String[]
for k in usable
    t0 = time()
    groups = Dict{NTuple{4,String},Vector{Float64}}()
    expval = Dict{NTuple{3,String},Float64}(); expse = Dict{NTuple{3,String},Float64}()
    prefix = ""
    n = 0
    for p in ("rows", "fcs")
        haskey(files, (k, p)) || continue
        first_line = true
        for line in readlines_any(files[(k, p)])
            if first_line
                line == HEADER || error("$(files[(k, p)]): header is not the long schema")
                first_line = false; continue
            end
            isempty(line) && continue
            println(outio, line); n += 1
            f = split(line, ',')
            length(f) == 13 || error("$(files[(k, p)]): row with $(length(f)) fields: $line")
            f[10] == "dwell" && continue
            f[7] == "all" || continue
            isempty(prefix) && (prefix = join(f[1:5], ','))
            val = something(tryparse(Float64, f[12]), NaN)
            if f[8] == "experimental"
                f[10] == "G_se" ? (expse[(f[9], "G", f[11])] = val) : (expval[(f[9], f[10], f[11])] = val)
                f[10] == "G_se" && continue
            end
            push!(get!(groups, (String(f[8]), String(f[9]), String(f[10]), String(f[11])), Float64[]), val)
        end
    end
    summarize_key!(sumio, groups, expval, expse, prefix)
    global nrows_total += n
    meta = SG.TOML.parsefile(files[(k, "meta")])
    push!(counts, join([TASK, k, meta["sample"], meta["condition"], meta["model"], meta["ntraces"], meta["planned_ntraces"],
                        meta["ntraces_check"], meta["frames_min"], meta["frames_max"], meta["planned_frames"],
                        meta["frames_check"], meta["nsim"], meta["ratetype"], haskey(files, (k, "fcs"))], ','))
    if haskey(files, (k, "cells"))
        ls = readlines(files[(k, "cells")])
        append!(cellrows, ["$TASK,$k," * l for l in ls[2:end]])
    end
    println("  ", rpad(k, 44), lpad(n, 9), " rows", haskey(files, (k, "fcs")) ? "" : "  (no FCS)",
            "   $(round(time() - t0, digits=1)) s")
end
close(outio); close(sumio)
mv(longpath * ".tmp", longpath; force=true)
mv(sumpath * ".tmp", sumpath; force=true)
open(joinpath(OUTDIR, "fig23_counts_$TASK.csv"), "w") do io
    println(io, "task,key,sample,condition,model,ntraces,planned_ntraces,ntraces_check,frames_min,frames_max,planned_frames,frames_check,nsim,ratetype,fcs")
    foreach(l -> println(io, l), counts)
end
open(joinpath(OUTDIR, "fig23_cells_$TASK.csv"), "w") do io
    println(io, "task,key,cell,trace_file,nframes,raw_median,noise_1,noise_2,noise_3,noise_4")
    foreach(l -> println(io, l), cellrows)
end
println("\nlong table : $longpath ($nrows_total rows, $(length(usable)) keys)")
println("summary    : $sumpath")
println("counts     : $(joinpath(OUTDIR, "fig23_counts_$TASK.csv"))")
isempty(missingp) || println("INCOMPLETE : $(length(missingp)) key(s) with missing pieces (listed above)")
