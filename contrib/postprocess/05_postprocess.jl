# 05_postprocess.jl  —  StochasticGene 2.2.0 or later
#
# Post-fit outputs for every finished run in a result folder.
#
#   julia --project=$SG_PROJECT -t 16 05_postprocess.jl RESULTFOLDER [STEP ...]
#
# RESULTFOLDER: absolute, or a name/path relative to $SG_ROOT or $SG_ROOT/results.
# STEP: any of the five below; none given = all five.
#
#   traces      predictedtraces_<key>.csv (shared fits: predictedtraces_<key>-<dataset>.csv)
#               data vs model per trace, plus decoded G/R
#   onoff       ONOFF_<key>.csv          ON/OFF dwell-time PDFs, one bin per frame
#   residency   residencyG_<key>.csv     steady-state promoter occupancy
#   xcor        crosscorrelation-general-trace-centered_<key>_insertstep<NN>.csv   (coupled runs)
#               correlations computed from the model, centred on each trace's own mean as the
#               experimental ones are; with SG_XCOR_PLAIN=true also the plain
#               crosscorrelation-general_<key>_insertstep<NN>.csv. Models whose files already
#               exist are skipped, so an interrupted run picks up where it stopped.
#   joint       joint_residence_onoff.csv  ON/OFF joint residence per key (coupled runs)
#
# Settings (environment variables, all optional):
#   SG_ROOT              project root                                [/data/Larsonlab/Nadya/StochasticGene]
#   SG_RATE_ROW          row of the rate files: ml, mean, median, last                        [median]
#   SG_FRAME_INTERVAL    minutes per frame: the ON/OFF bin width, the lag spacing and the
#                        trace-centring frame                                                [100/60]
#   SG_ONOFF_MAXTIME     ON/OFF PDFs out to this many minutes                                  [360]
#   SG_XCOR_MAXLAG       correlation lags out to this many minutes                             [200]
#   SG_XCOR_WINDOW       experimental trace length(s) in frames for the centring, e.g. 216
#                        or 216,180,240 (one entry per trace length)                           [216]
#   SG_XCOR_INSERTSTEPS  reporter positions to correlate, one digit per gene (CCAT1, MYC):
#                        11 = both from R step 1, 13 = CCAT1 from 1 and MYC from 3            [11,33,13]
#                        A hidden unit has no reporter and needs no digit. Only the fitted one
#                        is a fit; the others predict another reporter placement with the same
#                        kinetics.
#   SG_XCOR_PLAIN        true = also write the plain (not trace-centred) correlation files   [false]
#   SG_DATAPATH_OVERRIDE read every run's traces from here instead (data moved since the fit)    [""]
#
# Threads: `-t N` runs N models at once in the xcor step (one model per thread, each on one
# BLAS thread). The other steps run one key after another.
#
# One change to the package's own numerics, for this process only: the one-frame transition
# matrix is computed as exp(interval*Q) rather than by integrating dU/dt = U*Q with an explicit
# ODE solver. It is the exact solution of the same equation (the package's own
# kolmogorov_forward_ad), and avoids the stiff ODE that made models with fast rates take hours.
#
# Shared / "top" fits (one kinetic block over 3Prime and 5Prime, per-trace noise): predicted
# traces are written per dataset from a rate file projected to that dataset's noise columns,
# because the package maps a group spanning several datasets to the first one. See the helpers
# below; they are unchanged from 05_postprocess_sgv206.jl.

# CSV and DataFrame come from StochasticGene's exports; DelimitedFiles is reached through the
# package so the project needs no other direct dependency.
using StochasticGene
const DelimitedFiles = StochasticGene.DelimitedFiles
readdlm(args...) = DelimitedFiles.readdlm(args...)
writedlm(args...) = DelimitedFiles.writedlm(args...)

# exact one-frame transition matrix (see above)
@eval StochasticGene kolmogorov_forward(Q, interval, method=Tsit5(), save=false) = kolmogorov_forward_ad(Q, interval)

# ----------------------------------------------------------------------------- settings
setting(name, default) = String(strip(get(ENV, name, default)))
const ROOT = abspath(setting("SG_ROOT", "/data/Larsonlab/Nadya/StochasticGene"))
const RATETYPE = setting("SG_RATE_ROW", "median")
const FRAME_INTERVAL = parse(Float64, setting("SG_FRAME_INTERVAL", string(100 / 60)))
const ONOFF_MAXTIME = parse(Float64, setting("SG_ONOFF_MAXTIME", "360"))
const XCOR_MAXLAG = parse(Float64, setting("SG_XCOR_MAXLAG", "200"))
const XCOR_WINDOW = [parse(Int, s) for s in split(setting("SG_XCOR_WINDOW", "216"), ',') if !isempty(strip(s))]
const XCOR_CODES = [strip(s) for s in split(setting("SG_XCOR_INSERTSTEPS", "11,33,13"), ',') if !isempty(strip(s))]
const XCOR_PLAIN = lowercase(setting("SG_XCOR_PLAIN", "false")) in ("1", "true", "yes")
const DATAPATH_OVERRIDE = setting("SG_DATAPATH_OVERRIDE", "")

FRAME_INTERVAL > 0 || error("SG_FRAME_INTERVAL must be positive (minutes per frame)")
ONOFF_MAXTIME > FRAME_INTERVAL || error("SG_ONOFF_MAXTIME must exceed SG_FRAME_INTERVAL")
XCOR_MAXLAG > FRAME_INTERVAL || error("SG_XCOR_MAXLAG must exceed SG_FRAME_INTERVAL")
isempty(XCOR_WINDOW) && error("SG_XCOR_WINDOW is empty")
all(c -> all(isdigit, c) && all(!=('0'), c), XCOR_CODES) ||
    error("SG_XCOR_INSERTSTEPS: entries are digits 1-9, one per gene, e.g. 11,33,13")
round(Int, XCOR_MAXLAG / FRAME_INTERVAL) < maximum(XCOR_WINDOW) ||
    error("SG_XCOR_MAXLAG must be shorter than the longest SG_XCOR_WINDOW")

const STEPS = ("traces", "onoff", "residency", "xcor", "joint")
isempty(ARGS) && error("usage: julia --project=\$SG_PROJECT -t 16 05_postprocess.jl RESULTFOLDER [$(join(STEPS, ' '))]")
const RUN = length(ARGS) == 1 ? collect(STEPS) : String.(ARGS[2:end])
for s in RUN
    s in STEPS || error("unknown step $(repr(s)); steps are: $(join(STEPS, ", "))")
end

pkgversion(StochasticGene) >= v"2.2.0" ||
    error("this script needs StochasticGene 2.2.0 or later; loaded $(pkgversion(StochasticGene))")
isdir(ROOT) || error("SG_ROOT does not exist: $ROOT")

"""Build dt, 2dt, ... through maxtime without a floating-point range dropping the endpoint."""
function regular_positive_grid(interval::Real, maxtime::Real)
    ratio = maxtime / interval
    nearest = round(ratio)
    n = isapprox(ratio, nearest; atol=1e-9, rtol=1e-12) ? Int(nearest) : floor(Int, ratio)
    n >= 1 || error("grid contains no points: interval=$interval maxtime=$maxtime")
    bins = Float64(interval) .* collect(1:n)
    isapprox(bins[end], maxtime; atol=1e-9 * max(Float64(maxtime), 1.0), rtol=0) && (bins[end] = Float64(maxtime))
    return bins
end

# ON/OFF bins start one frame from zero, so bin k is a dwell ending in frame k (dwelltimeCDF
# prepends 2*t[1] - t[2] = 0). Correlation lags are spaced by one frame: the spacing is the dt of
# the transition matrix, so it must be the frame interval of the experiment.
const ONOFF_BINS = regular_positive_grid(FRAME_INTERVAL, ONOFF_MAXTIME)
const XCOR_LAGS = vcat(0.0, regular_positive_grid(FRAME_INTERVAL, XCOR_MAXLAG))

"""Absolute path to the result folder: absolute, or relative to ROOT or ROOT/results."""
function resolve_result_folder(arg::AbstractString)
    isabspath(arg) && isdir(arg) && return arg
    for cand in (joinpath(ROOT, arg), joinpath(ROOT, "results", arg), abspath(arg))
        isdir(cand) && return cand
    end
    error("result folder not found: $arg (looked under $ROOT and $(joinpath(ROOT, "results")))")
end

"""
Resolve one datapath to an absolute path, anchored at ROOT (`ROOT/dp`, then `ROOT/data/dp`), so
the shell's working directory cannot hijack the answer. Returns `nothing` if nothing exists.
"""
function resolve_data(dp::AbstractString)
    isabspath(dp) && return ispath(dp) ? String(dp) : nothing
    for cand in (joinpath(ROOT, dp), joinpath(ROOT, "data", dp))
        ispath(cand) && return cand
    end
    return nothing
end
resolve_data(dp::Union{AbstractVector,Tuple}) = [resolve_data(x) for x in dp]
resolve_data(dp::NamedTuple) = [resolve_data(x) for x in values(dp)]
resolve_data(::Nothing) = nothing

flatten_dp(dp::AbstractString) = [String(dp)]
flatten_dp(dp::Union{AbstractVector,Tuple}) = reduce(vcat, map(flatten_dp, collect(dp)); init=String[])
flatten_dp(dp::NamedTuple) = flatten_dp(collect(values(dp)))
flatten_dp(::Nothing) = String[]

"""Whether a run datatype contains fluorescence traces rather than histogram-only data."""
has_trace_modality(dt::Union{AbstractVector,Tuple,NamedTuple}) =
    any(has_trace_modality, dt isa NamedTuple ? values(dt) : dt)
has_trace_modality(dt) = occursin("trace", lowercase(string(dt)))
has_trace_modality(::Nothing) = false

# ------------------------------------------------------------------- shared-fit helpers
#
# Everything below reads the run spec structurally rather than by filename, because a shared
# fit stores the same information in more than one shape depending on how it was launched
# and which package version wrote it.

"""Read one field from a NamedTuple, Dict or struct; `default` when it is not there."""
function spec_field(x, name::Symbol, default=nothing)
    x === nothing && return default
    if x isa AbstractDict
        haskey(x, name) && return x[name]
        haskey(x, String(name)) && return x[String(name)]
        return default
    end
    try
        hasproperty(x, name) && return getproperty(x, name)
    catch
        return default
    end
    return default
end

"""
True when this run spec came from a shared / recursive-hierarchy fit.

Tested by the things a shared fit actually leaves behind — the :shared flag, the rate-group
records, or a dataset list — rather than by the mere presence of a :shared_parameters key,
which a plain run can carry as an empty placeholder.
"""
function is_shared_spec(info)
    get(info, :shared, false) === true && return true
    get(info, :shared_rate_outputs, nothing) === nothing || return true
    get(info, :shared_rate_manifest, nothing) === nothing || return true
    return !isempty(shared_datasets(info))
end

"""Short stable output label for a dataset, e.g. 3Prime rather than 3Prime_gene."""
function dataset_label(ds)
    metadata = spec_field(ds, :metadata, nothing)
    sample = spec_field(metadata, :sample, nothing)
    sample === nothing || return string(sample)
    name = string(spec_field(ds, :name, ""))
    suffix = "_" * string(spec_field(ds, :datacond, ""))
    return (length(suffix) > 1 && endswith(name, suffix)) ? name[1:(end-length(suffix))] : name
end

"""
Datasets of a shared run, normalized to NamedTuples.

Looks in shared_parameters.datasets, then recursive_hierarchy.datasets, then the
:data_conditions list write_info_toml stores in the JLD2. Accepts DatasetSpec objects and
plain NamedTuples alike — which shape is on disk depends on the package version that wrote
the fit, and keying off only one of them is what made the shared branch silently skip.
"""
function shared_datasets(info)
    raw = nothing
    for k in (:shared_parameters, :recursive_hierarchy)
        s = get(info, k, nothing)
        (s === nothing || s === false) && continue
        raw = spec_field(s, :datasets, spec_field(s, :dataset_specs, nothing))
        raw === nothing || break
    end
    raw === nothing && (raw = get(info, :data_conditions, nothing))
    raw === nothing && return NamedTuple[]
    out = NamedTuple[]
    for ds in raw
        name = spec_field(ds, :name, nothing)
        name === nothing && continue
        push!(out, (name=string(name),
                    datapath=string(spec_field(ds, :datapath, "")),
                    datacond=string(spec_field(ds, :datacond, "")),
                    label=dataset_label(ds),
                    spec=ds))
    end
    return out
end

"""Number of noise parameters per trace, from the run spec."""
function n_noiseparams(info)
    np = get(info, :noisepriors, 4)
    return np isa Number ? Int(np) : length(np)
end

"""
Rate files a shared fit wrote, as (group, file).

:shared_rate_outputs and :shared_rate_manifest are the authoritative record; both store the
group label next to the file name, so "top" is never assumed. Falls back to globbing
rates_<key>-*.txt, and finally to rates_<key>.txt, whose kinetic labels carry the group
suffix (Rate_12_top) and whose noise columns cover every dataset.
"""
function shared_rate_files(info, dir, key)
    out = NamedTuple[]
    for k in (:shared_rate_outputs, :shared_rate_manifest)
        entries = get(info, k, nothing)
        entries === nothing && continue
        for e in entries
            f = spec_field(e, :file, spec_field(e, :ratefile, nothing))
            f === nothing && continue
            path = isabspath(string(f)) ? String(f) : joinpath(dir, basename(String(f)))
            isfile(path) || continue
            g = string(spec_field(e, :group, ""))
            isempty(g) && (g = replace(replace(basename(path), "rates_$key-" => ""),
                                       ".txt" => ""))
            any(o -> o.file == path, out) || push!(out, (group=g, file=path))
        end
        isempty(out) || return out
    end
    for f in sort(readdir(dir))
        if startswith(f, "rates_$key-") && endswith(f, ".txt")
            push!(out, (group=replace(replace(f, "rates_$key-" => ""), ".txt" => ""),
                        file=joinpath(dir, f)))
        end
    end
    if isempty(out) && isfile(joinpath(dir, "rates_$key.txt"))
        push!(out, (group="top", file=joinpath(dir, "rates_$key.txt")))
    end
    return out
end

"""
File name write_traces_key will look for when it rebuilds the jobs of a shared fit.

The job list is built from :shared_rate_outputs / :shared_rate_manifest, so the staged copy
has to carry the name recorded there — which is not always the name of the file this script
read the rates from, e.g. when the group files are gone and the projection fell back to
rates_<key>.txt. Returns `nothing` when the info file records no rate outputs at all, in
which case write_traces_key builds no jobs for a shared spec and there is nothing to stage.
"""
function staged_ratefile_name(info, group::AbstractString, fallback::AbstractString)
    any_entries = false
    for k in (:shared_rate_outputs, :shared_rate_manifest)
        entries = get(info, k, nothing)
        entries === nothing && continue
        for e in entries
            f = spec_field(e, :file, spec_field(e, :ratefile, nothing))
            f === nothing && continue
            any_entries = true
            g = string(spec_field(e, :group, ""))
            (isempty(g) || g == group) && return basename(String(f))
        end
    end
    return any_entries ? fallback : nothing
end

"""Header of a rate file, or `nothing` when the file has no column labels."""
function ratefile_header(source)
    raw = readdlm(source, ',', Any)
    size(raw, 1) >= 2 || error("rate file is empty: $source")
    first_cell = raw[1, 1]
    first_cell isa Number && return (raw, nothing)
    return (raw, String.(strip.(string.(raw[1, :]))))
end

"""
Indices of the kinetic columns belonging to one dataset.

Kinetic labels may be unsuffixed (rates_<key>-top.txt writes Rate_12) or suffixed with the
owning group (rates_<key>.txt writes Rate_12_top; a group-level fit writes Rate_12_3Prime).
Prefer the dataset's own block, then the shared "top" block, then the unsuffixed block, and
require the chosen block to be exactly num_rates wide so a wrong guess cannot slip through.
"""
function kinetic_columns(header, expected_rates, candidate_suffixes)
    rate_idx = findall(h -> !startswith(h, "noiseparam_"), header)
    for s in candidate_suffixes
        idx = isempty(s) ? rate_idx : filter(i -> endswith(header[i], "_" * s), rate_idx)
        length(idx) == expected_rates && return idx
    end
    length(rate_idx) == expected_rates && return rate_idx
    return Int[]
end

"""
Write a rate file holding one dataset's slice of a shared fit: the shared kinetic block plus
only that dataset's per-trace noise columns.

Returns the number of traces projected, or `nothing` when this file carries no noise columns
for this dataset (which is the normal case when a fit wrote one rate file per group).
"""
function project_shared_ratefile(source::AbstractString, destination::AbstractString, ds, info)
    raw, header = ratefile_header(source)
    header === nothing && error(
        "$(basename(source)) has no column labels, so it cannot be split per dataset; \
         re-run the fit with a package version that writes rate-file headers")

    nnoise = n_noiseparams(info)
    candidates = unique(String[ds.name, ds.label, ds.label * "_" * ds.datacond])
    token = nothing
    noise_idx = Int[]
    for candidate in candidates
        candidate_token = "_" * candidate * "_trace"
        indices = findall(h -> startswith(h, "noiseparam_") &&
                               occursin(candidate_token, h), header)
        if !isempty(indices)
            token = candidate_token
            noise_idx = indices
            break
        end
    end
    token === nothing && return nothing          # this file is not this dataset's

    counts = [count(h -> startswith(h, "noiseparam_$(p)_") && occursin(token, h), header)
              for p in 1:nnoise]
    length(unique(counts)) == 1 && counts[1] > 0 ||
        error("unequal per-trace noise counts for $(ds.name): $counts")

    expected_rates = num_rates(info[:transitions], info[:R], info[:S], info[:insertstep])
    keep_rates = kinetic_columns(header, expected_rates,
                                 String[ds.label, ds.name, "top", ""])
    isempty(keep_rates) && error(
        "$(basename(source)): could not find a $(expected_rates)-column kinetic block for \
         $(ds.label); non-noise labels are " *
        join(first(filter(h -> !startswith(h, "noiseparam_"), header), 12), ", "))

    writedlm(destination, raw[:, sort(vcat(keep_rates, noise_idx))], ',')
    return counts[1]
end

"""Kinetic rates of one group, read from a shared rate file by column label."""
function shared_kinetic_rates(source::AbstractString, info, group::AbstractString)
    raw, header = ratefile_header(source)
    expected_rates = num_rates(info[:transitions], info[:R], info[:S], info[:insertstep])
    row = StochasticGene.get_row(RATETYPE) + (header === nothing ? 0 : 1)
    row <= size(raw, 1) || return nothing
    header === nothing && return Float64.(raw[row, 1:expected_rates])
    idx = kinetic_columns(header, expected_rates, String[String(group), "top", ""])
    isempty(idx) && return nothing
    return Float64.(raw[row, idx])
end
# --------------------------------------------------------------- end shared-fit helpers

"""Frame interval a run was fitted at: trace_specs (current) or traceinfo (legacy)."""
function spec_interval(spec)
    tsv = get(spec, :trace_specs, nothing)
    if tsv !== nothing && !isempty(tsv)
        t = first(tsv)
        return Float64(t isa NamedTuple ? t.interval : first(t))
    end
    ti = get(spec, :traceinfo, nothing)
    ti === nothing && return nothing
    return Float64(ti[1])
end

"""
Frame interval for one dataset of a shared fit. Each DatasetSpec carries its own
trace_specs, so a run that mixes frame rates still gets the right dt per dataset; falls back
to the top-level spec.
"""
function dataset_interval(info, ds)
    tsv = spec_field(ds.spec, :trace_specs, nothing)
    if tsv !== nothing && !isempty(tsv)
        t = first(tsv)
        v = t isa NamedTuple ? t.interval : first(t)
        return Float64(v)
    end
    return spec_interval(info)
end

"""
Predict every dataset of a shared fit, one at a time.

For each (rate file, dataset) pair the rate file is projected down to that dataset's noise
columns and write_traces_key is called with an explicit datapath/datacond, because the
package's own group -> DatasetSpec mapping returns the first dataset for a group that spans
several (analysis.jl:2304). Pairs whose rate file holds no noise columns for the dataset are
skipped, so a fit that wrote one rate file per group works through the same loop.
"""
# NB: StochasticGene.get_key returns a SubString{String}, not a String, so every helper
# reached from the main loop takes AbstractString. Annotating ::String here is what made the
# first run of this rewrite die with a MethodError before writing anything.
function traces_for_shared_key(key::AbstractString, dir::AbstractString, info,
                               datasets::AbstractVector)
    ratefiles = shared_rate_files(info, dir, key)
    isempty(ratefiles) && return "no rate file found for shared key $key"

    failures = String[]
    produced = 0
    multi = length(ratefiles) > 1
    for rf in ratefiles, ds in datasets
        # Name the output after the dataset. The group is prepended ONLY when it would
        # otherwise be ambiguous, i.e. when there are several rate files AND the group is
        # not simply this dataset's own label. A fit with group-level kinetics writes
        # rates_<key>-3Prime.txt whose only dataset is 3Prime, so prepending the group there
        # produced the redundant predictedtraces_<key>-3Prime-3Prime.csv, and disagreed with
        # residencyG_<key>-3Prime.csv and ONOFF_<key>-3Prime.csv.
        label = (multi && rf.group != ds.label) ? rf.group * "-" * ds.label : String(ds.label)
        stage = joinpath(dir, ".pp_$(key)_$(label)")
        rm(stage; force=true, recursive=true)
        mkpath(stage)
        try
            for f in ("info_$key.jld2", "info_$key.toml")
                src = joinpath(dir, f)
                isfile(src) && cp(src, joinpath(stage, f); force=true)
            end

            staged_name = staged_ratefile_name(info, rf.group, basename(rf.file))
            staged_name === nothing && error(
                "info_$key.jld2 records no :shared_rate_outputs or :shared_rate_manifest, \
                 so write_traces_key builds no jobs for this shared fit; regenerate the fit \
                 output with a package version that writes them")
            projected = joinpath(stage, staged_name)
            nprojected = project_shared_ratefile(rf.file, projected, ds, info)
            nprojected === nothing && continue      # this rate file is not this dataset's

            dp = datapath_kw === nothing ? resolve_data(ds.datapath) : datapath_kw
            dp === nothing && error("dataset path not found: $(ds.datapath)")

            cd(ROOT) do
                StochasticGene.write_traces_key(
                    stage;
                    ratetype=RATETYPE,
                    state=true,
                    root=ROOT,
                    datapath=dp,
                    datacond=ds.datacond,
                    interval=dataset_interval(info, ds),
                )
            end

            outputs = filter(f -> startswith(f, "predictedtraces") && endswith(f, ".csv"),
                             readdir(stage))
            length(outputs) == 1 || error(
                "expected one predicted trace file for $label, found $(length(outputs))")
            target = joinpath(dir, "predictedtraces_$(key)-$(label).csv")
            mv(joinpath(stage, only(outputs)), target; force=true)
            produced += 1
            println("    ", rpad(label, 24), nprojected, " traces -> ", basename(target))
        catch e
            push!(failures, "$label: " * sprint(showerror, e))
        finally
            rm(stage; force=true, recursive=true)
        end
    end
    isempty(failures) || return join(failures, " | ")
    produced == 0 && return "no (rate file, dataset) pair matched; " *
        "rate files: " * join([basename(r.file) for r in ratefiles], ", ") *
        "; datasets: " * join([d.name for d in datasets], ", ")
    return nothing
end

"""
    traces_for_key(key, dir) -> nothing | String

Write predictedtraces_<key>.csv for one key in isolation. Returns `nothing` on success or a
message on failure. Staging one key at a time keeps a failing key from taking the rest of
the folder down with it through write_traces_key's threaded loop.
"""
function traces_for_key(key, dir)
    info_path = joinpath(dir, "info_$key.jld2")
    info = isfile(info_path) ? read_run_spec(info_path) : nothing

    if info !== nothing && is_shared_spec(info)
        datasets = shared_datasets(info)
        if !isempty(datasets)
            return traces_for_shared_key(key, dir, info, datasets)
        end
        # A shared fit whose info file has no dataset list cannot be split per dataset. The
        # package's own path is still worth a try — it works whenever a group happens to map
        # to a single dataset — so fall through rather than give up here.
        println(" "^6, "shared fit, but info_$key.jld2 lists no datasets (looked in ",
                "shared_parameters.datasets, recursive_hierarchy.datasets and ",
                "data_conditions); falling back to the package's own group mapping")
    end

    stage = joinpath(dir, ".pp_" * key)
    rm(stage; force=true, recursive=true)
    mkpath(stage)
    try
        # Copy the main run metadata and combined rate file.
        for f in ("info_$key.jld2", "info_$key.toml", "rates_$key.txt")
            src = joinpath(dir, f)
            isfile(src) && cp(src, joinpath(stage, f); force=true)
        end

        # Copy group-specific rate files, such as:
        # rates_<key>-3Prime.txt and rates_<key>-5Prime.txt
        for f in readdir(dir)
            if startswith(f, "rates_$key-") && endswith(f, ".txt")
                cp(joinpath(dir, f), joinpath(stage, f); force=true)
            end
        end

        cd(ROOT) do
            if datapath_kw === nothing
                StochasticGene.write_traces_key(
                    stage;
                    ratetype=RATETYPE,
                    state=true,
                    root=ROOT,
                )
            else
                StochasticGene.write_traces_key(
                    stage;
                    ratetype=RATETYPE,
                    state=true,
                    root=ROOT,
                    datapath=datapath_kw,
                )
            end
        end
        # Shared-parameter runs emit predictedtraces_<key>-<group>.csv, so move them all.
        moved = 0
        for f in readdir(stage)
            if startswith(f, "predictedtraces") && endswith(f, ".csv")
                mv(joinpath(stage, f), joinpath(dir, f); force=true)
                moved += 1
            end
        end
        return moved == 0 ? "no predictedtraces_*.csv was produced" : nothing
    catch e
        return sprint(showerror, e)
    finally
        rm(stage; force=true, recursive=true)
    end
end

"""
    layout_report(key, dir) -> String

How the rate vector, the run spec and the traces on disk line up. Read this when a key
fails: a hierarchical rate vector is (nhypersets + ntraces) blocks of (num_rates + nnoise),
and the most common cause of failure is that the data changed after the fit, so the block
count no longer matches the number of .trk files.
"""
function layout_report(key, dir)
    spec_file = joinpath(dir, "info_$key.jld2")
    isfile(spec_file) || return "no info file"
    spec = read_run_spec(spec_file)
    haskey(spec, :transitions) || return "spec has no transitions"

    datasets = shared_datasets(spec)
    if is_shared_spec(spec)
        # For a shared fit the interesting quantities are per rate file and per dataset:
        # which kinetic block the header offers, how many traces each dataset contributes,
        # and how many .trk files are actually on disk for it now.
        lines = String[]
        nnoise = n_noiseparams(spec)
        expected_rates = spec[:G] isa Int ?
            num_rates(spec[:transitions], spec[:R], spec[:S], spec[:insertstep]) : -1
        for rf in shared_rate_files(spec, dir, key)
            raw, header = ratefile_header(rf.file)
            if header === nothing
                push!(lines, "  $(basename(rf.file)) [$(rf.group)]: no header, $(size(raw, 2)) columns")
                continue
            end
            nonnoise = count(h -> !startswith(h, "noiseparam_"), header)
            parts = ["$(basename(rf.file)) [$(rf.group)]: columns=$(length(header))",
                     "kinetic=$nonnoise", "expected=$expected_rates"]
            for ds in datasets
                n = count(h -> startswith(h, "noiseparam_") &&
                               occursin("_" * ds.name * "_trace", h), header)
                push!(parts, "$(ds.label)=$(n ÷ max(nnoise, 1))")
            end
            push!(lines, "  " * join(parts, "  "))
        end
        for ds in datasets
            dp = resolve_data(ds.datapath)
            n = dp === nothing ? -1 : length(StochasticGene.read_tracefiles(
                dp, ds.datacond, 1, -1, get(spec, :datacol, 3)))
            push!(lines, "  $(rpad(ds.label, 10)) datapath=$(ds.datapath)  datacond=$(ds.datacond)  trk_on_disk=$n")
        end
        isempty(lines) && return "shared fit, but neither rate files nor datasets were found"
        return "shared layout\n" * join(lines, "\n")
    end

    rate_file = joinpath(dir, "rates_$key.txt")
    isfile(rate_file) || return "no rates file"
    spec[:G] isa Int || return "coupled model — this layout check is single-unit only"
    nr = num_rates(spec[:transitions], spec[:R], spec[:S], spec[:insertstep])
    nnoise = n_noiseparams(spec)
    nall = nr + nnoise
    hier = get(spec, :hierarchical, ())
    nh = (hier isa Tuple && !isempty(hier)) ? Int(hier[1]) : 0
    len = length(readrates(rate_file, StochasticGene.get_row(RATETYPE)))

    blocks  = len % nall == 0 ? len ÷ nall : -1
    ntr_fit = blocks > 0 ? blocks - nh : -1
    dp = resolve_data(get(spec, :datapath, nothing))
    dpath = dp isa AbstractVector ? first(filter(!isnothing, dp)) : dp
    cond = String(get(spec, :datacond, ""))
    ntr_disk = -1
    if dpath !== nothing
        ntr_disk = 0
        for (_, _, files) in walkdir(dpath), f in files
            (endswith(f, ".trk") && occursin(cond, f) && !occursin(".DS_Store", f)) &&
                (ntr_disk += 1)
        end
    end
    parts = ["len=$len", "num_rates=$nr", "nnoise=$nnoise", "blocks=$blocks",
             "hypersets=$nh", "traces_in_fit=$ntr_fit", "traces_on_disk=$ntr_disk"]
    ntr_fit > 0 && ntr_disk >= 0 && ntr_fit != ntr_disk &&
        push!(parts, "<< MISMATCH: the fit used $ntr_fit traces, $ntr_disk are on disk now")
    return join(parts, "  ")
end

"""Kinetic rates only, per unit, from hyper block 1 of a coupled rate vector."""
function coupled_kinetic_rates(r, spec)
    G, R, S, ins = spec[:G], spec[:R], spec[:S], spec[:insertstep]
    transitions = spec[:transitions]
    nunits = length(G)
    nrates = [num_rates(transitions[u], R[u], S[u], ins[u]) for u in 1:nunits]
    np = get(spec, :noisepriors, 4)
    nnoise = if np isa Number
        fill(Int(np), nunits)
    else
        [x isa Number ? Int(x) : length(x) for x in np]
    end
    length(nnoise) == nunits || return nothing, nrates
    offset = 0
    out = Float64[]
    for u in 1:nunits
        offset + nrates[u] <= length(r) || return nothing, nrates
        append!(out, Float64.(r[offset+1:offset+nrates[u]]))
        offset += nrates[u] + nnoise[u]
    end
    return out, nrates
end

# The closed form assumes a LINEAR G chain ([1,2],[2,1],[2,3],[3,2],...). It is not valid
# for cyclic or kinetic-proofreading topologies.
islinear(tr, g) = length(tr) == 2 * (g - 1) &&
    all(i -> collect(tr[2i-1]) == [i, i+1] && collect(tr[2i]) == [i+1, i], 1:(g-1))

"""Base directory from which a spec's RAW relative datapath resolves, mirroring folder_path."""
function datapath_base(spec)
    dps = flatten_dp(get(spec, :datapath, nothing))
    # A shared fit leaves the top-level datapath empty and keeps the real ones per dataset.
    if isempty(dps)
        datasets = shared_datasets(spec)
        dps = String[ds.datapath for ds in datasets if !isempty(ds.datapath)]
    end
    isempty(dps) && return ROOT
    p = first(dps)
    isabspath(p) && return ROOT                       # cwd is irrelevant
    isdir(joinpath(ROOT, p)) && return ROOT
    isdir(joinpath(ROOT, "data", p)) && return joinpath(ROOT, "data")
    return ROOT
end

"""joint ON/OFF for one key. Returns :ok, :skip, or a message."""
function joint_onoff_for_key(key, dir)
    spec_file = joinpath(dir, "info_$key.jld2")
    spec = read_run_spec(spec_file)
    isempty(get(spec, :coupling, tuple())) && return :skip
    (get(spec, :G, nothing) isa Tuple) || return :skip
    isfile(joinpath(dir, "rates_$key.txt")) || return :skip

    stage = joinpath(dir, ".jr_" * key)
    rm(stage; force=true, recursive=true)
    mkpath(stage)
    out = joinpath(dir, "joint_residence_onoff_$key.csv")
    try
        for f in ("info_$key.jld2", "info_$key.toml", "rates_$key.txt")
            src = joinpath(dir, f)
            isfile(src) && cp(src, joinpath(stage, f); force=true)
        end
        cd(datapath_base(spec)) do
            StochasticGene.write_joint_residence_prob_onoff_key(
                stage; outfile=out, ratetype=RATETYPE)
        end
        return isfile(out) ? :ok : "no output row was produced"
    catch e
        return sprint(showerror, e)
    finally
        rm(stage; force=true, recursive=true)
    end
end

# =========================================================================== main
folder = resolve_result_folder(ARGS[1])
specs = String[]
for (root, _, files) in walkdir(folder), f in files
    (startswith(f, "info_") && endswith(f, ".jld2")) && push!(specs, joinpath(root, f))
end
sort!(specs)
isempty(specs) && error("no info_*.jld2 in $folder: this script handles key-based runs (fit(; key=...))")

println("StochasticGene: ", pkgversion(StochasticGene), "   threads: ", Threads.nthreads())
println("result folder : ", folder, "   (", length(specs), " run specs)")
println("steps         : ", join(RUN, ", "))
println("rate row      : ", RATETYPE, "   frame: ", round(FRAME_INTERVAL, digits=6), " min")

is_coupled(info) = !isempty(get(info, :coupling, tuple())) && get(info, :G, nothing) isa Tuple

# --- data paths (traces and joint need the data; the other steps do not) ----------------
datapath_kw = nothing
if "traces" in RUN || "joint" in RUN
    println("\nresolving data paths (anchored at ROOT, not the launch directory)")
    missing_data, all_dps = String[], String[]
    for spec_path in specs
        key = StochasticGene.get_key(basename(spec_path))
        info = read_run_spec(spec_path)
        datasets = shared_datasets(info)
        raw = isempty(datasets) ? flatten_dp(get(info, :datapath, nothing)) : String[ds.datapath for ds in datasets]
        append!(all_dps, raw)
        for p in raw
            r = resolve_data(p)
            r === nothing && push!(missing_data, "$key: $p")
            println("  ", rpad(key, 42), p, "   -> ", r === nothing ? "NOT FOUND" : r)
        end
    end
    if !isempty(DATAPATH_OVERRIDE)
        length(unique(all_dps)) <= 1 || error("SG_DATAPATH_OVERRIDE is set, but this folder mixes datapaths: " *
                                              join(unique(all_dps), ", ") * "; post-process them separately")
        global datapath_kw = resolve_data(DATAPATH_OVERRIDE)
        datapath_kw === nothing && error("SG_DATAPATH_OVERRIDE not found under $ROOT: $DATAPATH_OVERRIDE")
        println("  override: all runs read ", datapath_kw)
    else
        isempty(missing_data) || error("$(length(missing_data)) run(s) point at data that does not exist under $ROOT:\n  " *
            join(missing_data, "\n  ") * "\nSet SG_ROOT, or SG_DATAPATH_OVERRIDE if the data moved.")
    end
end

# --- traces ----------------------------------------------------------------------------
trace_failures = String[]
if "traces" in RUN
    println("\n[traces] predicted traces -> predictedtraces_<key>.csv")
    for spec_path in specs
        key = StochasticGene.get_key(basename(spec_path))
        dir = dirname(spec_path)
        info = read_run_spec(spec_path)
        if !has_trace_modality(get(info, :datatype, nothing))
            println("  ", rpad(key, 42), "skipped (datatype=", get(info, :datatype, "unknown"), ")")
            continue
        end
        have_rates = is_shared_spec(info) ? !isempty(shared_rate_files(info, dir, key)) :
                                            isfile(joinpath(dir, "rates_$key.txt"))
        if !have_rates
            println("  ", rpad(key, 42), "skipped (no rates file — did the job finish?)")
            continue
        end
        msg = traces_for_key(key, dir)
        if msg === nothing
            println("  ", rpad(key, 42), "ok")
        else
            println("  ", rpad(key, 42), "FAILED")
            foreach(l -> println(" "^6, l), first(split(msg, '\n'), 4))
            println(" "^6, "layout: ", layout_report(key, dir))
            push!(trace_failures, key)
        end
    end
end

# --- ON/OFF dwell times ----------------------------------------------------------------
if "onoff" in RUN
    println("\n[onoff] ON/OFF dwell times -> ONOFF_<key>.csv (one bin per frame, out to $ONOFF_MAXTIME min)")
    try
        cd(ROOT) do
            println(StochasticGene.write_ONOFFhistograms_key(folder; bins=ONOFF_BINS, ratetype=RATETYPE, root=ROOT))
        end
    catch e
        @error "write_ONOFFhistograms_key failed" exception = (e, catch_backtrace())
    end
end

# --- G-state residency -----------------------------------------------------------------
skipped = String[]
if "residency" in RUN
    println("\n[residency] G-state residency -> residencyG_<key>.csv")
    resid_done = 0
    for spec_path in specs
        dir = dirname(spec_path)
        key = StochasticGene.get_key(basename(spec_path))
        spec = read_run_spec(spec_path)
        G, R, S, ins, transitions = spec[:G], spec[:R], spec[:S], spec[:insertstep], spec[:transitions]
        try
            if is_shared_spec(spec) && G isa Int
                ratefiles = shared_rate_files(spec, dir, key)
                isempty(ratefiles) && (push!(skipped, "$key (no rates file)"); continue)
                islinear(transitions, G) || (push!(skipped, "$key (residency: G topology is not a linear chain)"); continue)
                for rf in ratefiles
                    rr = shared_kinetic_rates(rf.file, spec, rf.group)
                    rr === nothing && (push!(skipped, "$key-$(rf.group) (no kinetic block in $(basename(rf.file)))"); continue)
                    suffix = length(ratefiles) == 1 ? "" : "-" * rf.group
                    CSV.write(joinpath(dir, "residencyG_" * key * suffix * ".csv"),
                              StochasticGene.residenceprob_G_dataframe(collect(rr), G))
                    global resid_done += 1
                end
                continue
            end
            rate_file = joinpath(dir, "rates_" * key * ".txt")
            isfile(rate_file) || (push!(skipped, "$key (no rates file)"); continue)
            r = readrates(rate_file, StochasticGene.get_row(RATETYPE))
            if G isa Int
                n = num_rates(transitions, R, S, ins)
                length(r) >= n || (push!(skipped, "$key (rate vector shorter than num_rates=$n)"); continue)
                islinear(transitions, G) || (push!(skipped, "$key (residency: G topology is not a linear chain)"); continue)
                CSV.write(joinpath(dir, "residencyG_" * key * ".csv"),
                          StochasticGene.residenceprob_G_dataframe(collect(Float64.(r[1:n])), G))
            else
                all(u -> islinear(transitions[u], G[u]), eachindex(G)) ||
                    (push!(skipped, "$key (residency: a unit's G topology is not a linear chain)"); continue)
                rr, nrates = coupled_kinetic_rates(r, spec)
                rr === nothing && (push!(skipped, "$key (coupled rate vector did not parse into per-unit blocks)"); continue)
                CSV.write(joinpath(dir, "residencyG_" * key * ".csv"),
                          StochasticGene.residenceprob_G_dataframe(rr, G, nrates))
            end
            global resid_done += 1
        catch e
            push!(skipped, "$key (residency threw: $(sprint(showerror, e)))")
        end
    end
    println("   residency written: $resid_done")
end

# --- cross-correlations (coupled runs) -------------------------------------------------
"""Insert steps of every unit from a code such as "13": one digit per reporter unit in unit order,
and 1 for a unit without reporters (a hidden unit), whose insert step changes nothing."""
function insertstep_tuple(code, R)
    nreporter = count(>(0), R)
    length(code) == nreporter ||
        error("insert-step code $code has $(length(code)) digits, but these models have $nreporter reporter units")
    out, k = Int[], 0
    for r in R
        r > 0 ? push!(out, parse(Int, code[k += 1])) : push!(out, 1)
    end
    Tuple(out)
end

"""Names a key's correlation output carries: the key, or key-group for each rate group of a shared fit."""
xcor_names(info, dir, key) = is_shared_spec(info) ?
    [key * "-" * rf.group for rf in shared_rate_files(info, dir, key)] : [String(key)]

if "xcor" in RUN
    coupled = [(path=p, key=String(StochasticGene.get_key(basename(p))), info=read_run_spec(p)) for p in specs]
    filter!(c -> is_coupled(c.info), coupled)
    filter!(c -> !isempty(filter(f -> startswith(f, "rates_$(c.key)"), readdir(dirname(c.path)))), coupled)
    if isempty(coupled)
        println("\n[xcor] no finished coupled runs in this folder")
    else
        Rs = unique(c.info[:R] for c in coupled)
        length(Rs) == 1 || error("[xcor] this folder mixes unit layouts R = $(join(string.(Rs), ", ")); " *
                                 "post-process each layout in its own folder")
        for c in coupled
            si = spec_interval(c.info)
            si === nothing || isapprox(si, FRAME_INTERVAL; rtol=1e-6) ||
                @warn "$(c.key) was fitted at $(round(si, digits=6)) min/frame, not SG_FRAME_INTERVAL=$(round(FRAME_INTERVAL, digits=6))"
        end
        Threads.nthreads() > 1 && StochasticGene.LinearAlgebra.BLAS.set_num_threads(1)   # one model per thread
        modes = XCOR_PLAIN ? [(true, "crosscorrelation-general-trace-centered_"), (false, "crosscorrelation-general_")] :
                             [(true, "crosscorrelation-general-trace-centered_")]
        println("\n[xcor] correlations, general layout, lags 0 to $XCOR_MAXLAG min, centred over $(join(XCOR_WINDOW, ", ")) frames")
        for code in XCOR_CODES, (centred, prefix) in modes
            ins = insertstep_tuple(code, only(Rs))
            token = join(string.(ins))
            have(c) = all(name -> isfile(joinpath(dirname(c.path), prefix * name * "_insertstep" * token * ".csv")),
                          xcor_names(c.info, dirname(c.path), c.key))
            todo = filter(!have, coupled)
            label = rpad("insertstep $token$(centred ? ", trace-centred" : ", plain")", 34)
            if isempty(todo)
                println("  ", label, "all ", length(coupled), " present")
                continue
            end
            println("  ", label, length(todo), " of ", length(coupled), " to compute: ", join((c.key for c in todo), ", "))
            stage = joinpath(folder, ".pp_xcor")
            rm(stage; force=true, recursive=true)
            mkpath(stage)
            try
                for c in todo, f in readdir(dirname(c.path))      # the run spec and rate files of each key
                    (f in ("info_$(c.key).jld2", "info_$(c.key).toml") || (startswith(f, "rates_$(c.key)") && endswith(f, ".txt"))) &&
                        symlink(joinpath(dirname(c.path), f), joinpath(stage, f))
                end
                t = @elapsed cd(ROOT) do
                    StochasticGene.write_correlation_functions_key(stage; lags=XCOR_LAGS, ratetype=RATETYPE,
                        insertstep=ins, write_legacy=false, write_general=true, trace_center=centred,
                        window_lengths=centred ? XCOR_WINDOW : nothing, window_interval=FRAME_INTERVAL,
                        threaded=true, max_concurrent_jobs=Threads.nthreads())
                end
                moved = 0
                for f in readdir(stage)
                    startswith(f, prefix) && (mv(joinpath(stage, f), joinpath(folder, f); force=true); moved += 1)
                end
                println(" "^36, moved, " file(s) written in ", round(t / 60, digits=1), " min")
            catch e
                @error "correlations failed" insertstep = ins exception = (e, catch_backtrace())
            finally
                rm(stage; force=true, recursive=true)
            end
        end
    end
end

# --- joint ON/OFF residence (coupled runs) ---------------------------------------------
if "joint" in RUN
    coupled_specs = filter(p -> is_coupled(read_run_spec(p)), specs)
    if isempty(coupled_specs)
        println("\n[joint] no coupled runs in this folder")
    else
        println("\n[joint] joint ON/OFF residence -> joint_residence_onoff.csv")
        parts = String[]
        for spec_path in coupled_specs
            key = StochasticGene.get_key(basename(spec_path))
            res = joint_onoff_for_key(key, dirname(spec_path))
            if res === :ok
                println("  ", rpad(key, 42), "ok")
                push!(parts, joinpath(dirname(spec_path), "joint_residence_onoff_$key.csv"))
            elseif res === :skip
                println("  ", rpad(key, 42), "skipped (no rates file)")
            else
                println("  ", rpad(key, 42), "FAILED")
                foreach(l -> println(" "^6, l), first(split(res, '\n'), 3))
            end
        end
        if !isempty(parts)
            CSV.write(joinpath(folder, "joint_residence_onoff.csv"), reduce(vcat, [CSV.read(p, DataFrame) for p in parts]))
            foreach(p -> rm(p; force=true), parts)
        end
    end
end

# --- summary ----------------------------------------------------------------------------
isempty(trace_failures) || println("\nPredicted traces FAILED for: ", join(trace_failures, ", "),
    "\n  (see each key's layout: line; traces_in_fit must equal the .trk files on disk)")
isempty(skipped) || (println("\nSkipped:"); foreach(s -> println("  - ", s), skipped))
println("""

Reading these:
  predictedtraces_<key>.csv  per trace: data_i, model_mean_i, model_std_i, Gstate_i, Rstate_i, Reporters_i
                             (row = frame; intensities on the median-normalized fitting scale)
  ONOFF_<key>.csv            time, ON, OFF: probability that a dwell ends in that frame
  residencyG_<key>.csv       steady-state probability of G1, G2, ... (coupled: one set per unit)
  crosscorrelation-general-trace-centered_<key>_insertstep<NN>.csv
                             one row per observable pair and lag tau (minutes): raw moments cc, ac_x, ac_y,
                             and cc_centered, ac_x_centered, ac_y_centered centred on each trace's mean
                             over the SG_XCOR_WINDOW frames, as the experimental correlations are.
                             NN = insert step per unit (hidden unit last as 1).
  joint_residence_onoff.csv  per key: ON-ON, ON-OFF, OFF-ON, OFF-OFF joint probabilities
""")
