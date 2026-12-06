# Stage ON/OFF dwell-time fits of the expanded Figure 2/3 model set, with the TRACE priors.
# Continuation: retain each previous run's saved settings and priors, initialize from its median
# rates, and sample for another 24 h with propcv=0.1 in a new results folder.
#
# The dwell-time counterpart of the trace scripts 2x: the same models (fig23_common.jl
# `model_list()`), the same rate priors and the same Rshift ties, fitted to the ON/OFF dwell-time
# histograms instead of the traces. Built on 08_stage_dwelltime_types1.jl /
# dwelltime_staging_common.jl (data layout, histogram checks, spec round trip, gior patch).
#
# Models: 9 reporter configurations (R S insertstep) 301 401 501 302 403 504 303 404 505, each as
#   2RSInone        2-state linear
#   2RSIgior        2-state + hidden regime unit -> R12 (the existing dwell gior)
#   3RSInone/cyc/kp 3-state linear, cyclic, kinetic proofreading
#   3RSIhR12, 3RSIhR23, 3RSIhIni, 3RSIhR12R23, 3RSIhR12R23Ini
#                   3-state linear + hidden regime unit -> the named promoter rate(s)
#   = 10 x 9 = 90 models per data unit. No splicing.
#   R12 / R23 = promoter transitions [1,2] / [2,3]; Ini = Initiate (index ntransitions + 1).
#
# Hidden-unit models use the EXISTING dwell gior layout (not the trace layout, where the promoter
# is unit 1):
#   unit 1 hidden regime  G=2, R=0: k_f, k_b, Eject (unused), Decay (unused)
#   unit 2 promoter       G, R, S, insertstep and transitions of the name
#   coupling ((1, 2), [(1, 2, 2, t) for each target t], [:activate, ...]): while unit 1 is in
#            state 2 (high regime), target rate t of unit 2 is multiplied by (1 + gamma_t)
#   rate vector  k_f, k_b, Eject1, Decay1 | promoter rates | gamma_1 .. gamma_n (one per target)
#   ON/OFF times are those of unit 2 (dwell_specs unit=2). Coupled fit scripts load
#   stochasticgene_coupled_dwell_patch.jl on every worker (copied into the swarm folder).
#
# Priors (SG_DWELL_PRIORS=trace, the default): the trace priors of fig23_common.jl / script 12
#   G transitions 0.01 (CV 1)          Initiate 0.2 (CV 0.25)
#   Rshift 1/SG_RSHIFT_MINUTES = 1/2.5 per minute (CV 0.25)       Eject 1.0 (CV 0.25)
#   hidden k_f, k_b 0.01 (CV 1)        gamma 0.1 (CV 10), one per target
#   ties     all Rshift rates equal: Rshift_1 fitted, Rshift_2.. tied to it (fixedeffects);
#            SG_TIE_RSHIFT=false fits each Rshift separately (folder gets "-freeR")
#   Decay    not fitted (it never enters the dwell-time likelihood); unused hidden Eject/Decay
#            not fitted
# SG_DWELL_PRIORS=elongation restores the old dwell-time R priors for comparison: every R step
# (Rshift and Eject) R/elongation, CV SG_PRIORCV_R, elongation SG_ELONGATION_GENE=3.2 /
# SG_ELONGATION_ENHANCER=22 min (folder gets "-elong"). Add SG_TIE_RSHIFT=false to reproduce the
# old 08 staging exactly (it had no ties).
#
# Layout:
#   data    <SG_DWELL_ROOT>/<source>/<sample>_<datacond>_<DT>.csv   e.g. dwelltimes/model/3Prime_gene_ON.csv
#           (bin, count; bins d, 2d, ...; raw event counts)
#   folder  results/fig23-dwell-<source>-<datacond>-<SG_TAG>[-elong][-freeR]
#   key     <sample>-dt-<model>-<datacond>                           e.g. 3Prime-dt-3301hR23-gene
#   swarm   swarm-<folder>/fit.swarm (one per folder)
#
# Environment (defaults):
#   SG_ROOT=/data/Larsonlab/Nadya/StochasticGene  SG_PROJECT=/data/$USER/sg201
#   SG_DWELL_ROOT=dwelltimes  SG_SOURCES=model  SG_DATACONDS=gene,enhancer
#   SG_SAMPLES_LIST=3Prime,5Prime  SG_FROM_TAG=2026-12-04
#   SG_TAG=<date>-median-propcv01-24h  SG_DTTYPE=ON,OFF
#   SG_MODELS (full names, overrides the filters)  SG_CONFIGS=301,...,505  SG_TOPOLOGIES=(all 10)
#   SG_MAXTIME=86400  SG_SAMPLESTEPS=10^12  SG_SAMPLE_STRIDE=1000  SG_NCHAINS=16  SG_PROPCV=0.1
#   SG_WRITESAMPLES=true  SG_MEM_GB=32  SG_WALL_PAD_HOURS=2
#   SG_DWELL_PRIORS=trace  SG_TIE_RSHIFT=true  SG_GIOR_PATCH=true  SG_WORKER_GUARD=true
#   prior values: SG_PRIOR_G, SG_PRIORCV_G, SG_PRIOR_INITIATE, SG_PRIORCV_INITIATE,
#   SG_RSHIFT_MINUTES, SG_PRIORCV_R, SG_EJECT_RATE, SG_PRIORCV_EJECT, SG_GIOR_GAMMA,
#   SG_GIOR_GAMMA_CV (all read by fig23_common.jl, same defaults as the trace fits)
#
#   SG_FROM_TAG=<tag of the completed folders> SG_TAG=<new tag> julia --project=$SG_PROJECT 30_re_stage_dwell_expanded.jl
# then run the printed submit line(s); afterwards 31_dwell_report.jl on the result folders.

include(joinpath(@__DIR__, "fig23_common.jl"))

# ------------------------------------------------------------------------------------------
# settings
# ------------------------------------------------------------------------------------------
const MAXTIME = envfloat("SG_MAXTIME", 86400.0)            # another 24 h of sampling
const SAMPLESTEPS = envint("SG_SAMPLESTEPS", 10^12)        # never reached
const STRIDE = envint("SG_SAMPLE_STRIDE", 1000)
const NCHAINS = envint("SG_NCHAINS", 16)
const PROPCV = envfloat("SG_PROPCV", 0.1)
const WRITESAMPLES = envbool("SG_WRITESAMPLES", true)
const WALL_PAD_HOURS = envint("SG_WALL_PAD_HOURS", 2)
const MEM_GB = envint("SG_MEM_GB", 32)
const FROM_TAG = envstr("SG_FROM_TAG", "2026-12-04")
const TAG = envstr("SG_TAG", "$(Dates.today())-median-propcv01-24h")
const DWELL_ROOT = envstr("SG_DWELL_ROOT", "dwelltimes")
const SOURCES = csvlist("SG_SOURCES", "model")
const DATACONDS = csvlist("SG_DATACONDS", "gene,enhancer")
const SAMPLES = csvlist("SG_SAMPLES_LIST", "3Prime,5Prime")

const DTTYPE = csvlist("SG_DTTYPE", "ON,OFF")
(!isempty(DTTYPE) && all(in(("ON", "OFF")), DTTYPE)) ||
    error("SG_DTTYPE must be a nonempty subset of ON,OFF, got $(join(DTTYPE, ','))")

const DWELL_PRIORS = lowercase(envstr("SG_DWELL_PRIORS", "trace"))
DWELL_PRIORS in ("trace", "elongation") || error("SG_DWELL_PRIORS must be trace or elongation, got $DWELL_PRIORS")
# Old dwell-time R priors (SG_DWELL_PRIORS=elongation only): total elongation time per condition
const ELONGATION = Dict(
    "gene" => envfloat("SG_ELONGATION_GENE", 3.2),
    "enhancer" => envfloat("SG_ELONGATION_ENHANCER", 22.0),
)
DWELL_PRIORS == "elongation" && !all(in(keys(ELONGATION)), DATACONDS) &&
    error("SG_DWELL_PRIORS=elongation knows elongation times only for $(join(keys(ELONGATION), ',')), got SG_DATACONDS=$(join(DATACONDS, ','))")
const FOLDER_SUFFIX =(DWELL_PRIORS == "elongation" ? "-elong" : "") * (TIE_RSHIFT ? "" : "-freeR")
resultfolder_name(source, datacond; tag=TAG) = "fig23-dwell-$source-$datacond-$tag$FOLDER_SUFFIX"

# ------------------------------------------------------------------------------------------
# rates, priors, fitted parameters, ties
# ------------------------------------------------------------------------------------------
# Promoter block (single unit, or unit 2 of a hidden-unit model):
#   G transitions | Initiate | Rshift_1..Rshift_{R-1} | Eject | Decay
function promoter_layout(m)
    nt = length(m.transitions); n = nrates(m)
    n == nt + m.R + 2 || error("$(m.name): unexpected rate count $n (splicing is not supported here)")
    (G=collect(1:nt), initiate=nt + 1, rshift=collect(nt+2:nt+m.R), eject=nt + 1 + m.R, decay=n, n=n)
end

function promoter_priors(m, datacond)
    L = promoter_layout(m)
    mean = zeros(L.n); cv = zeros(L.n)
    mean[L.G] .= PRIOR_G; cv[L.G] .= PRIORCV_G
    mean[L.initiate] = PRIOR_INITIATE; cv[L.initiate] = PRIORCV_INITIATE
    if DWELL_PRIORS == "trace"
        mean[L.rshift] .= 1 / RSHIFT_MINUTES; cv[L.rshift] .= PRIORCV_R
        mean[L.eject] = EJECT_RATE; cv[L.eject] = PRIORCV_EJECT
    else                                   # old dwell-time staging: every R step R/elongation
        mean[L.rshift] .= m.R / ELONGATION[datacond]; cv[L.rshift] .= PRIORCV_R
        mean[L.eject] = m.R / ELONGATION[datacond]; cv[L.eject] = max(PRIORCV_R, 0.25)
    end
    mean[L.decay] = DECAY_PLACEHOLDER; cv[L.decay] = 0.1
    return mean, cv
end

"Fitted indices and tied groups of the promoter block (local indices)."
function promoter_fitted(m)
    L = promoter_layout(m)
    tie = TIE_RSHIFT && length(L.rshift) > 1
    fitted = sort(vcat(L.G, L.initiate, tie ? [L.rshift[1]] : L.rshift, L.eject))   # Decay not fitted
    ties = tie ? [L.rshift] : Vector{Int}[]
    return fitted, ties
end

elongation_of(m, datacond) = DWELL_PRIORS == "trace" ? m.R * RSHIFT_MINUTES : ELONGATION[datacond]

function single_unit_fields(m, datacond)
    pm, pcv = promoter_priors(m, datacond)
    fitted, ties = promoter_fitted(m)
    return (
        G=m.G, R=m.R, S=m.S, insertstep=m.insertstep,
        transitions=m.transitions,
        onstates=[Int[] for _ in DTTYPE],
        fittedparam=fitted,
        fixedeffects=Tuple(ties),
        priormean=pm, priorcv=pcv,
        elongationtime=elongation_of(m, datacond),
    )
end

"Number of rates of the hidden regime unit (G=2, R=0): k_f, k_b, Eject, Decay."
const N_HIDDEN = num_rates(GIOR_REGIME, 0, 0, 1)

"Coupling of a hidden-unit dwell model: unit 1 (hidden) state 2 -> each target rate of unit 2."
dwell_coupling(m) = ((1, 2), [(1, 2, 2, t) for t in m.target_rates], fill(:activate, length(m.target_rates)))

function hidden_fields(m, datacond)
    n1 = N_HIDDEN
    n1 == 4 || error("hidden regime unit has $n1 rates, expected 4 (k_f, k_b, Eject, Decay)")
    pm2, pcv2 = promoter_priors(m, datacond)
    n2 = length(pm2)
    ng = length(m.target_rates)
    ng >= 1 || error("$(m.name): hidden-unit model without targets")
    pm = vcat(PRIOR_G, PRIOR_G, HIDDEN_EJECT_PLACEHOLDER, DECAY_PLACEHOLDER, pm2, fill(GIOR_GAMMA, ng))
    pcv = vcat(PRIORCV_G, PRIORCV_G, 0.1, 0.1, pcv2, fill(GIOR_GAMMA_CV, ng))
    f2, ties2 = promoter_fitted(m)
    fitted = vcat(1, 2, n1 .+ f2, collect(n1+n2+1:n1+n2+ng))
    ties = [n1 .+ t for t in ties2]
    return (
        G=(2, m.G), R=(0, m.R), S=(0, m.S), insertstep=(1, m.insertstep),
        transitions=(GIOR_REGIME, m.transitions),
        coupling=dwell_coupling(m),
        onstates=[[[2] for _ in DTTYPE], [Int[] for _ in DTTYPE]],
        dwell_specs=[(unit=2, onstates=[Int[] for _ in DTTYPE], dttype=copy(DTTYPE))],
        noisepriors=[Float64[], Float64[]],     # coupled models need one (empty) entry per unit
        fittedparam=fitted,
        fixedeffects=Tuple(ties),
        priormean=pm, priorcv=pcv,
        elongationtime=elongation_of(m, datacond),
    )
end

model_fields(m, datacond) = m.hidden ? hidden_fields(m, datacond) : single_unit_fields(m, datacond)

function run_row(m; key, datapath, datacond, resultfolder, source)
    fromfolder = resultfolder_name(source, datacond; tag=FROM_TAG)
    fromfolder != resultfolder || error("$key: source and destination folders must differ; set a new SG_TAG")
    fromdir = joinpath(ROOT, "results", fromfolder)
    specfile = joinpath(fromdir, "info_$key.jld2")
    ratefile = joinpath(fromdir, "rates_$key.txt")
    isfile(specfile) || error("$key: previous run specification not found: $specfile")
    isfile(ratefile) || error("$key: previous rates not found: $ratefile")
    isfile(joinpath(ROOT, "results", resultfolder, "rates_$key.txt")) &&
        error("$key: destination already has fitted rates; choose a new SG_TAG")
    spec = StochasticGene.read_run_spec(specfile)
    initial = Float64.(vec(StochasticGene.readrates(ratefile, StochasticGene.get_row("median"))))
    length(initial) == length(spec[:priormean]) || error("$key: median rate vector has the wrong length")
    all(x -> isfinite(x) && x > 0, initial) || error("$key: median rates must be finite and positive")
    spec[:nchains] == NCHAINS || error("$key: SG_NCHAINS must match the previous run ($(spec[:nchains]))")
    # Completed specs can omit the legacy dttype loading hint. Recover it from the same input files.
    if !haskey(spec, :dttype)
        spec[:dttype] = map(spec[:datapath]) do path
            matched = match(r"_(ON|OFF)\.csv$", basename(path))
            matched === nothing && error("$key: cannot recover dwell type from $path")
            String(matched[1])
        end
    end
    # These are the only fitting changes. In particular, priormean/priorcv, fittedparam,
    # ties, warmupsteps, sample_stride and every other saved setting are retained.
    spec[:rinit] = initial
    spec[:ratetype] = "median"
    spec[:maxtime] = MAXTIME
    spec[:propcv] = PROPCV
    spec[:resultfolder] = resultfolder
    return (; spec...)
end

# ------------------------------------------------------------------------------------------
# data checks (as dwelltime_staging_common.jl)
# ------------------------------------------------------------------------------------------
# Mirror how fit() resolves datapath entries: as-is, then under ROOT, then under ROOT/data.
function find_data(path)
    for p in (path, joinpath(ROOT, path), joinpath(ROOT, "data", path))
        ispath(p) && return p
    end
    return nothing
end

# Bins must be uniform and run d, 2d, 3d, ... (dwelltimeCDF prepends 2*bins[1]-bins[2] = 0).
function check_histogram(file)
    c = StochasticGene.readfile(file)
    size(c, 2) >= 2 || error("$file must have two columns (bin, count)")
    bins = Float64.(c[:, 1])
    vals = Float64.(c[:, 2])
    length(bins) >= 2 || error("$file needs at least two bins")
    d = diff(bins)
    all(abs.(d .- d[1]) .<= 1e-6 * max(d[1], 1.0)) || error("$file bins are not uniform")
    abs(2 * bins[1] - bins[2]) <= 1e-6 * max(bins[2], 1.0) ||
        error("$file first bin is $(bins[1]) but spacing is $(d[1]); bins must run d, 2d, 3d, ...")
    all(vals .>= 0) || error("$file has negative values")
    total = sum(vals)
    total > 0 || error("$file sums to zero")
    isapprox(total, 1.0; atol=1e-6) &&
        @warn "$file sums to 1.0 - it looks normalized; write raw event counts so sample size weights the fit."
    return (nbins=length(bins), width=d[1], tmax=bins[end], total=total)
end

# ------------------------------------------------------------------------------------------
# printing
# ------------------------------------------------------------------------------------------
function describe(m)
    base = m.G == 2 ? "2-state" : m.topology in ("none", "cyc", "kp") ?
           "3-state " * Dict("none" => "linear", "cyc" => "cyclic", "kp" => "kinetic proofreading")[m.topology] :
           "3-state linear"
    m.hidden || return "$base, R$(m.R) S$(m.S) I$(m.insertstep)"
    return "$base + hidden regime -> $(join(m.targets, '+')) (promoter rates $(join(m.target_rates, ','))), R$(m.R) S$(m.S) I$(m.insertstep)"
end

function print_settings(models)
    println("models            : ", length(models), " per data unit")
    for m in models
        f = model_fields(m, first(DATACONDS))
        println("  ", rpad(m.name, 16), rpad(describe(m), 78), " fitted=", f.fittedparam,
                isempty(f.fixedeffects) ? "" : " ties=$(collect(f.fixedeffects))")
    end
    println("dwell types       : ", join(DTTYPE, ", "))
    println("previous tag      : ", FROM_TAG)
    println("initial rates     : each previous fit's median rates")
    println("priors / settings : copied from the previous saved run specifications")
    println("Rshift            : ", TIE_RSHIFT ? "all tied to Rshift_1 (fixedeffects)" : "each fitted separately",
            "; Decay not fitted")
end

# ------------------------------------------------------------------------------------------
# staging
# ------------------------------------------------------------------------------------------
# Write info_<key>.jld2 + fit scripts + fit.swarm/fit.commands, check the round trip, add the
# coupled dwell-time patch to the hidden-unit fit scripts, and print the submit line.
function stage!(runs; swarmdir, resultfolder)
    isempty(runs) && error("nothing to stage")
    keys_ = [r.key for r in runs]
    length(unique(keys_)) == length(keys_) || error("run keys are not unique")
    for r in runs
        length(r.priormean) == length(r.priorcv) || error("$(r.key): priorcv length must match priormean")
        all(>(0), r.priormean) || error("$(r.key): priormean must be positive")
        length(r.dttype) == length(r.datapath) || error("$(r.key): one data file per dwell type")
        all(isempty, r.noisepriors) || error("$(r.key): dwell-time fits carry no noise parameters")
        n = length(r.priormean)
        all(in(1:n), r.fittedparam) || error("$(r.key): fitted index outside 1:$n")
        for t in r.fixedeffects
            t[1] in r.fittedparam || error("$(r.key): tie leader $(t[1]) is not fitted")
            isempty(intersect(t[2:end], r.fittedparam)) || error("$(r.key): tied index also fitted")
        end
    end

    isdefined(StochasticGene, :stage_write_run_specs) ||
        error("this script requires StochasticGene.stage_write_run_specs")
    out = StochasticGene.stage_write_run_specs(
        Any[r for r in runs];
        resultfolder=resultfolder,
        root=ROOT,
        filedir=swarmdir,
        juliafile="fitscript",
        swarmfile="fit",
        commandfile="fit.commands",
        nchains=NCHAINS,
        nthreads=1,
        project=PROJECT,
    )

    # Round-trip check of what fit(; key=...) will read.
    for r in runs
        specfile = joinpath(ROOT, "results", r.resultfolder, "info_$(r.key).toml")
        spec = StochasticGene.read_run_spec(specfile)
        for field in (:fittedparam, :fixedeffects, :priormean, :priorcv, :G, :R, :S, :insertstep, :transitions,
                      :dttype, :onstates, :datapath, :datatype, :datacond, :maxtime, :samplesteps,
                      :sample_stride, :warmupsteps, :nchains, :rinit, :ratetype, :propcv)
            haskey(spec, field) || error("$(r.key): $field absent after staging")
            spec[field] == getproperty(r, field) || error("$(r.key): $field changed during staging")
        end
        if haskey(r, :coupling) && !isempty(r.coupling)
            spec[:coupling] == r.coupling || error("$(r.key): coupling changed during staging")
            haskey(spec, :dwell_specs) && !isempty(spec[:dwell_specs]) ||
                error("$(r.key): dwell_specs absent after staging")
        end
    end
    println("spec check        : all ", length(runs), " specs round-tripped ok")

    # Hidden-unit (coupled) runs: load the coupled dwell-time patch on every worker, so they run
    # on a StochasticGene without the fix. The patch skips itself if the fix is present.
    coupled_keys = Set(r.key for r in runs if haskey(r, :coupling) && !isempty(r.coupling))
    if !isempty(coupled_keys) && envbool("SG_GIOR_PATCH", true)
        patch_src = joinpath(@__DIR__, "stochasticgene_coupled_dwell_patch.jl")
        isfile(patch_src) || error("patch file not found: $patch_src")
        patch_dst = joinpath(abspath(swarmdir), basename(patch_src))
        cp(patch_src, patch_dst; force=true)
        npatched = 0
        for (k, script) in zip(out.keys, out.scripts)
            k in coupled_keys || continue
            lines = readlines(script)
            i = findfirst(l -> occursin("using StochasticGene", l), lines)
            i === nothing && error("$script: no `using StochasticGene` line to patch after")
            insert!(lines, i + 1, "@everywhere include($(repr(patch_dst)))")
            write(script, join(lines, "\n") * "\n")
            npatched += 1
        end
        npatched == length(coupled_keys) || error("patched $npatched of $(length(coupled_keys)) coupled fit scripts")
        println("coupled patch     : ", npatched, " hidden-unit fit scripts load ", patch_dst)
    end

    envbool("SG_WORKER_GUARD", true) ? guard_swarm!(swarmdir) : mkpath(joinpath(swarmdir, "logs"))
    write(joinpath(swarmdir, "expected_commands.txt"), string(length(runs)), "\n")

    wall = ceil(Int, MAXTIME / 3600) + WALL_PAD_HOURS
    println("runs              : ", length(runs))
    println("results           : ", joinpath(ROOT, "results", resultfolder))
    println("swarm             : ", joinpath(swarmdir, "fit.swarm"))
    println("maxtime           : ", MAXTIME, " s (", round(MAXTIME / 3600, digits=1), " h); samplesteps ",
            SAMPLESTEPS, " (not limiting); stride ", STRIDE, "; chains ", NCHAINS, "; propcv ", PROPCV)
    println("submit            : cd $swarmdir && swarm -f fit.swarm -g $MEM_GB -t $(NCHAINS + 2) ",
            "--time $(lpad(wall, 2, '0')):00:00 --module julialang --logdir logs")
    return out
end

# ------------------------------------------------------------------------------------------
# main: one results folder + swarm per source x datacond (keys do not contain the source)
# ------------------------------------------------------------------------------------------
const MODELS = model_list()
all(m -> m.S == 0, MODELS) || error("splicing models are not part of this analysis")
print_settings(MODELS)

submits = String[]
staged = String[]
for source in SOURCES, datacond in DATACONDS
    folder = resultfolder_name(source, datacond)
    println("\n================  ", folder, "  ================")
    runs = Any[]
    found = 0
    for sample in SAMPLES
        datapath = [joinpath(DWELL_ROOT, source, "$(sample)_$(datacond)_$(dt).csv") for dt in DTTYPE]
        got = map(find_data, datapath)
        label = "$source/$(sample)_$datacond"
        if any(isnothing, got)
            println("  skip (no data)  ", label, "  missing: ", join(datapath[isnothing.(got)], ", "))
            continue
        end
        found += 1
        for (dt, f) in zip(DTTYPE, got)
            s = check_histogram(f)
            println("  ", rpad("$label $dt", 40), " nbins=", lpad(s.nbins, 4), " d=", round(s.width, digits=4),
                    " tmax=", lpad(round(s.tmax, digits=1), 7), " events=", lpad(round(Int, s.total), 7))
        end
        for m in MODELS
            push!(runs, run_row(m; key="$(sample)-dt-$(m.name)-$(datacond)", datapath=datapath,
                                datacond=datacond, resultfolder=folder, source=source))
        end
    end
    if found == 0
        println("  no data for this group under $ROOT or $ROOT/data ($DWELL_ROOT/$source), skipped")
        continue
    end
    println("units with data   : ", found, "; models per unit ", length(MODELS))
    swarmdir = joinpath(ROOT, "swarm-" * folder)
    stage!(runs; swarmdir=swarmdir, resultfolder=folder)
    push!(staged, folder)
    push!(submits, "cd $swarmdir && swarm -f fit.swarm -g $MEM_GB -t $(NCHAINS + 2) --time " *
                   "$(lpad(ceil(Int, MAXTIME / 3600) + WALL_PAD_HOURS, 2, '0')):00:00 --module julialang --logdir logs")
end

isempty(submits) && error("no dwell-time files found under $ROOT or $ROOT/data ($DWELL_ROOT/<source>/<sample>_<datacond>_<DT>.csv)")
println("\nsubmit all:")
foreach(s -> println("  ", s), submits)
println("then: julia --project=\$SG_PROJECT ", joinpath(@__DIR__, "31_dwell_report.jl"), " ",
        join(staged, " "))
