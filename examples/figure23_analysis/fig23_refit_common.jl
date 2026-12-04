# fig23_refit_common.jl -- shared code of the second-round staging scripts
# (21_stage_task2a_ownfrozen.jl and 22_stage_task2b_reffrozen.jl). Included after fig23_common.jl.
# Nothing here stages or writes anything except the init-rate and provenance files the scripts ask for.
#
# Second round (both tasks): noise (all per-trace and per-sample parameters), every Rshift rate and
# Eject are FROZEN; G transitions, Initiate and the hidden-unit parameters (k_f, k_b, gammas) are fitted
# with the same priors as Task 1. Frozen values come from row SG_RATETYPE (median by default) of a
# rates_<key>.txt file and are written into all four rows of a new init-rate file (as script 13).
#
# Which value goes into which block (classic hierarchical rate files = hyper block 1 (population),
# hyper block 2 (spread), then one block per trace, in the order the traces are read):
#   * a parameter that was fitted PER TRACE in the source fit (noise offsets 1, 3) is copied block by
#     block, i.e. per trace by trace position;
#   * every other frozen parameter (Rshift, Eject, noise offsets 2, 4) takes the population value
#     (hyper block 1) in the population block AND in every trace block. With method=(Tsit5(), true) the
#     likelihood takes the kinetic rates from the population block and the noise parameters of each trace
#     from that trace's block; StochasticGene copies FITTED shared parameters into the trace blocks only
#     inside the likelihood, so in a rates file the trace-block columns of the shared noise SDs (and of
#     Rshift/Eject) still hold their starting values. Once these parameters are no longer fitted the
#     trace-block values are what the likelihood uses for the noise SDs, so they must be set to the fitted
#     population value. (Script 13 copies every block column as it is, which freezes the noise SDs of the
#     traces at their Task-1 starting values.)
#   * hyper block 2 (population spread) is copied block by block; it is not used for frozen parameters.
# Rate-file labels differ between single-unit and hidden-unit (coupled) fits ("Rshift_1" vs "Rshift1_1",
# "noiseparam_3" vs "noiseparam1_3"); canonical_label() maps unit-1 labels of coupled files to the
# single-unit names, so values are matched by label across the two kinds.

using Statistics

const RATETYPE = String(strip(envstr("SG_RATETYPE", "median")))   # fit() needs a String here (joint path)
RATETYPE in ("ml", "mean", "median", "last") || error("SG_RATETYPE must be ml|mean|median|last, got $(repr(RATETYPE))")
const ONLY = csvlist("SG_ONLY", "")
const COND_FILTER = csvlist("SG_CONDITIONS", "gene,enhancer")
const NOISE_LABELS = ["noiseparam_$i" for i in 1:4]

# ------------------------------------------------------------------------------------------
# keys
# ------------------------------------------------------------------------------------------
const KEY_SEPARATE = r"^(?<sample>.+)-tr-(?<model>\d{4}[A-Za-z0-9]+)-(?<cond>gene|enhancer)$"
const KEY_JOINT = r"^(?<sample>.+)-trs-(?<model>\d{4}[A-Za-z0-9]+)-(?<cond>gene|enhancer)$"

"Parse a Task-1 key: (joint, sample, model name, condition); nothing if it is not a Task-1 trace key."
function parse_task_key(key::AbstractString)
    m = match(KEY_SEPARATE, key)
    m !== nothing && return (joint=false, sample=String(m[:sample]), model=String(m[:model]), cond=String(m[:cond]))
    m = match(KEY_JOINT, key)
    m !== nothing && return (joint=true, sample=String(m[:sample]), model=String(m[:model]), cond=String(m[:cond]))
    return nothing
end

datacond_label(d) = d isa AbstractString ? String(d) : String(first(d))

"Finished runs of a results folder: info toml + jld2 + rates file. Returns (finished, skipped)."
function finished_runs(dir)
    isdir(dir) || error("results folder not found: $dir")
    done = NamedTuple[]
    skipped = String[]
    for f in sort(readdir(dir))
        (startswith(f, "info_") && endswith(f, ".toml")) || continue
        toml = joinpath(dir, f)
        if !isfile(StochasticGene.info_jld2_path(toml))
            push!(skipped, "$f (no .jld2)")
            continue
        end
        spec = StochasticGene.read_run_spec(toml)
        key = String(spec[:key])
        ratefile = joinpath(dir, "rates_" * key * ".txt")
        if !isfile(ratefile)
            push!(skipped, "$key (no rates file: run not finished?)")
            continue
        end
        push!(done, (; key, spec, ratefile, toml))
    end
    return done, skipped
end

# ------------------------------------------------------------------------------------------
# rate files
# ------------------------------------------------------------------------------------------
"Header and the four rows (ml, mean, median, last) of a rates file."
function read_ratefile(path)
    lines = readlines(path)
    length(lines) >= 5 || error("$path should have a header and 4 rows (ml, mean, median, last)")
    hdr = String.(strip.(split(lines[1], ',')))
    rows = [parse.(Float64, split(lines[1+i], ',')) for i in 1:4]
    all(r -> length(r) == length(hdr), rows) || error("$path: rows and header differ in length")
    return (; path, hdr, rows)
end

"Unit-1 labels of coupled files mapped to the single-unit names; 'hyper_' prefix removed."
function canonical_label(h::AbstractString)
    s = startswith(h, "hyper_") ? h[7:end] : String(h)
    return replace(s, r"^Rate1_" => "Rate_", r"^Initiate1$" => "Initiate", r"^Rshift1_" => "Rshift_",
                   r"^Eject1$" => "Eject", r"^Decay1$" => "Decay", r"^noiseparam1_" => "noiseparam_")
end

is_noise_label(l) = startswith(l, "noiseparam_")
is_rshift_label(l) = startswith(l, "Rshift_")
is_eject_label(l) = l == "Eject"
is_frozen_label(l) = is_noise_label(l) || is_rshift_label(l) || is_eject_label(l)

"""
Block structure of a classic hierarchical trace run: block size, number of hyper blocks, number of
trace blocks, canonical labels of one block, per-trace (individual) indices, model.
"""
function classic_structure(spec, rf)
    h = spec[:hierarchical]
    (h isa Tuple && length(h) == 3) || error("$(spec[:key]): expected classic hierarchical=(nhyper, individual, fixed)")
    pk = parse_task_key(String(spec[:key]))
    pk === nothing && error("$(spec[:key]): not a Task-1 trace key (<sample>-tr-<model>-<condition>)")
    m = model_spec(pk.model)
    L = layout(m)
    # model in the key must be the model in the spec
    G = spec[:G] isa Tuple ? spec[:G][1] : spec[:G]
    R = spec[:R] isa Tuple ? spec[:R][1] : spec[:R]
    I = spec[:insertstep] isa Tuple ? spec[:insertstep][1] : spec[:insertstep]
    tr = spec[:transitions] isa Tuple && first(spec[:transitions]) isa Tuple ? spec[:transitions][1] : spec[:transitions]
    (G, R, I, collect(tr)) == (m.G, m.R, m.insertstep, collect(m.transitions)) ||
        error("$(spec[:key]): spec (G=$G R=$R insertstep=$I $tr) is not model $(m.name)")
    (spec[:G] isa Tuple) == m.hidden || error("$(spec[:key]): coupled spec / hidden-unit model mismatch")
    nall = L.nall
    rem(length(rf.hdr), nall) == 0 || error("$(spec[:key]): $(length(rf.hdr)) columns is not a multiple of block size $nall")
    nblocks = length(rf.hdr) ÷ nall
    nhyper = Int(h[1])
    labels = canonical_label.(rf.hdr[1:nall])
    for b in 2:nblocks
        canonical_label.(rf.hdr[(b-1)*nall+1:b*nall]) == labels || error("$(spec[:key]): block $b labels differ from block 1")
    end
    # canonical labels must sit where layout() puts them
    labels[L.initiate] == "Initiate" && labels[L.eject] == "Eject" && labels[L.noise] == NOISE_LABELS &&
        all(k -> labels[L.rshift[k]] == "Rshift_$k", eachindex(L.rshift)) ||
        error("$(spec[:key]): rate-file labels $(labels) do not match the layout of $(m.name)")
    return (; m, L, nall, nhyper, nblocks, ntr=nblocks - nhyper, labels, individual=Int.(collect(h[2])))
end

col(st, b, j) = (b - 1) * st.nall + j

"""
Value of canonical label `label` for block `b` of the SOURCE file (row vector `row`), following the
rules in the header: per-trace parameters by block, others from the population block (hyper block 1)
in block 1 and every trace block, hyper blocks > 1 by block.
"""
function classic_source_value(st, row, label, b)
    j = findfirst(==(label), st.labels)
    j === nothing && error("label $label not in source file")
    1 <= b <= st.nblocks || error("block $b not in source file ($(st.nblocks) blocks)")
    if j in st.individual || (2 <= b <= st.nhyper)
        return row[col(st, b, j)]
    end
    return row[j]
end

"""
Source label for a candidate label. Rshift: when the candidate and source R differ, the source's
per-step Rshift value (all its Rshift rates must be equal, as in the tied Task-1 fits) is used for
every Rshift of the candidate; otherwise the same label. Other labels: the same label.
"""
function source_label(label, cand_m, src_st, src_row)
    is_rshift_label(label) || return label
    src_rs = [l for l in src_st.labels if is_rshift_label(l)]
    isempty(src_rs) && error("source model has no Rshift rates")
    vals = [src_row[findfirst(==(l), src_st.labels)] for l in src_rs]
    if all(v -> v == vals[1], vals)
        return "Rshift_1"
    end
    cand_m.R == src_st.m.R || error("source Rshift rates differ ($(vals)) and R differs (source $(src_st.m.R), candidate $(cand_m.R)): no per-step value to copy")
    return label
end

"""
Build the init-rate rows of a classic candidate: candidate's own four rows, with every frozen column
(all blocks) set to the source value of row `ratetype` in all four rows. Returns rows, frozen columns,
the copied values and a description of what came from where.
"""
function classic_frozen_rows(cand_st, cand_rf, src_st, src_rf, ratetype)
    cand_st.ntr == src_st.ntr || error("trace blocks differ: candidate $(cand_st.ntr), source $(src_st.ntr)")
    srow = src_rf.rows[StochasticGene.get_row(ratetype)]
    js = [j for j in eachindex(cand_st.labels) if is_frozen_label(cand_st.labels[j])]
    cols = Int[]; vals = Float64[]
    for b in 1:cand_st.nblocks, j in js
        lab = source_label(cand_st.labels[j], cand_st.m, src_st, srow)
        push!(cols, col(cand_st, b, j))
        push!(vals, classic_source_value(src_st, srow, lab, b))
    end
    rows = [copy(r) for r in cand_rf.rows]
    for r in rows
        r[cols] = vals
        all(isfinite, r) || error("NaN/Inf in init rates")
    end
    return (; rows, cols, vals, js)
end

"Population and per-trace values of the frozen parameters, for printing and the provenance file."
function classic_frozen_summary(st, row)
    lab(j) = st.labels[j]
    val(l, b=1) = row[col(st, b, findfirst(==(l), st.labels))]
    rshift = [l => val(l) for l in st.labels if is_rshift_label(l)]
    eject = val("Eject")
    noise_pop = [l => val(l) for l in NOISE_LABELS]
    pertrace = Dict(l => [val(l, b) for b in st.nhyper+1:st.nblocks] for l in NOISE_LABELS)
    return (; rshift, eject, noise_pop, pertrace)
end

# ------------------------------------------------------------------------------------------
# joint (shared-parameter) rate files: one column per parameter, label <base>_<owner>
# ------------------------------------------------------------------------------------------
joint_is_frozen(h) = occursin("noiseparam", h) || startswith(h, "Rshift_") || startswith(h, "Eject_") || h == "Eject"
const JOINT_RSHIFT = r"^Rshift_(\d+)_(.*)$"

function joint_source_label(h, cand_R, src_hdr, src_row, src_R)
    m = match(JOINT_RSHIFT, h)
    if m !== nothing
        owner = m[2]
        idx = [i for (i, l) in enumerate(src_hdr) if (mm = match(JOINT_RSHIFT, l); mm !== nothing && mm[2] == owner)]
        isempty(idx) && error("no Rshift_*_$owner column in the source file")
        vals = src_row[idx]
        all(v -> v == vals[1], vals) && return src_hdr[idx[1]]
        cand_R == src_R || error("source Rshift rates differ and R differs: no per-step value to copy")
    end
    h in src_hdr || error("column $h not in the source file")
    return h
end

function joint_frozen_rows(cand_rf, cand_R, src_rf, src_R, ratetype)
    srow = src_rf.rows[StochasticGene.get_row(ratetype)]
    cols = findall(joint_is_frozen, cand_rf.hdr)
    isempty(cols) && error("no frozen columns found in $(cand_rf.path)")
    vals = [srow[findfirst(==(joint_source_label(cand_rf.hdr[c], cand_R, src_rf.hdr, srow, src_R)), src_rf.hdr)] for c in cols]
    rows = [copy(r) for r in cand_rf.rows]
    for r in rows
        r[cols] = vals
        all(isfinite, r) || error("NaN/Inf in init rates")
    end
    return (; rows, cols, vals)
end

# ------------------------------------------------------------------------------------------
# writing and checks
# ------------------------------------------------------------------------------------------
function write_init_ratefile(path, hdr, rows)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, join(hdr, ","))
        for r in rows
            println(io, join(r, ","))
        end
    end
    return path
end

"""
Turn a Task-1 spec into a second-round spec: frozen noise/Rshift/Eject, fitted G, Initiate and
hidden-unit parameters, same priors. `frozen_base` are the frozen indices of one block (classic) or
base indices (joint); ties that touch a frozen parameter are dropped (Rshift is no longer fitted).
"""
function refit_spec!(spec, m, into, initfile; maxtime, nchains, ratetype, propcv, frozen_all)
    joint = get(spec, :shared_parameters, nothing) !== nothing
    newfit = refit_indices(m)
    ties = spec[:fixedeffects]
    keep = Tuple([g for g in ties if isempty(intersect(g, frozen_all))])
    for g in keep
        any(in(frozen_all), g) && error("$(spec[:key]): tie $g mixes frozen and fitted parameters")
    end
    spec[:resultfolder] = into
    # [review fix] stage under SG_ROOT (where the trace counts were checked and where verify_staged reads), not under
    # the root stored in the Task-1 spec: otherwise the specs are written to <old root>/results/<SG_INTO>
    spec[:root] = ROOT
    spec[:maxtime] = maxtime
    spec[:nchains] = nchains
    spec[:ratetype] = ratetype
    spec[:init_ratefile] = abspath(initfile)
    spec[:fittedparam] = newfit
    spec[:fixedeffects] = keep
    if joint
        # as script 15: proposal settings of the joint spec are kept (top-level CV for the kinetic rates)
        return spec
    end
    h = spec[:hierarchical]
    spec[:hierarchical] = (Int(h[1]), Int[], h[3])
    # as script 13: scalar proposal CV; nothing is fitted per trace any more, so the per-parameter vector
    # of the coupled Task-1 runs is not needed
    spec[:propcv] = propcv
    for k in (:propcv_rate, :propcv_noise, :proposal_cv_rates, :proposal_cv_noise)
        spec[k] = 0.0
    end
    for k in (:propcv_levels, :proposal_cv_levels)
        spec[k] = nothing
    end
    return spec
end

"Frozen indices of the whole classic vector: frozen_indices(m) in every block."
classic_frozen_all(st) = sort([col(st, b, j) for b in 1:st.nblocks for j in frozen_indices(st.m)])

"Frozen base indices of a joint spec: noise, Rshift, Eject."
function joint_frozen_base(m)
    L = layout(m)
    return sort(vcat(L.rshift, L.eject, L.noise))
end

"""
Checks after staging (as 13 / 15): spec read back as staged, no frozen parameter fitted, nothing per
trace, priors unchanged from the source spec, and the init file holds the expected value of every frozen
column in all four rows (and in the row fit() will read).
"""
function verify_staged(destdir, spec, srcspec, m, initfile, cols, vals; classic_st=nothing)
    problems = String[]
    key = String(spec[:key])
    got = StochasticGene.read_run_spec(joinpath(destdir, "info_" * key * ".toml"))
    for k in (:fittedparam, :hierarchical, :init_ratefile, :maxtime, :priormean, :priorcv, :fixedeffects, :ratetype, :propcv)
        (haskey(got, k) && got[k] == spec[k]) || push!(problems, "$key: $k not as staged")
    end
    got[:priormean] == srcspec[:priormean] || push!(problems, "$key: priormean differs from the Task-1 spec")
    got[:priorcv] == srcspec[:priorcv] || push!(problems, "$key: priorcv differs from the Task-1 spec")
    got[:fittedparam] == refit_indices(m) || push!(problems, "$key: fittedparam is not refit_indices")
    frozen_block = frozen_indices(m)
    any(in(frozen_block), got[:fittedparam]) && push!(problems, "$key: a noise/Rshift/Eject index is still fitted")
    for g in got[:fixedeffects]
        isempty(intersect(g, classic_st === nothing ? frozen_block : classic_frozen_all(classic_st))) ||
            push!(problems, "$key: tie $g still involves a frozen parameter")
    end
    if classic_st !== nothing
        isempty(got[:hierarchical][2]) || push!(problems, "$key: per-trace parameters still fitted")
    end
    rf = read_ratefile(initfile)
    for (i, r) in enumerate(rf.rows)
        r[cols] == vals || push!(problems, "$key: init file row $i frozen values differ from the source")
    end
    rr = StochasticGene.readrates(initfile, StochasticGene.get_row(String(got[:ratetype])))
    rr[cols] == vals || push!(problems, "$key: readrates row of the init file differs")
    return problems
end

# provenance csv
csvfield(x) = (s = string(x); occursin(r"[,\"\n]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s)
function write_provenance(path, rows::Vector{<:AbstractDict}, columns)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, join(columns, ","))
        for r in rows
            println(io, join([csvfield(get(r, c, "")) for c in columns], ","))
        end
    end
    return path
end
"Minimal CSV reader (fields quoted only when they hold commas or quotes, as write_provenance writes)."
function read_csv_rows(path)   # [review fix] moved here from 23_fit_table.jl so 21/22 can merge provenance files
    lines = readlines(path)
    splitline(l) = begin
        out = String[]; buf = IOBuffer(); q = false; i = 1
        cs = collect(l)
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
        out
    end
    hdr = splitline(lines[1])
    [Dict{String,Any}(zip(hdr, splitline(l))) for l in lines[2:end] if !isempty(l)]
end

"""
[review fix] Rows of an existing provenance file for keys NOT being staged now, so that staging a subset
(SG_ONLY / SG_CONDITIONS) into an existing SG_INTO keeps the provenance of the keys staged earlier instead
of overwriting the file with the new subset only.
"""
function provenance_rows_to_keep(path, staged_keys)
    isfile(path) || return Dict{String,Any}[]
    return [r for r in read_csv_rows(path) if !(get(r, "key", "") in staged_keys)]
end

fmtpairs(ps) = join(["$(first(p))=$(last(p))" for p in ps], ";")
function fmtsummary(d)
    parts = String[]
    for l in sort(collect(keys(d)))
        v = d[l]
        isempty(v) && continue
        push!(parts, "$l n=$(length(v)) min=$(minimum(v)) median=$(median(v)) max=$(maximum(v))")
    end
    join(parts, "; ")
end

"Swarm folder per condition."
refit_swarmdir(into, cond, joint) = joinpath(ROOT, joint ? "swarm-$into-joint-$cond" : "swarm-$into-$cond")

function stage_by_condition(specs_by_cond, into, nchains, maxtime, joint_flags)
    submits = String[]
    for (cond, specs) in sort(collect(specs_by_cond); by=first)
        for joint in (false, true)
            sel = [s for (s, j) in zip(specs, joint_flags[cond]) if j == joint]
            isempty(sel) && continue
            sd = refit_swarmdir(into, cond, joint)
            StochasticGene.stage_write_run_specs(
                sel; resultfolder=into, root=ROOT, filedir=sd,
                juliafile="fitscript", swarmfile="fit", commandfile="fit.commands",
                nchains=nchains, nthreads=1, project=PROJECT,
            )
            guard_swarm!(sd)
            write(joinpath(sd, "expected_commands.txt"), string(length(sel)), "\n")
            wall = ceil(Int, maxtime / 3600) + 3
            push!(submits, "cd $sd && swarm -f fit.swarm -g $(joint ? 48 : 32) -t $(nchains + 2) --time $(lpad(wall, 2, '0')):00:00 --module julialang --logdir logs   # $cond$(joint ? " joint" : ""), $(length(sel)) runs")
        end
    end
    return submits
end

"Refuse to stage into a results folder that already has rates files of the keys being staged."
function check_into(destdir, keys)
    isdir(destdir) || return
    existing = [k for k in keys if isfile(joinpath(destdir, "rates_$k.txt"))]
    isempty(existing) || error("$destdir already has rates files for $(length(existing)) of these keys (e.g. $(first(existing))); use a fresh SG_INTO")
end
