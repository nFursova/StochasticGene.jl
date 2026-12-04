# Task 2A: second-round fits, each model frozen at ITS OWN Task-1 fit.
#
# For every finished Task-1 run in SG_FROM (info_<key>.toml + rates_<key>.txt, written by
# 20_stage_task1_traces.jl), from that model's own fit:
#   frozen   noise: per-trace means (offsets 1, 3) in every trace block and per-sample SDs (offsets 2, 4);
#            ALL Rshift rates; Eject
#   fitted   G transitions, Initiate, hidden-unit k_f, k_b and gamma(s); same priors as Task 1
#   ties     the Rshift tie is dropped (Rshift is no longer fitted); nothing else is tied
# Frozen values come from row SG_RATETYPE (median by default) of rates_<key>.txt and are written into all
# four rows of a new init-rate file (<SG_INTO>-initrates/rates_<key>.txt), so no later ratetype choice can
# change them. The fitted parameters start from the same row. Block rules (per-trace values by trace
# position, population values for everything else, in every trace block): see fig23_refit_common.jl.
#
# Separate fits (classic hierarchical path, single-unit and hidden-unit models): hierarchical =
# (nhyper, Int[], fixed) as script 13, scalar proposal CV SG_PROPCV. Joint fits (shared-parameter path):
# every noiseparam, Rshift and Eject column is frozen by label as script 15 does, the kinetic proposal
# settings of the Task-1 spec are kept.
#
# Output: SG_INTO results folder (refuses to overwrite existing rates files of the staged keys), one swarm
# folder per condition (swarm-<SG_INTO>-<condition>, joint: swarm-<SG_INTO>-joint-<condition>), and
# <SG_INTO>/fig23_task2A_provenance.csv (key, source, ratetype, frozen labels and values).
#
# Run:
#   export SG_FROM=fig23-task1-<tag>
#   julia --project="$SG_PROJECT" 21_stage_task2a_ownfrozen.jl
#   # submit the printed swarm lines
#
# Environment (defaults): SG_ROOT, SG_PROJECT=/data/$USER/sg201, SG_FROM (required),
#   SG_INTO=fig23-task2A-<SG_TAG> if SG_TAG is set, else <SG_FROM>-task2A
#   SG_RATETYPE=median, SG_MAXTIME=86400, SG_NCHAINS=16, SG_PROPCV=0.05,
#   SG_ONLY (comma list of key substrings), SG_CONDITIONS=gene,enhancer (filter)

include(joinpath(@__DIR__, "fig23_common.jl"))
include(joinpath(@__DIR__, "fig23_refit_common.jl"))

const FROM = String(strip(envstr("SG_FROM", "")))
isempty(FROM) && error("SG_FROM (Task-1 results folder) must be set")
const INTO = String(strip(envstr("SG_INTO", haskey(ENV, "SG_TAG") ? "fig23-task2A-$(ENV["SG_TAG"])" : FROM * "-task2A")))
FROM == INTO && error("SG_FROM and SG_INTO must differ")
const MAXTIME = envfloat("SG_MAXTIME", 86400.0)
const NCHAINS = envint("SG_NCHAINS", 16)
const PROPCV = envfloat("SG_PROPCV", 0.05)

const SRCDIR = joinpath(ROOT, "results", FROM)
const DESTDIR = joinpath(ROOT, "results", INTO)
const INITDIR = joinpath(ROOT, "results", INTO * "-initrates")

runs, skipped = finished_runs(SRCDIR)
specs_by_cond = Dict{String,Vector{Dict{Symbol,Any}}}()
joint_by_cond = Dict{String,Vector{Bool}}()
staged = NamedTuple[]
prov = Dict{String,Any}[]
for run in runs
    key = run.key
    isempty(ONLY) || any(o -> occursin(o, key), ONLY) || continue
    pk = parse_task_key(key)
    pk === nothing && (push!(skipped, "$key (not a Task-1 trace key)"); continue)
    pk.cond in COND_FILTER || continue
    check_into(DESTDIR, [key])
    srcspec = run.spec
    spec = deepcopy(srcspec)
    m = model_spec(pk.model)
    rf = read_ratefile(run.ratefile)
    initfile = joinpath(INITDIR, "rates_" * key * ".txt")
    joint = get(spec, :shared_parameters, nothing) !== nothing
    joint == pk.joint || error("$key: key and spec disagree on joint / separate")
    srow = rf.rows[StochasticGene.get_row(RATETYPE)]
    p = Dict{String,Any}("task" => "2A", "key" => key, "source_key" => key, "source_folder" => FROM,
                         "ratetype" => RATETYPE, "model" => m.name, "condition" => pk.cond, "sample" => pk.sample,
                         "R" => m.R, "R_source" => m.R, "init_ratefile" => initfile)
    if joint
        fr = joint_frozen_rows(rf, m.R, rf, m.R, RATETYPE)
        ntr = count(h -> startswith(h, "noiseparam_1_"), rf.hdr)
        refit_spec!(spec, m, INTO, initfile; maxtime=MAXTIME, nchains=NCHAINS, ratetype=RATETYPE, propcv=PROPCV,
                    frozen_all=joint_frozen_base(m))
        st = nothing
        lab = rf.hdr[fr.cols]
        p["frozen_labels"] = join(unique([match(r"^(noiseparam_\d+|Rshift_\d+|Eject)", l).match for l in lab]), ";")
        p["Rshift"] = fmtpairs([l => v for (l, v) in zip(lab, fr.vals) if startswith(l, "Rshift_")])
        p["Eject"] = fmtpairs([l => v for (l, v) in zip(lab, fr.vals) if startswith(l, "Eject")])
        p["noise_sd"] = fmtpairs([l => v for (l, v) in zip(lab, fr.vals) if startswith(l, "noiseparam_2_") || startswith(l, "noiseparam_4_")])
        p["noise_mean_pop"] = ""
        p["pertrace_noise"] = fmtsummary(Dict(n => [v for (l, v) in zip(lab, fr.vals) if startswith(l, n * "_")] for n in ("noiseparam_1", "noiseparam_3")))
        p["ntraces"] = ntr
    else
        st = classic_structure(spec, rf)
        nload = ntraces_in(String(spec[:datapath]), datacond_label(spec[:datacond]))
        nload == st.ntr || error("$key: rates file has $(st.ntr) trace blocks but $nload traces load from $(spec[:datapath])")
        fr = classic_frozen_rows(st, rf, st, rf, RATETYPE)
        refit_spec!(spec, m, INTO, initfile; maxtime=MAXTIME, nchains=NCHAINS, ratetype=RATETYPE, propcv=PROPCV,
                    frozen_all=classic_frozen_all(st))
        newrow = copy(srow); newrow[fr.cols] = fr.vals
        s = classic_frozen_summary(st, newrow)
        p["frozen_labels"] = join(st.labels[fr.js], ";")
        p["Rshift"] = fmtpairs(s.rshift)
        p["Eject"] = s.eject
        p["noise_sd"] = fmtpairs(s.noise_pop[[2, 4]])
        p["noise_mean_pop"] = fmtpairs(s.noise_pop[[1, 3]])
        p["pertrace_noise"] = fmtsummary(Dict(l => s.pertrace[l] for l in NOISE_LABELS[NOISE_INDIVIDUAL]))
        p["ntraces"] = st.ntr
        # trace blocks whose stored Rshift/Eject/SD columns differed from the population value (rate-file artefact)
        p["trace_block_values_replaced"] = count(i -> srow[fr.cols[i]] != fr.vals[i], eachindex(fr.cols))
        ntr = st.ntr
    end
    # [review fix] the init file is written after every key has passed its checks (below)
    p["n_frozen_values"] = length(fr.cols)
    p["fittedparam"] = join(spec[:fittedparam], ";")
    push!(get!(specs_by_cond, pk.cond, Dict{Symbol,Any}[]), spec)
    push!(get!(joint_by_cond, pk.cond, Bool[]), joint)
    push!(staged, (; key, spec, srcspec, m, initfile, hdr=rf.hdr, rows=fr.rows, cols=fr.cols, vals=fr.vals, st, ntr, joint))
    push!(prov, p)
end
isempty(staged) && error("nothing to stage from $SRCDIR (check SG_FROM / SG_ONLY / SG_CONDITIONS)")
check_into(DESTDIR, [s.key for s in staged])
# all checks passed: only now write the init-rate files
foreach(s -> write_init_ratefile(s.initfile, s.hdr, s.rows), staged)

println("from      : $SRCDIR")
println("into      : $DESTDIR")
println("init rates: $INITDIR")
println("frozen    : noise (per trace and per sample), all Rshift, Eject; own fit, row = $RATETYPE")
println("fitted    : G transitions, Initiate, hidden k_f/k_b/gamma; same priors as Task 1; Rshift tie dropped")
for (s, p) in zip(staged, prov)
    println("  ", rpad(s.key, 40), " traces=", lpad(s.ntr, 4), " fitted=", s.spec[:fittedparam], " ties=", s.spec[:fixedeffects],
            " frozen values=", length(s.cols))
    println("      Rshift ", p["Rshift"], "  Eject ", p["Eject"], "  SDs ", p["noise_sd"])
end
isempty(skipped) || (println("skipped:"); foreach(s -> println("  - ", s), skipped))

submits = stage_by_condition(specs_by_cond, INTO, NCHAINS, MAXTIME, joint_by_cond)

problems = String[]
for s in staged
    append!(problems, verify_staged(DESTDIR, s.spec, s.srcspec, s.m, s.initfile, s.cols, s.vals; classic_st=s.st))
end
isempty(problems) || error("staged specs are wrong, do not submit:\n  " * join(problems, "\n  "))
println("spec check: all ", length(staged), " specs ok (no frozen index fitted, priors unchanged, frozen values in all 4 rows)")

const PROV_COLUMNS = ["task", "key", "source_key", "source_folder", "ratetype", "condition", "sample", "model", "R", "R_source",
                      "ntraces", "frozen_labels", "Rshift", "Eject", "noise_sd", "noise_mean_pop", "pertrace_noise",
                      "n_frozen_values", "trace_block_values_replaced", "fittedparam", "init_ratefile"]
# [review fix] keep provenance rows of keys staged earlier into the same SG_INTO (e.g. the other condition)
const PROV_FILE = joinpath(DESTDIR, "fig23_task2A_provenance.csv")
pf = write_provenance(PROV_FILE, vcat(provenance_rows_to_keep(PROV_FILE, Set(s.key for s in staged)), prov), PROV_COLUMNS)
println("provenance: $pf")
println("submit (one swarm per condition):")
foreach(s -> println("  ", s), submits)
