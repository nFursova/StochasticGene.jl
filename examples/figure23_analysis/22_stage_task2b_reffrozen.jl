# Task 2B: second-round fits, every candidate model frozen at ONE REFERENCE fit chosen by the user.
#
# The reference is never chosen automatically. Give either
#   SG_REF_MODEL=<model name>           (e.g. 3401none): for every sample/condition being staged the
#                                       reference is <sample>-tr-<model>-<condition> in SG_REF_FOLDER
#                                       (joint candidates: <s1>-<s2>-trs-<model>-<condition>)
# or explicit keys per dataset (these win over SG_REF_MODEL):
#   SG_REF_KEY_<CONDITION>_<SAMPLE>     e.g. SG_REF_KEY_GENE_3PRIME=3Prime-tr-3401none-gene
#   SG_REF_KEY_<CONDITION>_JOINT        e.g. SG_REF_KEY_GENE_JOINT=3Prime-5Prime-trs-3401none-gene
# Datasets without a reference are not staged (listed under "skipped"). Without any reference the script
# stops.
#
# For every finished candidate run in SG_FROM (Task-1 fits of 20_stage_task1_traces.jl):
#   frozen   from the REFERENCE fit of the SAME sample and condition (same trace folder, same trace count;
#            per-trace noise copied by trace position): noise (per-trace means, per-sample SDs), Rshift,
#            Eject, row SG_RATETYPE (median by default), by column label, into all blocks and all four
#            rows of a new init-rate file (<SG_INTO>-initrates/rates_<key>.txt)
#   Rshift   if the reference R differs from the candidate R, the reference's per-step Rshift value is
#            copied as-is to every Rshift of the candidate and Eject as-is (no rescaling of the elongation
#            time); printed and recorded in the provenance file
#   fitted   G transitions, Initiate, hidden-unit k_f, k_b, gamma(s), starting from the candidate's OWN
#            Task-1 row SG_RATETYPE; same priors as Task 1; Rshift tie dropped
# The reference can be a single-unit or a hidden-unit fit, and so can the candidate: labels are matched
# after mapping unit-1 labels of coupled rate files to the single-unit names (fig23_refit_common.jl).
#
# Output: SG_INTO results folder, one swarm per condition (swarm-<SG_INTO>-<condition>), and
# <SG_INTO>/fig23_task2B_provenance.csv (reference key/folder/ratetype, R of reference and candidate,
# frozen labels and values). Separate from Task 2A.
#
# Run:
#   export SG_FROM=fig23-task1-<tag>
#   export SG_REF_MODEL=3401none            # chosen by you
#   julia --project="$SG_PROJECT" 22_stage_task2b_reffrozen.jl
#
# Environment (defaults): SG_ROOT, SG_PROJECT=/data/$USER/sg201, SG_FROM (required),
#   SG_REF_FOLDER=SG_FROM (results folder of the reference fits), SG_REF_MODEL / SG_REF_KEY_*,
#   SG_INTO=fig23-task2B-<SG_TAG>-ref<model or "keys"> if SG_TAG is set, else <SG_FROM>-task2B-ref<model or "keys">
#   SG_RATETYPE=median, SG_MAXTIME=86400, SG_NCHAINS=16, SG_PROPCV=0.05,
#   SG_ONLY (comma list of key substrings), SG_CONDITIONS=gene,enhancer (filter)

include(joinpath(@__DIR__, "fig23_common.jl"))
include(joinpath(@__DIR__, "fig23_refit_common.jl"))

const FROM = String(strip(envstr("SG_FROM", "")))
isempty(FROM) && error("SG_FROM (folder with the candidate Task-1 fits) must be set")
const REF_FOLDER = String(strip(envstr("SG_REF_FOLDER", FROM)))
const REF_MODEL = String(strip(envstr("SG_REF_MODEL", "")))
const REF_KEYS = Dict(k => String(strip(v)) for (k, v) in ENV if startswith(k, "SG_REF_KEY_") && !isempty(strip(v)))
isempty(REF_MODEL) && isempty(REF_KEYS) && error("""
    no reference given. Task 2B needs a reference chosen by you:
      SG_REF_MODEL=<model, e.g. 3401none>   or   SG_REF_KEY_<CONDITION>_<SAMPLE>=<key> (e.g. SG_REF_KEY_GENE_3PRIME)""")
isempty(REF_MODEL) || model_spec(REF_MODEL)   # validates the name
# [review fix] the SG_TAG default also names the reference, so two references never share a folder by default
const INTO = String(strip(envstr("SG_INTO", (haskey(ENV, "SG_TAG") ? "fig23-task2B-$(ENV["SG_TAG"])" : FROM * "-task2B") *
                                     "-ref" * (isempty(REF_MODEL) ? "keys" : REF_MODEL))))
INTO in (FROM, REF_FOLDER) && error("SG_INTO must differ from SG_FROM and SG_REF_FOLDER")
const MAXTIME = envfloat("SG_MAXTIME", 86400.0)
const NCHAINS = envint("SG_NCHAINS", 16)
const PROPCV = envfloat("SG_PROPCV", 0.05)

const SRCDIR = joinpath(ROOT, "results", FROM)
const REFDIR = joinpath(ROOT, "results", REF_FOLDER)
const DESTDIR = joinpath(ROOT, "results", INTO)
const INITDIR = joinpath(ROOT, "results", INTO * "-initrates")
isdir(REFDIR) || error("reference results folder not found: $REFDIR")

"Reference key for a candidate's dataset, or nothing when no reference was given for it."
function reference_key(pk)
    envname = "SG_REF_KEY_" * uppercase(pk.cond) * "_" * (pk.joint ? "JOINT" : uppercase(pk.sample))
    haskey(REF_KEYS, envname) && return (REF_KEYS[envname], envname)
    isempty(REF_MODEL) && return nothing
    # [review fix] there are no joint (shared-parameter) fits of hidden-unit models, so SG_REF_MODEL=<hidden model>
    # has no reference for joint candidates: skip them (listed) instead of stopping the whole staging
    pk.joint && model_spec(REF_MODEL).hidden && return nothing
    return ((pk.joint ? "$(pk.sample)-trs-" : "$(pk.sample)-tr-") * "$(REF_MODEL)-$(pk.cond)", "SG_REF_MODEL")
end

const REF_CACHE = Dict{String,Any}()
function load_reference(refkey, pk)
    ref = get!(REF_CACHE, refkey) do
        toml = joinpath(REFDIR, "info_$refkey.toml")
        ratefile = joinpath(REFDIR, "rates_$refkey.txt")
        isfile(toml) || error("reference $refkey: $toml not found")
        isfile(ratefile) || error("reference $refkey: $ratefile not found (reference run not finished?)")
        spec = StochasticGene.read_run_spec(toml)
        rpk = parse_task_key(refkey)
        rpk === nothing && error("reference $refkey is not a Task-1 trace key")
        (; key=refkey, spec, rf=read_ratefile(ratefile), m=model_spec(rpk.model), pk=rpk, ratefile)
    end
    # [review fix] dataset check for EVERY candidate, not only for the first one that loads a cached reference
    (ref.pk.sample, ref.pk.cond, ref.pk.joint) == (pk.sample, pk.cond, pk.joint) ||
        error("reference $refkey is not the same dataset (sample $(pk.sample), condition $(pk.cond)$(pk.joint ? ", joint" : ""))")
    return ref
end

runs, skipped = finished_runs(SRCDIR)
specs_by_cond = Dict{String,Vector{Dict{Symbol,Any}}}()
joint_by_cond = Dict{String,Vector{Bool}}()
staged = NamedTuple[]
prov = Dict{String,Any}[]
rnotes = String[]
for run in runs
    key = run.key
    isempty(ONLY) || any(o -> occursin(o, key), ONLY) || continue
    pk = parse_task_key(key)
    pk === nothing && (push!(skipped, "$key (not a Task-1 trace key)"); continue)
    pk.cond in COND_FILTER || continue
    rk = reference_key(pk)
    rk === nothing && (push!(skipped, "$key (no reference given for $(pk.sample) $(pk.cond)" *
                             (pk.joint && !isempty(REF_MODEL) && model_spec(REF_MODEL).hidden ?
                              "; $REF_MODEL has a hidden unit and no joint fit, set SG_REF_KEY_$(uppercase(pk.cond))_JOINT)" : ")")); continue)
    refkey, refsrc = rk
    check_into(DESTDIR, [key])
    ref = load_reference(refkey, pk)
    srcspec = run.spec
    spec = deepcopy(srcspec)
    m = model_spec(pk.model)
    joint = get(spec, :shared_parameters, nothing) !== nothing
    joint == pk.joint || error("$key: key and spec disagree on joint / separate")
    (get(ref.spec, :shared_parameters, nothing) !== nothing) == joint ||
        error("$key: reference $refkey is $(joint ? "not " : "")a joint fit; reference and candidate must be the same kind")
    rf = read_ratefile(run.ratefile)
    initfile = joinpath(INITDIR, "rates_" * key * ".txt")
    p = Dict{String,Any}("task" => "2B", "key" => key, "source_key" => key, "source_folder" => FROM,
                         "ref_key" => refkey, "ref_folder" => REF_FOLDER, "ref_model" => ref.m.name, "ref_given_by" => refsrc,
                         "ratetype" => RATETYPE, "model" => m.name, "condition" => pk.cond, "sample" => pk.sample,
                         "R" => m.R, "R_ref" => ref.m.R, "init_ratefile" => initfile)
    if joint
        ntr = count(h -> startswith(h, "noiseparam_1_"), rf.hdr)
        nref = count(h -> startswith(h, "noiseparam_1_"), ref.rf.hdr)
        ntr == nref || error("$key: $ntr traces but reference $refkey has $nref")
        sort(filter(h -> occursin("noiseparam", h), rf.hdr)) == sort(filter(h -> occursin("noiseparam", h), ref.rf.hdr)) ||
            error("$key: noise columns differ from reference $refkey")
        fr = joint_frozen_rows(rf, m.R, ref.rf, ref.m.R, RATETYPE)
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
    else
        st = classic_structure(spec, rf)
        rst = classic_structure(ref.spec, ref.rf)
        # same data: same trace folder, condition and trace count (per-trace noise goes by position)
        resolve_data(String(spec[:datapath])) == resolve_data(String(ref.spec[:datapath])) ||
            error("$key: trace folder $(spec[:datapath]) differs from the reference's $(ref.spec[:datapath])")
        datacond_label(spec[:datacond]) == datacond_label(ref.spec[:datacond]) || error("$key: condition differs from the reference")
        nload = ntraces_in(String(spec[:datapath]), datacond_label(spec[:datacond]))
        st.ntr == nload || error("$key: rates file has $(st.ntr) trace blocks but $nload traces load from $(spec[:datapath])")
        rst.ntr == st.ntr || error("$key: $(st.ntr) traces but reference $refkey has $(rst.ntr) trace blocks")
        fr = classic_frozen_rows(st, rf, rst, ref.rf, RATETYPE)
        refit_spec!(spec, m, INTO, initfile; maxtime=MAXTIME, nchains=NCHAINS, ratetype=RATETYPE, propcv=PROPCV,
                    frozen_all=classic_frozen_all(st))
        newrow = copy(rf.rows[StochasticGene.get_row(RATETYPE)]); newrow[fr.cols] = fr.vals
        s = classic_frozen_summary(st, newrow)
        p["frozen_labels"] = join(st.labels[fr.js], ";")
        p["Rshift"] = fmtpairs(s.rshift)
        p["Eject"] = s.eject
        p["noise_sd"] = fmtpairs(s.noise_pop[[2, 4]])
        p["noise_mean_pop"] = fmtpairs(s.noise_pop[[1, 3]])
        p["pertrace_noise"] = fmtsummary(Dict(l => s.pertrace[l] for l in NOISE_LABELS[NOISE_INDIVIDUAL]))
        ntr = st.ntr
    end
    if m.R != ref.m.R
        note = "R differs: reference $(ref.m.name) R=$(ref.m.R), candidate $(m.name) R=$(m.R); the reference per-step Rshift " *
               "value is copied as-is to all $(m.R - 1) Rshift rates of the candidate and Eject as-is (no rescaling: " *
               "elongation time of the candidate differs from the reference's)"
        p["R_note"] = note
        push!(rnotes, "$key <- $refkey: $note")
    else
        p["R_note"] = "same R"
    end
    p["ntraces"] = ntr
    # [review fix] the init file is NOT written here: every check (incl. the reference clash below) runs first
    p["n_frozen_values"] = length(fr.cols)
    p["fittedparam"] = join(spec[:fittedparam], ";")
    push!(get!(specs_by_cond, pk.cond, Dict{Symbol,Any}[]), spec)
    push!(get!(joint_by_cond, pk.cond, Bool[]), joint)
    push!(staged, (; key, spec, srcspec, m, initfile, hdr=rf.hdr, rows=fr.rows, cols=fr.cols, vals=fr.vals, st, ntr, joint, refkey))
    push!(prov, p)
end
isempty(staged) && error("nothing to stage from $SRCDIR (check SG_FROM / SG_ONLY / SG_CONDITIONS / the references)")
# [review fix] refuse to restage a key of SG_INTO against a DIFFERENT reference (the specs and init files of the
# earlier staging would be overwritten silently while its runs are pending); the provenance file records it
const PROV_FILE = joinpath(DESTDIR, "fig23_task2B_provenance.csv")
if isfile(PROV_FILE)
    old = Dict(r["key"] => (get(r, "ref_key", ""), get(r, "ref_folder", "")) for r in read_csv_rows(PROV_FILE))
    clash = [s.key for s in staged if haskey(old, s.key) && old[s.key] != (s.refkey, REF_FOLDER)]
    isempty(clash) || error("""
        $DESTDIR already has $(length(clash)) of these candidates staged against another reference
        (e.g. $(first(clash)) <- $(old[first(clash)][1]) in $(old[first(clash)][2])). Use a fresh SG_INTO for each reference.""")
end
check_into(DESTDIR, [s.key for s in staged])
# all checks passed: only now write the init-rate files (nothing in SG_INTO is touched by a refused staging)
foreach(s -> write_init_ratefile(s.initfile, s.hdr, s.rows), staged)

println("candidates: $SRCDIR")
println("reference : $REFDIR")
for k in sort(unique([s.refkey for s in staged]))
    println("            $k")
end
println("into      : $DESTDIR")
println("init rates: $INITDIR")
println("frozen    : noise (per trace and per sample), all Rshift, Eject from the REFERENCE, row = $RATETYPE")
println("fitted    : G transitions, Initiate, hidden k_f/k_b/gamma from each candidate's own row; same priors; Rshift tie dropped")
for (s, p) in zip(staged, prov)
    println("  ", rpad(s.key, 40), " <- ", rpad(s.refkey, 36), " traces=", lpad(s.ntr, 4), " fitted=", s.spec[:fittedparam],
            " frozen values=", length(s.cols))
    println("      Rshift ", p["Rshift"], "  Eject ", p["Eject"], "  SDs ", p["noise_sd"])
end
if !isempty(rnotes)
    println("R differs between reference and candidate (Rshift copied as-is, no rescaling):")
    foreach(n -> println("  - ", n), rnotes)
end
isempty(skipped) || (println("skipped:"); foreach(s -> println("  - ", s), skipped))

submits = stage_by_condition(specs_by_cond, INTO, NCHAINS, MAXTIME, joint_by_cond)

problems = String[]
for s in staged
    append!(problems, verify_staged(DESTDIR, s.spec, s.srcspec, s.m, s.initfile, s.cols, s.vals; classic_st=s.st))
end
isempty(problems) || error("staged specs are wrong, do not submit:\n  " * join(problems, "\n  "))
println("spec check: all ", length(staged), " specs ok (no frozen index fitted, priors unchanged, reference values in all 4 rows)")

const PROV_COLUMNS = ["task", "key", "source_key", "source_folder", "ref_key", "ref_folder", "ref_model", "ref_given_by", "ratetype",
                      "condition", "sample", "model", "R", "R_ref", "R_note", "ntraces", "frozen_labels", "Rshift", "Eject",
                      "noise_sd", "noise_mean_pop", "pertrace_noise", "n_frozen_values", "fittedparam", "init_ratefile"]
# [review fix] keep provenance rows of keys staged earlier into the same SG_INTO (e.g. the other condition)
pf = write_provenance(PROV_FILE, vcat(provenance_rows_to_keep(PROV_FILE, Set(s.key for s in staged)), prov), PROV_COLUMNS)
println("provenance: $pf")
println("submit (one swarm per condition):")
foreach(s -> println("  ", s), submits)
