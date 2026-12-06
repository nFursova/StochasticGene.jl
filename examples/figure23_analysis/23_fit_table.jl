# Task 3 (steps 1-2): fit table of finished trace fits, one table per results folder.
#
#   julia --project="$SG_PROJECT" 23_fit_table.jl RESULTFOLDER [RESULTFOLDER...]
#
# RESULTFOLDER is a folder name under $SG_ROOT/results (e.g. fig23-task1-<tag>) or a path. For every
# info_<key>.toml of a Task-1/2A/2B trace key (<sample>-tr-<model>-<condition>, joint
# <s1>-<s2>-trs-<model>-<condition>) the script reads measures_<key>.txt and rates_<key>.txt and writes
# <resultfolder>/fig23_fit_table.csv with one row per key:
#   folder, task, key, status, condition, sample, joint, model, config, topology, G, R, S, insertstep,
#   hidden_targets, ntraces, n_params, llml, WAIC, WAIC_se, AIC,
#   delta_WAIC, rank_WAIC, delta_AIC, rank_AIC          (within the dataset = condition x sample of this
#                                                         folder; joint fits are their own dataset)
#   max_rhat, min_ess, acceptance, max_geweke, max_mcse,
#   converged (ALL of: max_rhat < SG_RHAT_MAX [1.1], min_ess > SG_ESS_MIN [100], max |Geweke| < SG_GEWEKE_MAX [3]),
#   convergence_failed (which of Rhat / ESS / Geweke failed, ';'-separated; empty when converged),
#   kinetic_max_rhat, kinetic_min_ess, kinetic_max_geweke, kinetic_converged, kinetic_convergence_failed:
#     the same diagnostics and checks over the KINETIC parameters only (StochasticGene's diagnostic groups
#     transition_rates + coupling_parameters at the end of measures_<key>.txt: G transitions, Initiate, Rshift,
#     Eject, hidden k_f / k_b, gammas), so the rates can be judged even when the per-trace noise is not converged;
#     when the file has no group rows (all fitted parameters are of one kind, e.g. Task 2) they equal the
#     overall values,
#   noise_max_rhat, noise_min_ess, noise_max_geweke (group noise_parameters; NaN when nothing noise is fitted),
#   median Rshift_1, Eject, Initiate (population values), hidden k_f, k_b, gammas, ref_key (Task 2B)
# measures_<key>.txt (src/io.jl write_measures): row 1 = llml, normalized ll, n_obs, n_params, mean ll,
# std ll, 3 ll quantiles, WAIC, WAIC SE, AIC; row 3 = accepted, total; rows 9-12 = max Rhat, min ESS,
# max |Geweke|, max MCSE. WAIC and AIC are on the deviance scale (lower is better).
# Every folder is compared only within itself: fits of different folders/tasks are never mixed in the
# deltas or ranks. Keys with a spec but no rates/measures file are listed as unfinished (status column
# and printed).
#
# Environment (defaults): SG_ROOT, SG_RHAT_MAX=1.1, SG_ESS_MIN=100, SG_GEWEKE_MAX=3, SG_RATETYPE=median (row of the rates file),
#   SG_RANK_BY=AIC (AIC or WAIC: order of the table and printout; see the note at RANK_BY)

include(joinpath(@__DIR__, "fig23_common.jl"))
include(joinpath(@__DIR__, "fig23_refit_common.jl"))

# Criterion used to ORDER the table and the printout (both deltas/ranks are always written).
# AIC by default: WAIC of these hierarchical trace fits treats each whole trace as one point and pools
# every stored draw (burn-in and between-chain spread included), so pWAIC is unreliable when per-trace
# noise is fitted (Task 1); in Task 2 (nothing per trace) WAIC and AIC agree closely.
const RANK_BY = uppercase(envstr("SG_RANK_BY", "AIC"))
RANK_BY in ("AIC", "WAIC") || error("SG_RANK_BY must be AIC or WAIC")
isempty(ARGS) && error("usage: julia 23_fit_table.jl RESULTFOLDER [RESULTFOLDER...]")

resolve_folder(a) = isdir(a) ? abspath(a) : joinpath(ROOT, "results", a)

function task_label(dir)
    isfile(joinpath(dir, "fig23_task2A_provenance.csv")) && return "2A"
    isfile(joinpath(dir, "fig23_task2B_provenance.csv")) && return "2B"
    b = basename(rstrip(dir, '/'))
    occursin("task2A", b) && return "2A"
    occursin("task2B", b) && return "2B"
    occursin("task1", b) && return "1"
    return b
end

# read_csv_rows(path): defined in fig23_refit_common.jl ([review fix] moved there, shared with 21/22)

"Parse measures_<key>.txt."
function read_measures(path)
    lines = readlines(path)
    length(lines) >= 12 || error("$path has $(length(lines)) lines, expected at least 12")
    num(s) = (v = tryparse(Float64, strip(s)); v === nothing ? NaN : v)
    r1 = num.(split(lines[1], ','))
    length(r1) >= 12 || error("$path: row 1 has $(length(r1)) values, expected 12")
    acc = num.(split(lines[3], ','))
    # diagnostic groups written by StochasticGene after row 12: diagnostic_group,n_params,rhat_max,ess_min,geweke_max_abs,mcse_max
    groups = Dict{String,NTuple{3,Float64}}()
    i0 = findfirst(l -> startswith(l, "diagnostic_group"), lines)
    if i0 !== nothing
        for l in lines[i0+1:end]
            f = split(l, ',')
            length(f) >= 5 && (groups[String(strip(f[1]))] = (num(f[3]), num(f[4]), num(f[5])))
        end
    end
    overall = (num(lines[9]), num(lines[10]), num(lines[11]))
    kin = [v for (g, v) in groups if g in ("transition_rates", "coupling_parameters", "grid_parameters", "decay_parameters")]
    # NaN propagates on purpose: a group with a NaN diagnostic fails its check
    kinetic = isempty(groups) ? overall : isempty(kin) ? (NaN, NaN, NaN) :
              (maximum(first.(kin)), minimum(getindex.(kin, 2)), maximum(last.(kin)))
    noise = get(groups, "noise_parameters", (NaN, NaN, NaN))
    return (llml=r1[1], n_obs=r1[3], n_params=r1[4], waic=r1[10], waic_se=r1[11], aic=r1[12],
            acceptance=length(acc) >= 2 && acc[2] > 0 ? acc[1] / acc[2] : NaN,
            max_rhat=overall[1], min_ess=overall[2], max_geweke=overall[3], max_mcse=num(lines[12]),
            kinetic_max_rhat=kinetic[1], kinetic_min_ess=kinetic[2], kinetic_max_geweke=kinetic[3],
            noise_max_rhat=noise[1], noise_min_ess=noise[2], noise_max_geweke=noise[3])
end

"First (population / top-level) value of a rate whose canonical label is `base` (joint labels: base_<owner>)."
function rate_value(hdr, row, base)
    for (i, h) in enumerate(hdr)
        c = canonical_label(h)
        (c == base || startswith(c, base * "_")) && return row[i]
    end
    return NaN
end

function ranks(vals)
    out = fill(0, length(vals))
    idx = sortperm(vals)
    k = 0
    for i in idx
        isfinite(vals[i]) || continue
        k += 1
        out[i] = k
    end
    out
end

const COLUMNS = ["folder", "task", "key", "status", "condition", "sample", "joint", "model", "config", "topology", "G", "R", "S",
                 "insertstep", "hidden_targets", "ntraces", "n_params", "llml", "WAIC", "WAIC_se", "AIC", "delta_WAIC",
                 "rank_WAIC", "delta_AIC", "rank_AIC", "max_rhat", "min_ess", "acceptance", "max_geweke", "max_mcse",
                 "converged", "convergence_failed", "kinetic_max_rhat", "kinetic_min_ess", "kinetic_max_geweke",
                 "kinetic_converged", "kinetic_convergence_failed", "noise_max_rhat", "noise_min_ess", "noise_max_geweke",
                 "Rshift_1", "Eject", "Initiate", "hidden_kf", "hidden_kb", "gammas", "ref_key"]

for arg in ARGS
    dir = resolve_folder(arg)
    isdir(dir) || error("results folder not found: $dir")
    folder = basename(rstrip(dir, '/'))
    task = task_label(dir)
    refkeys = Dict{String,String}()
    pf = joinpath(dir, "fig23_task2B_provenance.csv")
    if isfile(pf)
        for r in read_csv_rows(pf)
            refkeys[r["key"]] = get(r, "ref_key", "")
        end
    end
    rows = Dict{String,Any}[]
    unfinished = String[]
    other = String[]
    for f in sort(readdir(dir))
        (startswith(f, "info_") && endswith(f, ".toml")) || continue
        key = f[6:end-5]
        pk = parse_task_key(key)
        pk === nothing && (push!(other, key); continue)
        m = model_spec(pk.model)
        r = Dict{String,Any}("folder" => folder, "task" => task, "key" => key, "condition" => pk.cond,
                             "sample" => pk.sample, "joint" => pk.joint, "model" => m.name,
                             "config" => config_code(m.R, m.S, m.insertstep), "topology" => m.topology,
                             "G" => m.G, "R" => m.R, "S" => m.S, "insertstep" => m.insertstep,
                             "hidden_targets" => join(m.targets, "+"), "ref_key" => get(refkeys, key, ""))
        ratefile = joinpath(dir, "rates_$key.txt")
        measfile = joinpath(dir, "measures_$key.txt")
        if !(isfile(ratefile) && isfile(measfile))
            r["status"] = "unfinished (" * join([n for (n, p) in (("rates", ratefile), ("measures", measfile)) if !isfile(p)], ", ") * " missing)"
            push!(unfinished, key)
            push!(rows, r)
            continue
        end
        ms = read_measures(measfile)
        rf = read_ratefile(ratefile)
        row = rf.rows[StochasticGene.get_row(RATETYPE)]
        r["status"] = "finished"
        r["n_params"] = Int(ms.n_params)
        r["llml"] = ms.llml; r["WAIC"] = ms.waic; r["WAIC_se"] = ms.waic_se; r["AIC"] = ms.aic
        r["max_rhat"] = ms.max_rhat; r["min_ess"] = ms.min_ess; r["acceptance"] = ms.acceptance
        r["max_geweke"] = ms.max_geweke; r["max_mcse"] = ms.max_mcse
        r["converged"], r["convergence_failed"] = convergence_check(ms.max_rhat, ms.min_ess, ms.max_geweke)
        r["kinetic_max_rhat"] = ms.kinetic_max_rhat; r["kinetic_min_ess"] = ms.kinetic_min_ess
        r["kinetic_max_geweke"] = ms.kinetic_max_geweke
        r["kinetic_converged"], r["kinetic_convergence_failed"] =
            convergence_check(ms.kinetic_max_rhat, ms.kinetic_min_ess, ms.kinetic_max_geweke)
        r["noise_max_rhat"] = ms.noise_max_rhat; r["noise_min_ess"] = ms.noise_min_ess; r["noise_max_geweke"] = ms.noise_max_geweke
        r["Rshift_1"] = rate_value(rf.hdr, row, "Rshift_1")
        r["Eject"] = rate_value(rf.hdr, row, "Eject")
        r["Initiate"] = rate_value(rf.hdr, row, "Initiate")
        if pk.joint
            r["ntraces"] = count(h -> startswith(h, "noiseparam_1_"), rf.hdr)
        else
            nall = layout(m).nall
            r["ntraces"] = length(rf.hdr) ÷ nall - 2
        end
        if m.hidden
            r["hidden_kf"] = rate_value(rf.hdr, row, "Rate2_12")
            r["hidden_kb"] = rate_value(rf.hdr, row, "Rate2_21")
            r["gammas"] = join([rate_value(rf.hdr, row, "Coupling_$i") for i in eachindex(m.targets)], ";")
        end
        push!(rows, r)
    end
    if isempty(rows) && !isempty(other) && all(k -> occursin("-dt-", k), other)
        println("folder $folder: $(length(other)) dwell-time fits (-dt- keys) and no trace fits; no table written.\n",
                "  23_fit_table.jl is for trace fits. For dwell-time fits run\n",
                "    julia --project=\$SG_PROJECT 31_dwell_report.jl $folder\n",
                "  -> results/$folder/dwelltime_report/fits.csv (AIC, WAIC, KS, Rhat, ESS, Geweke, converged, rates)")
        return
    end
    # deltas and ranks within each dataset of this folder
    fin = [r for r in rows if r["status"] == "finished"]
    for ds in unique([(r["condition"], r["sample"], r["joint"]) for r in fin])
        sel = [r for r in fin if (r["condition"], r["sample"], r["joint"]) == ds]
        for (name, dname, rname) in (("WAIC", "delta_WAIC", "rank_WAIC"), ("AIC", "delta_AIC", "rank_AIC"))
            v = Float64[r[name] for r in sel]
            ok = filter(isfinite, v)
            best = isempty(ok) ? NaN : minimum(ok)
            rk = ranks(v)
            for (i, r) in enumerate(sel)
                r[dname] = v[i] - best
                r[rname] = rk[i] == 0 ? "" : rk[i]
            end
        end
    end
    sort!(rows; by=r -> (r["condition"], r["joint"], r["sample"], r["status"] != "finished",
                          get(r, "rank_$RANK_BY", 0) isa Int ? get(r, "rank_$RANK_BY", 0) : typemax(Int), r["key"]))
    out = joinpath(dir, "fig23_fit_table.csv")
    write_provenance(out, rows, COLUMNS)
    println("folder $folder (task $task): $(length(fin)) finished, $(length(unfinished)) unfinished -> $out")
    println("  converged = $CONVERGENCE_RULE; of $(length(fin)) finished fits, $(count(r -> r["converged"] == true, fin)) pass ",
            "over all parameters and $(count(r -> r["kinetic_converged"] == true, fin)) over the kinetic parameters only")
    for ds in unique([(r["condition"], r["sample"], r["joint"]) for r in fin])
        sel = sort([r for r in fin if (r["condition"], r["sample"], r["joint"]) == ds]; by=r -> r[RANK_BY])
        println("  $(ds[1]) $(ds[2])$(ds[3] ? " (joint)" : ""): $(length(sel)) models")
        for r in sel[1:min(end, 10)]
            println("    ", rpad(r["model"], 14), " AIC ", round(r["AIC"]; digits=2), "  dAIC ", round(r["delta_AIC"]; digits=2),
                    "  WAIC ", round(r["WAIC"]; digits=2), "  dWAIC ", round(r["delta_WAIC"]; digits=2), "\n      kinetic: rhat ", round(r["kinetic_max_rhat"]; digits=3),
                    " ess ", round(r["kinetic_min_ess"]; digits=0), " geweke ", round(r["kinetic_max_geweke"]; digits=2),
                    r["kinetic_converged"] ? "  converged" : "  NOT CONVERGED ($(r["kinetic_convergence_failed"]))",
                    "   |  all parameters: rhat ", round(r["max_rhat"]; digits=3),
                    " ess ", round(r["min_ess"]; digits=0), " geweke ", round(r["max_geweke"]; digits=2),
                    r["converged"] ? "  converged" : "  NOT CONVERGED ($(r["convergence_failed"]))")
        end
    end
    isempty(unfinished) || (println("  unfinished:"); foreach(k -> println("    - ", k), unfinished))
    isempty(other) || println("  ignored (not Task-1/2 trace keys): ", join(other, ", "))
end
