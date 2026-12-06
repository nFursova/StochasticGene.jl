#!/usr/bin/env bash
# fig23_runbook.sh -- step-by-step commands for the Figure 2 / Figure 3 analysis on Biowulf.
#
# NOT meant to be run as a whole: copy the blocks into your interactive session one at a time,
# check the printed output, submit the printed swarm lines, and wait for the runs before the next
# step. Every input path and results folder is set in STEP 0 and passed to the scripts from here.
# The two manual decisions (the reference for Task 2B; the final independent gene / enhancer models)
# are yours: nothing below chooses them.
#
# Scripts (this folder, examples/figure23_analysis/ of the claude/dreamy-hypatia-2chf8c branch):
#   fig23_common.jl              shared: model set, priors (copied from 12_stage_trace_separate_noise.jl)
#   20_stage_task1_traces.jl     Task 1   initial trace fits (kinetics + per-trace noise)
#   21_stage_task2a_ownfrozen.jl Task 2A  refit, each model frozen at its OWN noise / Rshift / Eject
#   22_stage_task2b_reffrozen.jl Task 2B  refit, all models frozen at YOUR reference's noise / Rshift / Eject
#   fig23_refit_common.jl        shared by 21 and 22
#   23_fit_table.jl              Task 3.1-3.2  fit / convergence statistics, WAIC / AIC within each dataset (trace and dwell-time fits)
#   24_simulate_decode.jl        Task 3.3-3.6, 3.9  simulate x100 (StochasticGene simulate_trace_vector, reporter
#                                                   counts), decode the experiment, ON/OFF dwell times
#   25_fcs.R                     Task 3.7  FCS with your fcs_multitau_xcor_final.R (as 0_experimental.R)
#   26_collect_long_table.jl     Task 3.8  one long table + summary (error bars) per task
#   30_stage_dwell_expanded.jl   parallel task: ON/OFF dwell-time fits of the same models, trace priors
#   31_dwell_report.jl / .py     dwell-time fits vs observed distributions, AIC / WAIC, KS, Rhat, rates in trace
#                                order; trace fits: decoded experimental vs simulated dwells (AIC_sim, p_KS)
#   fig23_trace_dwell.jl         helper of 31_dwell_report.jl (trace-fit dwell report)
#   stochasticgene_coupled_dwell_patch.jl   runtime patch for coupled (hidden-unit) dwell-time fits
exit 0   # safety: this file is a list of commands, not a script

# =================================================================================================
# STEP 0. Session, environment, paths  (every new interactive session)
# =================================================================================================
sinteractive --cpus-per-task=8 --mem=32g --time=12:00:00
module load julialang R

export SG_ROOT=/data/Larsonlab/Nadya/StochasticGene
export SG_PROJECT=/data/$USER/sg201                  # your existing StochasticGene environment
export FIG23=$SG_ROOT/scripts/figure23_analysis      # where these scripts live on Biowulf
# SG_TAG names every folder below: set it ONCE. It (and TASK2B, from STEP 4) is saved in $SG_ROOT/fig23_env.sh,
# so a later session (another day) reuses the same folders. Delete that file to start a new analysis.
[ -f $SG_ROOT/fig23_env.sh ] && source $SG_ROOT/fig23_env.sh
export SG_TAG=${SG_TAG:-$(date +%F)}
grep -q "SG_TAG=" $SG_ROOT/fig23_env.sh 2>/dev/null || echo "export SG_TAG=$SG_TAG" >> $SG_ROOT/fig23_env.sh
echo "SG_TAG=$SG_TAG  TASK2B=${TASK2B:-<not set yet>}"

# Inputs (relative to $SG_ROOT, $SG_ROOT/data, or absolute). Adjust to the current data.
export SG_DATA_3PRIME=traces/3Prime                 # 3Prime trace folder (files contain "gene" / "enhancer")
export SG_DATA_5PRIME=traces/5Prime                 # 5Prime trace folder
export SG_DWELL_ROOT=dwelltimes                     # ON/OFF histograms: dwelltimes/model/<sample>_<cond>_<ON|OFF>.csv
export SG_FCS_R=$SG_ROOT/scripts/fcs_multitau_xcor_final.R   # your FCS script (path on Biowulf)

# Results folders (under $SG_ROOT/results), one per task
export TASK1=fig23-task1-$SG_TAG
export TASK2A=fig23-task2A-$SG_TAG
# TASK2B is set in STEP 4, after you choose the reference (its name carries the reference)
export DWELL_GENE=fig23-dwell-model-gene-$SG_TAG
export DWELL_ENH=fig23-dwell-model-enhancer-$SG_TAG

cd $SG_ROOT

# 0a. Get the scripts (once). Either copy examples/figure23_analysis from the branch, or:
git clone --depth 1 --branch claude/dreamy-hypatia-2chf8c https://github.com/nFursova/StochasticGene.jl /data/$USER/sg-fig23-src
mkdir -p $SG_ROOT/scripts && cp -r /data/$USER/sg-fig23-src/examples/figure23_analysis $SG_ROOT/scripts/

# 0b. Check the environment and precompile once, before many workers start
julia --project=$SG_PROJECT -e 'using StochasticGene; println("StochasticGene ", pkgversion(StochasticGene))'
julia --project=$SG_PROJECT -e 'using Pkg; Pkg.precompile()'

# 0c. Check the data: trace counts per sample/condition (planned: 137 3Prime, 145 5Prime, 216 frames)
julia --project=$SG_PROJECT -e '
  using StochasticGene
  for (s, p) in (("3Prime", ENV["SG_DATA_3PRIME"]), ("5Prime", ENV["SG_DATA_5PRIME"])), c in ("gene", "enhancer")
      d = isdir(p) ? p : joinpath(ENV["SG_ROOT"], isdir(joinpath(ENV["SG_ROOT"], p)) ? p : joinpath("data", p))
      t = StochasticGene.read_tracefiles(d, c, 1, -1, 3)
      println(rpad("$s $c", 16), " traces=", length(t), "  frames=", sort(unique(length.(t))))
  end'
ls $SG_ROOT/$SG_DWELL_ROOT/model/

# =================================================================================================
# STEP 1. Task 1 -- initial trace fits (108 models x 3Prime/5Prime x gene/enhancer = 432 runs, 12 h)
# =================================================================================================
# Separate 3Prime / 5Prime fits, per-trace noise means, per-sample noise SDs, Rshift tied, script-12 priors.
# Optional dry run on a few models first:  SG_RESULTFOLDER=$TASK1-test SG_MODELS=3301none,3301hIni,2301gior ...
SG_RESULTFOLDER=$TASK1 julia --project=$SG_PROJECT $FIG23/20_stage_task1_traces.jl
# submit the printed lines (one swarm per condition), e.g.
cd $SG_ROOT/swarm-$TASK1-gene     && swarm -f fit.swarm -g 32 -t 18 --time 15:00:00 --module julialang --logdir logs
cd $SG_ROOT/swarm-$TASK1-enhancer && swarm -f fit.swarm -g 32 -t 18 --time 15:00:00 --module julialang --logdir logs
cd $SG_ROOT

# Optional: joint 3Prime+5Prime gene fits (all kinetics shared, as script 14; models without hidden unit)
SG_RESULTFOLDER=$TASK1 SG_FIT_MODE=joint SG_CONDITIONS=gene julia --project=$SG_PROJECT $FIG23/20_stage_task1_traces.jl
cd $SG_ROOT/swarm-$TASK1-joint-gene && swarm -f fit.swarm -g 48 -t 18 --time 15:00:00 --module julialang --logdir logs
cd $SG_ROOT

# =================================================================================================
# PARALLEL. ON/OFF dwell-time fits of the same models (start together with STEP 1; independent)
# =================================================================================================
# Trace priors (fig23_common.jl), Rshift tied, both ON and OFF, 108 models x 3Prime/5Prime per condition.
# SG_MAXTIME = sampling time per fit in seconds (86400 = 24 h; default 43200 = 12 h). The printed swarm lines
# get --time = maxtime + 2 h.
SG_MAXTIME=86400 SG_SOURCES=model SG_DATACONDS=gene,enhancer julia --project=$SG_PROJECT $FIG23/30_stage_dwell_expanded.jl
cd $SG_ROOT/swarm-$DWELL_GENE && swarm -f fit.swarm -g 32 -t 18 --time 26:00:00 --module julialang --logdir logs
cd $SG_ROOT/swarm-$DWELL_ENH  && swarm -f fit.swarm -g 32 -t 18 --time 26:00:00 --module julialang --logdir logs
cd $SG_ROOT
# (the folders are fig23-dwell-model-<cond>-$SG_TAG; check the printed names match $DWELL_GENE / $DWELL_ENH)
# Add only the 2-state hidden models 2hIni / 2hR12Ini (18 per sample) to EXISTING dwell folders: give the tag of
# those folders (fig23-dwell-model-<cond>-<tag>) and the full model names. Only these keys are written; the other
# fits in the folders are not touched. fit.swarm is rewritten with the 18 x samples new runs only.
#   NEW2H=$(for c in 301 401 501 302 403 504 303 404 505; do printf "2${c}hIni,2${c}hR12Ini,"; done); NEW2H=${NEW2H%,}
#   SG_TAG=<tag of $DWELL_GENE / $DWELL_ENH> SG_MODELS=$NEW2H SG_MAXTIME=86400 SG_SOURCES=model SG_DATACONDS=gene,enhancer \
#     julia --project=$SG_PROJECT $FIG23/30_stage_dwell_expanded.jl
#   then the same two swarm lines as above
# Continue the finished dwell fits (every model of the default list must be finished in the old folders): each fit
# restarts from its own posterior-median rates with all its saved settings (priors, fitted parameters, ties, data,
# chains), changing only propcv (default 0.1) and maxtime (default 24 h), into NEW folders fig23-dwell-model-<cond>-$SG_TAG.
#   SG_FROM_TAG=<tag of the finished folders> SG_TAG=<new tag, e.g. 2026-12-07-median-propcv01-24h> \
#     julia --project=$SG_PROJECT $FIG23/30_re_stage_dwell_expanded.jl
#   then run the printed swarm lines

# after the dwell-time runs: fit table from the measures files (AIC, WAIC, Rhat, ESS, Geweke, acceptance, converged,
# same columns as the trace fits; no noise parameters, so kinetic_* = overall and noise_* empty)
julia --project=$SG_PROJECT $FIG23/23_fit_table.jl $DWELL_GENE $DWELL_ENH
# -> results/<folder>/fig23_fit_table.csv (deltas/ranks within condition x sample)
# data vs fitted distributions, KS, plots
julia --project=$SG_PROJECT $FIG23/31_dwell_report.jl $DWELL_GENE
julia --project=$SG_PROJECT $FIG23/31_dwell_report.jl $DWELL_ENH
python3 $FIG23/31_dwell_report.py $DWELL_GENE --out $SG_ROOT/results/$DWELL_GENE/dwelltime_report/report.pdf
python3 $FIG23/31_dwell_report.py $DWELL_ENH  --out $SG_ROOT/results/$DWELL_ENH/dwelltime_report/report.pdf
# -> results/<folder>/dwelltime_report/fits.csv, distributions.csv,
#    curves and KS at the posterior-median rates (SG_RATETYPE=median), AIC at the ML rates;
#    rates.csv (every posterior-median rate, SG_RATETYPE=median, in TRACE-fit order with trace-fit labels: hidden-unit fits swap units 1 and 2;
#               trace noise parameters listed with empty values),
#    report_dwellfits.pdf (US letter; per histogram set: ranking pages, overview (CDF, survival), summary pages for
#                         ON/OFF x CDF/survival with the data's 95% bootstrap: panels by architecture / by reporter
#                         configuration, then 2 models per page: ON/OFF x PDF/CDF/survival),
#    report_dwellfits_model_ranking.csv
# optional: check the trace labels of rates.csv against the header of existing trace fits of the same models
#   SG_CHECK_TRACE_FOLDER=$TASK1 julia --project=$SG_PROJECT $FIG23/31_dwell_report.jl $DWELL_GENE

# =================================================================================================
# STEP 2. Check the Task 1 fits
# =================================================================================================
squeue -u $USER | tail -n +2 | wc -l              # wait until the runs are done
julia --project=$SG_PROJECT $FIG23/23_fit_table.jl $TASK1
# converged = max Rhat < 1.1 AND min ESS > 100 AND max |Geweke| < 3 (SG_RHAT_MAX, SG_ESS_MIN, SG_GEWEKE_MAX);
#   convergence_failed lists the failed checks
#   kinetic_converged applies the same rule to the kinetic parameters only (G transitions, Initiate,
#   Rshift, Eject, hidden k_f/k_b, gammas; columns kinetic_max_rhat / kinetic_min_ess / kinetic_max_geweke).
#   In Task 1 the per-trace noise parameters rarely converge; use kinetic_converged to judge the rates.
#   noise_max_rhat / noise_min_ess / noise_max_geweke show the noise group on its own.
# -> results/$TASK1/fig23_fit_table.csv  (AIC and WAIC deltas/ranks within condition x sample; Rhat, ESS,
#    acceptance; unfinished keys listed). Review before Task 2.
#    Ordered by AIC (SG_RANK_BY=WAIC to order by WAIC). In Task 1 WAIC is unreliable: StochasticGene
#    scores each whole trace as one WAIC point and pools all stored draws, so with per-trace noise fitted
#    pWAIC blows up. In Task 2A / 2B (nothing per trace) WAIC and AIC agree closely.

# =================================================================================================
# STEP 3. Task 2A -- refit with each model's OWN frozen noise, Rshift, Eject (24 h)
# =================================================================================================
# Frozen from row median of each model's own Task-1 fit; fitted: G transitions, Initiate, hidden k_f/k_b/gamma.
SG_FROM=$TASK1 SG_INTO=$TASK2A SG_RATETYPE=median julia --project=$SG_PROJECT $FIG23/21_stage_task2a_ownfrozen.jl
cd $SG_ROOT/swarm-$TASK2A-gene     && swarm -f fit.swarm -g 32 -t 18 --time 27:00:00 --module julialang --logdir logs
cd $SG_ROOT/swarm-$TASK2A-enhancer && swarm -f fit.swarm -g 32 -t 18 --time 27:00:00 --module julialang --logdir logs
cd $SG_ROOT
# provenance: results/$TASK2A/fig23_task2A_provenance.csv

# =================================================================================================
# STEP 4. Task 2B -- refit with YOUR reference's frozen noise, Rshift, Eject (after reviewing STEP 2)
# =================================================================================================
# Choose the reference yourself. Recommended: a promoter ARCHITECTURE, used PER REPORTER CONFIGURATION, so
# the frozen noise (per-reporter intensity), Rshift and Eject always come from a fit with the same R and
# insertstep as the candidate (3none: 2301gior, 3301cyc ... <- 3301none; 2504none, 3504hIni ... <- 3504none):
export SG_REF_ARCH=3none                            # <-- YOUR CHOICE: <G><topology>, e.g. 3none, 2none, 3cyc
export SG_REF_FOLDER=$TASK1                         # folder holding the reference fits (e.g. $TASK1 or $TASK2A)
export TASK2B=fig23-task2B-refarch$SG_REF_ARCH-$SG_TAG   # one folder per reference: never mix two references
# Alternative: ONE model for every configuration (candidates with another R / insertstep then get noise,
# Rshift and Eject fitted for a different number of reporters):
#   export SG_REF_MODEL=3501none; export TASK2B=fig23-task2B-ref$SG_REF_MODEL-$SG_TAG   (and unset SG_REF_ARCH)
echo "export TASK2B=$TASK2B" >> $SG_ROOT/fig23_env.sh # remembered for STEP 6 and later sessions (last one wins)
# or explicit keys per dataset (these win over SG_REF_ARCH / SG_REF_MODEL), e.g.
#   export SG_REF_KEY_GENE_3PRIME=3Prime-tr-3401none-gene
#   export SG_REF_KEY_GENE_5PRIME=5Prime-tr-3401none-gene
#   export SG_REF_KEY_ENHANCER_3PRIME=3Prime-tr-3403none-enhancer
#   export SG_REF_KEY_ENHANCER_5PRIME=5Prime-tr-3403none-enhancer
SG_FROM=$TASK1 SG_INTO=$TASK2B SG_RATETYPE=median julia --project=$SG_PROJECT $FIG23/22_stage_task2b_reffrozen.jl
cd $SG_ROOT/swarm-$TASK2B-gene     && swarm -f fit.swarm -g 32 -t 18 --time 27:00:00 --module julialang --logdir logs
cd $SG_ROOT/swarm-$TASK2B-enhancer && swarm -f fit.swarm -g 32 -t 18 --time 27:00:00 --module julialang --logdir logs
cd $SG_ROOT
# provenance (reference key/folder, R of reference vs candidate, frozen values):
#   results/$TASK2B/fig23_task2B_provenance.csv
unset SG_REF_ARCH SG_REF_MODEL SG_REF_FOLDER SG_REF_KEY_GENE_3PRIME SG_REF_KEY_GENE_5PRIME SG_REF_KEY_ENHANCER_3PRIME SG_REF_KEY_ENHANCER_5PRIME

# =================================================================================================
# STEP 5. Task 3 for Task 2A (repeat STEP 6 for Task 2B; the two are never mixed)
# =================================================================================================
# 5a. fit / convergence statistics, WAIC / AIC within each dataset
julia --project=$SG_PROJECT $FIG23/23_fit_table.jl $TASK2A
# -> results/$TASK2A/fig23_fit_table.csv

# 5b. simulate x100 (reporter counts) + decode the experiment + ON/OFF dwell times (+ FCS in the same swarm line): one swarm job per key
#     FCS settings used by the swarm lines AND by 5c (keep them in one place so both agree):
export SG_FCS_BOOT=200 SG_FCS_EPS=1e-7      # bootstrap reps; epsilon added to every trace before correlating
SG_TASK=task2A SG_NSIM=100 SG_FCS_R=$SG_FCS_R julia --project=$SG_PROJECT $FIG23/24_simulate_decode.jl $TASK2A --swarm
# submit the printed line, e.g.
cd $SG_ROOT/results/$TASK2A/simulations/swarm && swarm -f simulations_task2A.swarm -g 16 -t 8 --time 04:00:00 --module julialang,R --logdir logs
cd $SG_ROOT
#   (to run a few keys interactively instead:
#    SG_TASK=task2A SG_ONLY=3Prime-tr-3301none-gene julia --project=$SG_PROJECT -t 8 $FIG23/24_simulate_decode.jl $TASK2A
#    Rscript $FIG23/25_fcs.R $SG_FCS_R $SG_ROOT/results/$TASK2A/simulations $SG_FCS_BOOT $SG_FCS_EPS 1.6666666666666667 )

# 5c. OPTIONAL safety net: the swarm lines of 5b already run the FCS. This only fills in keys whose FCS is
#     missing (swarm line ran out of time / R failed); keys that already have fcs_<key>.csv.gz are skipped,
#     so it does nothing when 5b finished cleanly. It does NOT redo existing FCS with new settings
#     (add "overwrite" at the end for that).
Rscript $FIG23/25_fcs.R $SG_FCS_R $SG_ROOT/results/$TASK2A/simulations $SG_FCS_BOOT $SG_FCS_EPS 1.6666666666666667

# 5d. one long table + summary for Task 2A
SG_TASK=task2A julia --project=$SG_PROJECT $FIG23/26_collect_long_table.jl $TASK2A
# -> results/$TASK2A/simulations/fig23_long_task2A.csv.gz     (one long table, sim + cell columns,
#                                                           individual ON/OFF dwells per cell)
#    results/$TASK2A/simulations/fig23_summary_task2A.csv     (mean, SD, 2.5/97.5% over the 100 sims,
#                                                           experimental value next to it)
#    results/$TASK2A/simulations/fig23_counts_task2A.csv      (traces / frames vs planned 137 / 145 / 216)
#    results/$TASK2A/simulations/fig23_cells_task2A.csv       (cell index -> trace file)

# 5e. ON/OFF dwells of the trace fits: decoded experiment vs simulated reporter counts (needs 5a and 5b)
julia --project=$SG_PROJECT $FIG23/31_dwell_report.jl $TASK2A          # folder with simulations/ -> trace-fit analysis
python3 $FIG23/31_dwell_report.py $TASK2A --out $SG_ROOT/results/$TASK2A/simulations/dwell_report/report.pdf
# -> report_tracefits.pdf: per model ON / OFF dwells (rows 1-2) and autocorrelation of raw intensity, ON and
#    reporter count, experiment vs simulations (row 3; needs the FCS of 5b, or 5c); report_tracefits_acf.csv
# -> results/$TASK2A/simulations/dwell_report/trace_dwell_fits.csv   (per key: LL_ON/OFF of the experimental dwells under
#       the pooled simulated pmf, AIC_sim, delta/rank within condition x sample, p_KS / p_LL ON/OFF (Monte-Carlo),
#       band coverage, KS vs sim truth, trace-fit AIC from fig23_fit_table.csv)
#    trace_dwell_distributions.csv, report_tracefits.pdf (per dataset: ranking page, then 2 models per page),
#    report_tracefits_model_ranking.csv
#    Same for Task 1 (after 24 on $TASK1): julia ... 31_dwell_report.jl $TASK1 ; python3 ... 31_dwell_report.py $TASK1 ...

# =================================================================================================
# STEP 6. Task 3 for Task 2B (same as STEP 5, separate outputs)
# =================================================================================================
# TASK2B is the folder of STEP 4 (your reference). Do NOT set it again by hand here: it comes from STEP 4, or in a
# new session from $SG_ROOT/fig23_env.sh (sourced in STEP 0). Stop if it is missing:
: "${TASK2B:?TASK2B is not set: run STEP 0 (sources fig23_env.sh) or STEP 4 first}"
echo "Task 2B folder: $TASK2B"; ls -d $SG_ROOT/results/fig23-task2B-ref*-$SG_TAG
julia --project=$SG_PROJECT $FIG23/23_fit_table.jl $TASK2B
SG_TASK=task2B SG_NSIM=100 SG_FCS_R=$SG_FCS_R julia --project=$SG_PROJECT $FIG23/24_simulate_decode.jl $TASK2B --swarm
cd $SG_ROOT/results/$TASK2B/simulations/swarm && swarm -f simulations_task2B.swarm -g 16 -t 8 --time 04:00:00 --module julialang,R --logdir logs
cd $SG_ROOT
Rscript $FIG23/25_fcs.R $SG_FCS_R $SG_ROOT/results/$TASK2B/simulations $SG_FCS_BOOT $SG_FCS_EPS 1.6666666666666667   # optional, as 5c
SG_TASK=task2B julia --project=$SG_PROJECT $FIG23/26_collect_long_table.jl $TASK2B
julia --project=$SG_PROJECT $FIG23/31_dwell_report.jl $TASK2B
python3 $FIG23/31_dwell_report.py $TASK2B --out $SG_ROOT/results/$TASK2B/simulations/dwell_report/report.pdf

# 6b. Rates of the same model under different fits (base R, no packages). Two separate analyses; each runs only
#     when both of its folder sets are given, so run either one alone as soon as its fits are finished:
#       trace_vs_dwell: --trace <trace-fit folder(s)> --dwell <dwell-fit folder(s)>   (FC = dwell / trace)
#       own_vs_ref:     --own $TASK2A --ref $TASK2B                                  (FC = reference / own)
#     comma-separate several folders of one set (the gene and enhancer dwell-fit folders); use $TASK1 or $TASK2A
#     as the trace fits
Rscript $FIG23/32_compare_rates.R --outdir $SG_ROOT/results/rate_comparison-$SG_TAG \
  --trace $TASK1 --dwell $DWELL_GENE,$DWELL_ENH
Rscript $FIG23/32_compare_rates.R --outdir $SG_ROOT/results/rate_comparison-$SG_TAG \
  --own $TASK2A --ref $TASK2B
# -> results/rate_comparison-$SG_TAG/trace_vs_dwell/  and  .../own_vs_ref/ :
#    <analysis>_<condition>.pdf / .html, one per condition (3Prime_gene, 3Prime_enhancer, 5Prime_gene, ...):
#      model x rate heatmap, fold change printed in every cell (45 models per page), then posterior medians
#      A vs B per rate (colour = promoter topology, symbol = reporter configuration)
#    <analysis>_comparison.csv: per condition x model x rate: medians, 95% intervals, FC, z, status
#      (differs = |z| > 1.96, z = ln FC / sqrt(sA^2 + sB^2) from the 95% intervals on the log scale), convergence
#    Kinetic rates only; Rshift / Eject frozen in Task 2A/2B show as fixed (FC of the frozen values).

# =================================================================================================
# STEP 7. Material to review (you select and save the best independent gene / enhancer models)
# =================================================================================================
ls -lh $SG_ROOT/results/$TASK1/fig23_fit_table.csv \
       $SG_ROOT/results/$TASK2A/fig23_fit_table.csv  $SG_ROOT/results/$TASK2A/simulations/fig23_*_task2A.csv* \
       $SG_ROOT/results/$TASK2B/fig23_fit_table.csv  $SG_ROOT/results/$TASK2B/simulations/fig23_*_task2B.csv* \
       $SG_ROOT/results/$TASK2A/simulations/dwell_report/ $SG_ROOT/results/$TASK2B/simulations/dwell_report/ \
       $SG_ROOT/results/$DWELL_GENE/dwelltime_report/ $SG_ROOT/results/$DWELL_ENH/dwelltime_report/
# Reading the long table in R:
#   d <- data.table::fread("results/<task folder>/simulations/fig23_long_task2A.csv.gz")
#   per-cell OFF CV:  d[statistic == "off_cv"]
#   individual dwells: d[statistic == "dwell" & observable == "off"]   (add & censored == FALSE for uncensored only)
