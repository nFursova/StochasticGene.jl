# Figure 2 / Figure 3: independent gene and enhancer models

The commands, in order, are in `fig23_runbook.sh`: copy them block by block into an interactive Biowulf
session. All input paths and results folders are set at its top and passed to the scripts. The two
manual decisions are yours: the Task 2B reference, and the final independent gene and enhancer models.

| Script | Step | Output |
|---|---|---|
| `fig23_common.jl` | shared: model set, priors (copied from `12_stage_trace_separate_noise.jl`) | |
| `20_stage_task1_traces.jl` | Task 1: kinetic rates + per-trace noise, Rshift tied | `results/fig23-task1-<tag>/` |
| `21_stage_task2a_ownfrozen.jl` | Task 2A: each model's own noise, Rshift, Eject frozen; G, Initiate, hidden refit | `results/fig23-task2A-<tag>/`, `fig23_task2A_provenance.csv` |
| `22_stage_task2b_reffrozen.jl` | Task 2B: your reference's noise, Rshift, Eject frozen (one architecture per reporter configuration, `SG_REF_ARCH`, or one model, `SG_REF_MODEL`); G, Initiate, hidden refit | `results/fig23-task2B-ref<model>-<tag>/`, `fig23_task2B_provenance.csv` |
| `23_fit_table.jl` | fit / convergence statistics, AIC and WAIC within each dataset; `converged` = max Rhat < 1.1, min ESS > 100 and max \|Geweke\| < 3 (`convergence_failed` names the failed checks); `kinetic_converged` (with `kinetic_max_rhat`, `kinetic_min_ess`, `kinetic_max_geweke`) applies the same rule to the kinetic parameters only (StochasticGene's `transition_rates` + `coupling_parameters` groups), so the rates can be judged when the per-trace noise is not converged; `noise_*` columns give the noise group. Also reads dwell-time fit folders (`-dt-` keys): same columns from the measures files, `data` = dwell, no noise parameters (kinetic = overall, `noise_*` empty), hidden-unit dwell fits swapped back to the trace unit order. Every kinetic rate (`SG_RATETYPE` row, default median; population / shared values) is written on one naming scheme for all fits: `Rate_ij`, `Initiate`, `Rshift_i`, `Eject`, `hidden_kf`, `hidden_kb`, `gamma_<R12|R23|Ini>` (noise and Decay not listed) | `<folder>/fig23_fit_table.csv` |
| `24_simulate_decode.jl` | 100 simulations with StochasticGene `simulate_trace_vector` (reporter counts only, matched to the number and lengths of the traces; hidden-unit models with the coupled simulator), Viterbi decoding of the experimental traces, ON/OFF dwells | `<folder>/simulations/<key>/` |
| `25_fcs.R` | FCS with your `fcs_multitau_xcor_final.R`, as `0_experimental.R` | `<folder>/simulations/<key>/fcs_<key>.csv.gz` |
| `26_collect_long_table.jl` | one long table + summary per task | `<folder>/simulations/fig23_long_<task>.csv.gz`, `fig23_summary_<task>.csv` |
| `30_stage_dwell_expanded.jl` | parallel: ON/OFF dwell-time fits, same models, trace priors | `results/fig23-dwell-model-<cond>-<tag>/` |
| `30_re_stage_dwell_expanded.jl` | continue finished dwell-time fits (`SG_FROM_TAG`) from their posterior medians with all saved settings; only propcv (0.1) and maxtime (24 h) change | `results/fig23-dwell-model-<cond>-<new tag>/` |
| `31_dwell_report.jl`, `.py` (+ `fig23_trace_dwell.jl`) | dwell-time fits: fits vs observed ON/OFF histograms, AIC / WAIC, KS, Rhat, posterior-median rates in trace-fit order (`rates.csv`; curves and KS also at the median rates, AIC at the ML rates); trace fits (folders with `simulations/`): decoded experimental vs decoded simulated ON/OFF dwells, AIC_sim, Monte-Carlo p_KS / p_LL, band coverage; autocorrelation (from 25_fcs.R) of raw intensity, ON and reporter count, experiment vs simulations, with ACF coverage. Separate PDFs `<out>_dwellfits.pdf`, `<out>_tracefits.pdf`. The dwell-fit PDF has, per set of histograms, summary pages before the per-model pages: ON / OFF x CDF / survival with the data's 95% bootstrap band, panels by architecture (colour = reporter configuration) and by reporter configuration (colour = architecture). All pages US letter, plot panels height = 0.9 x width | `<folder>/dwelltime_report/`; `<folder>/simulations/dwell_report/` |
| `32_compare_rates.R` | kinetic rates of the same model under two fits, two separate analyses: `--trace`/`--dwell` (trace vs dwell-time fits) and `--own`/`--ref` (Task 2A vs 2B); each runs when both its folder sets are given. Per condition: model × rate heatmap with the fold change in every cell, and posterior medians A vs B per rate; base R | `<outdir>/<analysis>/<analysis>_<condition>.pdf`, `.html`, `<analysis>_comparison.csv` |

## Models

There are 9 reporter configurations (R, S, insertstep): 301 401 501 302 403 504 303 404 505, with no splicing. Each
configuration has 12 models:

- **2-state:** `none` (linear), `gior` (existing Giorgetti-style hidden unit on R12), `hIni`
  (hidden unit on Initiate), and `hR12Ini` (the same hidden unit on R12 and Initiate, with separate gammas).
- **3-state:** `none`, `cyc`, `kp`, and hidden-unit models `hR12`, `hR23`, `hIni`, `hR12R23`, `hR12R23Ini`.

R12 and R23 are promoter transitions; Ini is Initiate. A hidden unit is a 2-state regime. In its high
state it multiplies each targeted rate by (1 + gamma), with one gamma per target (`:activate`).

For example, `2301hIni` regulates Initiate and `2301hR12Ini` regulates R12 and Initiate.
In the latter, the high hidden state multiplies R12 by `(1 + gamma_R12)` and Initiate by
`(1 + gamma_Ini)`. Both gammas are fitted independently with the existing gamma priors.
The new variants need initial fits before they can be continued from their own fitted medians.
Use full names in `SG_MODELS` to select only the new two-state variants; the `hIni` topology
filter selects both two-state and three-state models.

The trace fits and the dwell-time fits have the same model names, the same 108 models per dataset, and the
same priors.

Check the target rates, separate fitted gammas and model counts without running fits:
`julia --project="$SG_PROJECT" "$FIG23/check_hidden_models.jl"`.

## Long table (one per task)

Columns: `task, condition, sample, model, key, sim, cell, source, observable, statistic, x, value, censored`.

- `sim`: 0 is the experimental data and the model theory; 1-100 are the simulations.
- `cell`: the trace index, mapped to trace files in `fig23_cells_<task>.csv`.
- `source`: `experimental`, `sim_truth` (simulated reporter counts) or `model_theory` (`sim_decoded` only in runs of the earlier version).
- Individual dwells: `statistic = dwell`, `observable = on/off`, `x` = the dwell index within the cell,
  `value` = minutes, and `censored` is true when the dwell touches the first or last frame.
- ON means reporter count > 0.
- Distributions: `pdf`, `cdf` and `survival` (all dwells, censored included, one-frame bins;
  `SG_DWELL_INCLUDE_CENSORED=false` for uncensored only).
- Per-cell statistics: `off_cv`, `on_fraction`, `mean_reporters`, `n_dwell`.
- FCS: `G` (with `G_se` for the experimental data) for the `reporter` and `binary` observables, and `signal` (raw intensity) for the experiment only.

## Notes

- **Ranking:** rank by AIC. In Task 1, StochasticGene's WAIC treats each whole trace as one point
  and pools all stored draws. With per-trace noise fitted, pWAIC is unreliable. In Task 2A and 2B,
  where nothing is fitted per trace, WAIC and AIC agree closely.
- **Noise SDs and script 13:** in classic hierarchical rate files, the trace-block columns of shared
  parameters (the noise SDs) keep their starting values, because the likelihood reads them from the
  population block. `13_continue_trace_fixnoise.jl` copies the columns as stored, so its stage B froze
  the per-trace noise SDs at the prior values. 21 and 22 write the fitted population value into every
  block. 24 warns if a rate file has the script-13 pattern.
- **Task 2B with a different R:** when the reference R differs from the candidate's, 22 copies the
  reference's per-step Rshift and Eject unchanged, without rescaling. This is recorded in the provenance file.
- **Comparing dwell distributions:** compare simulations with the experiment (same trace lengths, same
  censoring). The theory curves assume infinitely long traces.
- **Hidden-unit dwell fits:** these keep the existing dwell layout (hidden unit = unit 1), so their rate
  order differs from the trace fits (promoter = unit 1). Coupled dwell fits need
  `stochasticgene_coupled_dwell_patch.jl`; 30 adds it to their fit scripts.
  `31_dwell_report.jl` writes `dwelltime_report/rates.csv` with every posterior-median rate (`SG_RATETYPE`) of the dwell fits in trace-fit
  order and with trace-fit labels (e.g. dwell `Rate1_12`, the hidden k_f, is trace `Rate2_12`; dwell
  `Initiate2` is trace `Initiate1`); the trace noise parameters are listed with empty values.
- **Dwell times of the trace fits:** `31_dwell_report.jl <task folder>` compares the dwells of the decoded
  experimental traces with those of the simulated reporter counts (StochasticGene's `simulate_trace_vector` at
  the posterior-median rates, burn-in 10 time constants of the slowest rate, no emission noise; same trace
  lengths and censoring). The
  experimental curves carry a 95% band from a cell bootstrap (1000 replicates, seed 1234, as in your R scripts);
  the dwell-fit histograms have no cell identity, so their band resamples dwells. Each model
  decodes the experiment itself, so the experimental dwell counts can differ slightly between models.
