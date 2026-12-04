#!/usr/bin/env Rscript
# 25_fcs.R -- FCS / autocorrelation of the experimental, simulated and decoded traces written by
# 24_simulate_decode.jl (Figure 2/3, Task 3, step 7), with the user's fcs_multitau_xcor_final.R,
# exactly as 0_experimental.R uses it.
#
#   Rscript 25_fcs.R FCS_SOURCE.R KEYDIR_OR_OUTDIR [BOOTSTRAP_REPS=200] [EPSILON=1e-7] [INTERVAL_MIN=1.6666666666666667] [overwrite]
#
#   FCS_SOURCE.R       your fcs_multitau_xcor_final.R; sourced with sys.source into a private
#                      environment (its command-line block does not run), nothing is copied or changed
#   KEYDIR_OR_OUTDIR   one per-key folder of 24_simulate_decode.jl (<OUTDIR>/<key>, holding
#                      traces_<key>.csv.gz and meta_<key>.toml), or the whole OUTDIR (every key folder
#                      in it that has no fcs file yet; add "overwrite" to redo)
#   BOOTSTRAP_REPS     bootstrap replicates over experimental traces for G_se (as 0_experimental.R)
#   EPSILON            added to every trace before correlating (as 0_experimental.R)
#   INTERVAL_MIN       frame interval in minutes (framerate = 1 / (60 * INTERVAL_MIN) Hz)
#
# Per trace, as 0_experimental.R:
#   env$multi_tau_xcorr(a + epsilon, a + epsilon, framerate = 1/(60*interval.min), M = 4, bg_correct = FALSE)
# then env$coulon_average over the traces of one simulation (or of the experiment), and for the
# experiment the SD of the Coulon average over BOOTSTRAP_REPS resamplings of the traces
# (set.seed(20261106), as 0_experimental.R).
#
# Observables (column observable):
#   reporter   reporter count of the observed unit: experimental = Viterbi-decoded (the predictedtraces
#              Reporters, as 0_experimental.R), sim_truth = simulated, sim_decoded = decoded simulation
#   binary     1 * (reporter > 0) of the same
#   signal     intensity on the raw scale: experimental = the raw trace column the fit read (before
#              zero-median), sim_truth = simulated intensity mapped back through the inverse of the
#              loader's zero-median transform (y * scale + median of the paired experimental trace;
#              see 24_simulate_decode.jl). Not written for sim_decoded (same intensities as sim_truth).
#              Curves whose sums are not positive are NA in fcs_multitau_xcor_final.R (Gn needs
#              Mdirect, Mdelayed > 0).
#
# Output: <keydir>/fcs_<key>.csv.gz, rows in the long schema of 24_simulate_decode.jl:
#   task, condition, sample, model, key, sim, cell (= all), source, observable, statistic (G; G_se
#   for experimental), x (lag in minutes; negative = backward lags of multi_tau_xcorr, kept as
#   0_experimental.R keeps them), value, censored (NA)

args <- commandArgs(TRUE)
if (length(args) < 2) stop("usage: Rscript 25_fcs.R FCS_SOURCE.R KEYDIR_OR_OUTDIR [BOOTSTRAP_REPS] [EPSILON] [INTERVAL_MIN] [overwrite]")
source.file <- args[1]
target <- args[2]
B <- if (length(args) > 2) as.integer(args[3]) else 200L
epsilon <- if (length(args) > 3) as.numeric(args[4]) else 1e-7
interval.min <- if (length(args) > 4) as.numeric(args[5]) else 5/3
overwrite <- length(args) > 5 && tolower(args[6]) %in% c("overwrite", "true", "1", "yes")
if (!file.exists(source.file)) stop("FCS source not found: ", source.file)
if (!dir.exists(target)) stop("folder not found: ", target)
if (is.na(B) || B < 1) stop("BOOTSTRAP_REPS must be >= 1")
if (!is.finite(epsilon) || !is.finite(interval.min) || interval.min <= 0) stop("bad EPSILON or INTERVAL_MIN")

env <- new.env(parent = globalenv())
sys.source(source.file, envir = env)
for (f in c("multi_tau_xcorr", "coulon_average"))
  if (!exists(f, envir = env, inherits = FALSE)) stop(source.file, " does not define ", f)
framerate <- 1 / (60 * interval.min)

# minimal reader of the flat meta_<key>.toml written by 24_simulate_decode.jl
read_meta <- function(path) {
  lines <- readLines(path, warn = FALSE)
  out <- list()
  for (l in lines) {
    m <- regmatches(l, regexec('^([A-Za-z_]+) = "(.*)"$', l))[[1]]
    if (length(m) == 3) out[[m[2]]] <- m[3]
  }
  out
}

# key folders to process
key_dirs <- function(path) {
  own <- list.files(path, pattern = "^traces_.*\\.csv(\\.gz)?$")
  if (length(own) > 0) return(normalizePath(path))
  subs <- list.dirs(path, recursive = FALSE)
  subs[vapply(subs, function(d) length(list.files(d, pattern = "^traces_.*\\.csv(\\.gz)?$")) > 0, logical(1))]
}

curve <- function(a) env$multi_tau_xcorr(a + epsilon, a + epsilon, framerate = framerate, M = 4, bg_correct = FALSE)

process_key <- function(dir) {
  tf <- list.files(dir, pattern = "^traces_.*\\.csv(\\.gz)?$", full.names = TRUE)
  if (length(tf) != 1) stop(dir, ": expected one traces_<key>.csv(.gz), found ", length(tf))
  key <- sub("^traces_(.*)\\.csv(\\.gz)?$", "\\1", basename(tf))
  meta.file <- file.path(dir, paste0("meta_", key, ".toml"))
  if (!file.exists(meta.file)) stop(dir, ": meta_", key, ".toml missing (24_simulate_decode.jl did not finish this key)")
  out.file <- file.path(dir, paste0("fcs_", key, ".csv.gz"))
  if (file.exists(out.file) && !overwrite) { cat(key, ": fcs file exists, skipped (add 'overwrite' to redo)\n"); return(invisible()) }
  meta <- read_meta(meta.file)
  for (f in c("task", "condition", "sample", "model", "key"))
    if (is.null(meta[[f]])) stop(meta.file, ": field ", f, " missing")
  t0 <- Sys.time()
  tr <- read.csv(tf, colClasses = c("integer", "integer", "integer", "numeric", "numeric", "numeric", "numeric", "numeric"),
                 na.strings = c("NA"))
  need <- c("sim", "cell", "frame", "intensity", "signal", "reporters_true", "reporters_decoded", "posterior_on")
  if (!identical(names(tr), need)) stop(tf, ": unexpected columns ", paste(names(tr), collapse = ","))
  tr <- tr[order(tr$sim, tr$cell, tr$frame), ]
  by.sim <- split(seq_len(nrow(tr)), tr$sim)
  sims <- as.integer(names(by.sim))
  if (!(0L %in% sims)) stop(tf, ": no experimental rows (sim 0)")
  prefix <- c(meta$task, meta$condition, meta$sample, meta$model, meta$key)
  rows <- list(); k <- 0
  add <- function(sim, source, obs, stat, x, value) {
    k <<- k + 1
    rows[[k]] <<- data.frame(task = prefix[1], condition = prefix[2], sample = prefix[3], model = prefix[4],
      key = prefix[5], sim = sim, cell = "all", source = source, observable = obs, statistic = stat,
      x = x, value = value, censored = NA, stringsAsFactors = FALSE)
  }
  set.seed(20261106)
  # [review fix] one set of bootstrap selections over the experimental traces, shared by every
  # observable (reporter, binary, signal), exactly as 0_experimental.R draws `selections` once and
  # reuses it for all curves (paired-trace bootstrap). Previously redrawn per observable.
  n.exp <- length(unique(tr$cell[by.sim[["0"]]]))
  selections <- replicate(B, sample(seq_len(n.exp), n.exp, replace = TRUE), simplify = FALSE)
  for (s in sims) {
    idx <- by.sim[[as.character(s)]]
    cells <- split(idx, tr$cell[idx])
    sources <- if (s == 0) list(experimental = "reporters_decoded") else
                 list(sim_truth = "reporters_true", sim_decoded = "reporters_decoded")
    for (src in names(sources)) {
      col <- sources[[src]]
      obs.list <- c("reporter", "binary", if (src != "sim_decoded") "signal")
      for (obs in obs.list) {
        vals <- lapply(cells, function(ii) {
          if (obs == "signal") tr$signal[ii] else {
            a <- tr[[col]][ii]
            if (obs == "binary") 1 * (a > 0) else a
          }
        })
        if (obs == "signal" && all(vapply(vals, function(v) all(is.na(v)), logical(1)))) next
        if (any(vapply(vals, function(v) any(!is.finite(v)), logical(1))))
          stop(key, " sim ", s, " ", src, " ", obs, ": non-finite values in the traces")
        curves <- lapply(vals, curve)
        avg <- env$coulon_average(curves)
        if (is.null(avg)) { cat(key, ": no valid curves for sim", s, src, obs, "\n"); next }
        add(s, src, obs, "G", avg$lag_s / 60, avg$Gn_mean)
        if (s == 0) {
          if (length(curves) != n.exp) stop(key, ": experimental curve count ", length(curves), " != ", n.exp)
          boots <- vapply(selections, function(pick) {
            b <- env$coulon_average(curves[pick])
            b$Gn_mean[match(avg$lag_s, b$lag_s)]
          }, numeric(length(avg$lag_s)))
          add(s, src, obs, "G_se", avg$lag_s / 60, apply(matrix(boots, nrow = length(avg$lag_s)), 1, sd, na.rm = TRUE))
        }
      }
    }
  }
  out <- do.call(rbind, rows)
  tmp <- paste0(out.file, ".tmp")
  con <- gzfile(tmp, "w")
  write.table(out, con, sep = ",", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "NA")
  close(con)
  file.rename(tmp, out.file)
  ng <- length(unique(out$x[out$statistic == "G" & out$sim == 0 & out$observable == "reporter"]))
  cat(sprintf("%s: %d simulations + experiment, %d cells, %d lags per curve, %d rows -> %s (%.1f s)\n",
              key, length(sims) - 1, length(unique(tr$cell[by.sim[["0"]]])),
              ng, nrow(out), out.file, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

dirs <- key_dirs(target)
if (length(dirs) == 0) stop("no traces_<key>.csv(.gz) under ", target)
failed <- character(0)
for (d in dirs) {
  res <- tryCatch({ process_key(d); NULL }, error = function(e) conditionMessage(e))
  if (!is.null(res)) { cat("FAILED", d, ":", res, "\n"); failed <- c(failed, d) }
}
if (length(failed) > 0) quit(status = 1)
