#!/usr/bin/env Rscript
# 32_compare_rates.R -- compare the posterior kinetic rates of the SAME model fitted in two ways. Two analyses,
# each run only when both of its folder sets are given:
#   trace_vs_dwell   --trace (trace fits, e.g. Task 1 or Task 2A)  vs  --dwell (direct dwell-time fits)
#                    fold change = dwell / trace
#   own_vs_ref       --own (Task 2A: each model's own frozen noise)  vs  --ref (Task 2B: noise etc. from the reference)
#                    fold change = reference / own
# For every condition (dataset x condition, e.g. 3Prime gene, 3Prime enhancer, 5Prime gene, 5Prime enhancer) one PDF
# and one self-contained HTML report: model x rate heatmap of the fold change (value printed in every cell), then
# posterior medians A vs B per rate (colour = promoter topology, symbol = reporter configuration, so each model has
# its own colour-symbol pair). Base R only (no extra packages).
#
#   Rscript 32_compare_rates.R [--trace FOLDER[,FOLDER] --dwell FOLDER[,FOLDER]] [--own FOLDER --ref FOLDER]
#                              [--outdir DIR] [--z 1.96]
#
#   FOLDER       a folder under $SG_ROOT/results or a path; several comma-separated folders are pooled (e.g. the
#                gene and enhancer dwell-fit folders)
#   --outdir     [$SG_ROOT/results/rate_comparison]; writes <outdir>/<analysis>/:
#                  <analysis>_<condition>.pdf / .html     one per condition
#                  <analysis>_comparison.csv              one row per condition x model x rate (medians, 95% intervals,
#                                                         log2FC, z, status, CI overlap, convergence of both fits)
#                  <analysis>_rates.csv                   every rate read
#   --z          threshold on |z| for status "differs" in the CSV and the HTML tables [1.96]
#
# What is read (per fit key, key = <dataset>-<tr|trs|dt>-<model>-<condition>):
#   param-stats_<key>.txt  StochasticGene posterior summaries of the FITTED parameters: median and the 2.5% /
#                          97.5% quantiles (rows 4, 6, 8). Trace fits: the population (hyper_) block; joint
#                          fits: the shared (_top) rates.
#   rates_<key>.txt        median row (row 4): Initiate / Rshift / Eject when they are not fitted (frozen in
#                          Task 2A/2B), used as fixed values without an interval.
#   convergence            trace folders: fig23_fit_table.csv (kinetic_converged, else converged; 23_fit_table.jl),
#                          dwell folders: fig23_fit_table.csv (23_fit_table.jl) and/or dwelltime_report/fits.csv
#                          (converged; 31_dwell_report.jl).
#                          Only written to the comparison CSV, not used in the figures.
# Kinetic rates only (noise and decay are not compared). Labels are put on one scale for all fit types:
#   k12, k21, k23, k32, ...  promoter transitions G_i -> G_j        Initiate, Rshift (= Rshift_1, all tied), Eject
#   hidden kf / kb           hidden regime unit low -> high / high -> low
#   gamma(R12|R23|Ini)       coupling of the hidden unit to that promoter rate (target order of the model name)
# Dwell fits of hidden-unit models number the units the other way round (unit 1 = hidden regime); this is
# undone here, as in 31_dwell_report.jl.
#
# Difference of one rate between fit A and fit B (posteriors treated as independent and log-normal):
#   FC = median_B / median_A, log2FC = log2(FC)
#   z = ln(FC) / sqrt(s_A^2 + s_B^2),  s = (ln q97.5 - ln q2.5) / (2 * 1.96)  (0 if fixed)
#   status: differs (|z| > Z), consistent, or fixed (fixed in both fits: no uncertainty to test).

args <- commandArgs(trailingOnly = TRUE)
ROOT <- Sys.getenv("SG_ROOT", ".")
OUTDIR <- ""
SETS <- list()
ZCRIT <- qnorm(0.975)
i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (i == length(args)) stop(a, " needs a value")
  v <- args[i + 1]
  if (a %in% c("--trace", "--dwell", "--own", "--ref")) {
    SETS[[sub("^--", "", a)]] <- strsplit(v, ",", fixed = TRUE)[[1]]
  } else if (a == "--outdir") {
    OUTDIR <- v
  } else if (a == "--z") {
    ZCRIT <- as.numeric(v)
  } else if (a == "--root") {
    ROOT <- v
  } else stop("unknown argument ", a)
  i <- i + 2
}
ANALYSES <- list(
  trace_vs_dwell = list(A = "trace", B = "dwell", la = "traces", lb = "dwell"),
  own_vs_ref = list(A = "own", B = "ref", la = "own noise", lb = "reference"))
for (an in names(ANALYSES)) {
  ab <- c(ANALYSES[[an]]$A, ANALYSES[[an]]$B); have <- ab %in% names(SETS)
  if (any(have) && !all(have)) stop(an, ": give both --", ab[1], " and --", ab[2])
  if (!all(have)) ANALYSES[[an]] <- NULL
}
if (!length(ANALYSES)) stop("give --trace and --dwell (trace_vs_dwell) and/or --own and --ref (own_vs_ref)")
if (OUTDIR == "") OUTDIR <- file.path(ROOT, "results", "rate_comparison")

folder_path <- function(f) {
  if (grepl("^/", f) || dir.exists(f)) return(normalizePath(f))
  p <- file.path(ROOT, "results", f)
  if (!dir.exists(p)) stop("folder not found: ", f, " (looked in ", p, ")")
  p
}

# ------------------------------------------------------------------------------------------------
# reading
# ------------------------------------------------------------------------------------------------
KEY_RE <- "^(.+)-(tr|trs|dt)-([23][0-9]{3}[A-Za-z0-9]*)-(.+)$"

hidden_targets <- function(model) {
  top <- sub("^[23][0-9]{3}", "", model)
  if (top == "gior") return("R12")
  if (grepl("^h", top)) return(regmatches(top, gregexpr("R12|R23|Ini", top))[[1]])
  character()
}

canon <- function(lab, swap, targets) {
  l <- sub("_top$", "", sub("^hyper_", "", lab))
  out <- rep(NA_character_, length(l))
  unit <- function(u) { u <- if (u == "") 1L else as.integer(u); if (swap) 3L - u else u }
  for (j in seq_along(l)) {
    x <- l[j]
    if (grepl("^Rate[12]?_[0-9]+$", x)) {
      u <- unit(sub("^Rate([12]?)_.*$", "\\1", x)); ij <- sub("^Rate[12]?_", "", x)
      out[j] <- if (u == 1) paste0("k", ij) else if (ij == "12") "hidden kf" else if (ij == "21") "hidden kb" else paste0("hidden k", ij)
    } else if (grepl("^Initiate[12]?$", x)) {
      if (unit(sub("^Initiate", "", x)) == 1) out[j] <- "Initiate"
    } else if (grepl("^Rshift[12]?_1$", x)) {
      if (unit(sub("^Rshift([12]?)_1$", "\\1", x)) == 1) out[j] <- "Rshift"
    } else if (grepl("^Eject[12]?$", x)) {
      if (unit(sub("^Eject", "", x)) == 1) out[j] <- "Eject"
    } else if (grepl("^Coupling_[0-9]+$", x)) {
      k <- as.integer(sub("^Coupling_", "", x))
      out[j] <- paste0("gamma(", if (k <= length(targets)) targets[k] else k, ")")
    }
  }
  out
}

numline <- function(l) suppressWarnings(as.numeric(strsplit(l, ",", fixed = TRUE)[[1]]))
splitline <- function(l) trimws(strsplit(l, ",", fixed = TRUE)[[1]])

read_convergence <- function(dir) {
  conv <- c()
  ft <- file.path(dir, "fig23_fit_table.csv")
  if (file.exists(ft)) {
    t <- read.csv(ft, stringsAsFactors = FALSE)
    col <- if ("kinetic_converged" %in% names(t)) "kinetic_converged" else if ("converged" %in% names(t)) "converged" else NA
    if (!is.na(col)) conv <- c(conv, setNames(as.logical(t[[col]]), t$key))
  }
  fd <- file.path(dir, "dwelltime_report", "fits.csv")
  if (file.exists(fd)) {
    t <- read.csv(fd, stringsAsFactors = FALSE)
    if ("converged" %in% names(t)) conv <- c(conv, setNames(as.logical(t$converged), t$key))
  }
  conv
}

read_folder <- function(label, dir) {
  conv <- read_convergence(dir)
  rows <- list()
  for (f in list.files(dir, "^param-stats_.*\\.txt$")) {
    key <- sub("^param-stats_(.*)\\.txt$", "\\1", f)
    m <- regmatches(key, regexec(KEY_RE, key))[[1]]
    if (!length(m)) next
    model <- m[4]; targets <- hidden_targets(model)
    ps <- readLines(file.path(dir, f), n = 8)
    if (length(ps) < 8) { message("  ", key, ": incomplete param-stats, skipped"); next }
    hdr <- splitline(ps[1])
    swap <- m[3] == "dt" && any(grepl("^Coupling_", hdr))
    cn <- canon(hdr, swap, targets)
    med <- numline(ps[4]); lo <- numline(ps[6]); hi <- numline(ps[8])
    keep <- which(!is.na(cn) & !duplicated(cn))
    d <- data.frame(rate = cn[keep], median = med[keep], lo = lo[keep], hi = hi[keep], fixed = FALSE,
                    stringsAsFactors = FALSE)
    rf <- file.path(dir, paste0("rates_", key, ".txt"))
    if (file.exists(rf)) {
      rl <- readLines(rf, n = 4)
      if (length(rl) >= 4) {
        rc <- canon(splitline(rl[1]), swap, targets); rv <- numline(rl[4])
        add <- which(rc %in% c("Initiate", "Rshift", "Eject") & !duplicated(rc) & !(rc %in% d$rate))
        if (length(add)) d <- rbind(d, data.frame(rate = rc[add], median = rv[add], lo = rv[add], hi = rv[add],
                                                   fixed = TRUE, stringsAsFactors = FALSE))
      }
    }
    d <- d[is.finite(d$median) & d$median > 0, ]
    if (!nrow(d)) next
    rows[[key]] <- cbind(data.frame(fit = label, folder = basename(dir), key = key, dataset = m[2], kind = m[3],
                                    model = model, condition = m[5],
                                    converged = if (key %in% names(conv)) conv[[key]] else NA,
                                    stringsAsFactors = FALSE), d)
  }
  if (!length(rows)) { message("  ", dir, ": no param-stats files of fit keys"); return(NULL) }
  do.call(rbind, rows)
}

RATE_ORDER <- c("k12", "k21", "k23", "k32", "k13", "k31", "k24", "k42", "k34", "k43", "Initiate", "Rshift", "Eject",
                "hidden kf", "hidden kb", "gamma(R12)", "gamma(R23)", "gamma(Ini)")
rate_levels <- function(r) { u <- unique(r); c(intersect(RATE_ORDER, u), sort(setdiff(u, RATE_ORDER))) }


# ------------------------------------------------------------------------------------------------
# comparison
# ------------------------------------------------------------------------------------------------
read_set <- function(role, label) {
  do.call(rbind, lapply(SETS[[role]], function(f) {
    d <- read_folder(label, folder_path(f))
    cat(sprintf("  %-10s %-50s %4d fits\n", label, f, if (is.null(d)) 0L else length(unique(d$key))))
    d
  }))
}

compare <- function(a, b, la, lb) {
  by <- c("dataset", "condition", "model", "rate")
  keep <- c(by, "key", "kind", "median", "lo", "hi", "fixed", "converged")
  m <- merge(a[keep], b[keep], by = by, suffixes = c("_A", "_B"))
  if (!nrow(m)) return(NULL)
  sdl <- function(lo, hi, fx) ifelse(fx, 0, (log(hi) - log(lo)) / (2 * qnorm(0.975)))
  se <- sqrt(sdl(m$lo_A, m$hi_A, m$fixed_A)^2 + sdl(m$lo_B, m$hi_B, m$fixed_B)^2)
  lr <- log(m$median_B / m$median_A)
  m$FC <- exp(lr)
  m$log2FC <- lr / log(2)
  m$z <- ifelse(se > 0, lr / se, NA)
  m$ci_overlap <- !(m$lo_B > m$hi_A | m$hi_B < m$lo_A)
  m$status <- ifelse(m$fixed_A & m$fixed_B, "fixed", ifelse(!is.na(m$z) & abs(m$z) > ZCRIT, "differs", "consistent"))
  m$set <- paste(m$dataset, m$condition)
  m$A <- la; m$B <- lb
  m
}

# ------------------------------------------------------------------------------------------------
# figures (base graphics; each drawn to the PDF and to a PNG for the HTML)
# ------------------------------------------------------------------------------------------------
PAL <- colorRampPalette(c("#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D"))(101)
FCMAX <- 3                                  # colour scale capped at 8-fold
fccol <- function(x) PAL[pmax(1, pmin(101, round((pmax(-FCMAX, pmin(FCMAX, x)) + FCMAX) / (2 * FCMAX) * 100) + 1))]
fcfmt <- function(v) ifelse(v >= 9.95, sprintf("%.0f", v), ifelse(v >= 0.995, sprintf("%.1f", v),
                       ifelse(v >= 0.01, sprintf("%.2f", v), "<0.01")))
alpha <- function(col, a) {                    # vectorised over col and a
  n <- max(length(col), length(a)); m <- col2rgb(rep_len(col, n)) / 255
  rgb(m[1, ], m[2, ], m[3, ], rep_len(a, n))
}
topology <- function(models) paste0(substr(models, 1, 1), sub("^[23][0-9]{3}", "", models))
TOP_ORDER <- c("2none", "2gior", "2hIni", "2hR12Ini", "3none", "3cyc", "3kp", "3hR12", "3hR23", "3hIni", "3hR12R23", "3hR12R23Ini")
model_order <- function(models) {
  top <- topology(models); cfg <- substr(models, 2, 4)
  models[order(factor(top, levels = unique(c(TOP_ORDER, sort(unique(top))))), cfg)]
}

# heatmap: model x rate, colour = fold change, the fold change printed in every cell
draw_heatmap <- function(x, title, models) {
  rl <- rate_levels(x$rate)
  par(mar = c(5, 11, 8, 7), fig = c(0, 1, 0, 1))
  nr <- length(models); nc <- length(rl)
  plot(NA, xlim = c(0.5, nc + 0.5), ylim = c(nr + 0.5, 0.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i", yaxs = "i")
  title(main = title, line = 6, cex.main = 1.05)
  ix <- match(x$rate, rl); iy <- match(x$model, models); ok <- !is.na(iy)
  rect(0.5, 0.5, nc + 0.5, nr + 0.5, col = "grey92", border = NA)
  rect(ix[ok] - 0.5, iy[ok] - 0.5, ix[ok] + 0.5, iy[ok] + 0.5, col = fccol(x$log2FC[ok]), border = "white", lwd = 0.6)
  text(ix[ok], iy[ok], fcfmt(x$FC[ok]), cex = if (nr > 30) 0.45 else 0.55, col = "black")
  axis(3, at = seq_len(nc), labels = rl, las = 2, tick = FALSE, cex.axis = 0.8, line = -0.6)
  axis(2, at = seq_len(nr), labels = models, las = 1, tick = FALSE, cex.axis = if (nr > 40) 0.55 else 0.7, line = -0.6)
  top <- topology(models); brk <- which(top[-1] != top[-nr])
  if (length(brk)) abline(h = brk + 0.5, col = "grey35", lwd = 0.8)
  usr <- par("usr"); xb <- usr[2] + diff(usr[1:2]) * c(0.04, 0.08)
  yb <- seq(nr * 0.85, nr * 0.15, length.out = 102) + 0.5
  rect(xb[1], yb[-102], xb[2], yb[-1], col = PAL, border = NA, xpd = NA)
  at <- -FCMAX:FCMAX; ya <- yb[1] + (at + FCMAX) / (2 * FCMAX) * (yb[102] - yb[1])
  text(xb[2], ya, ifelse(at >= 0, 2^at, paste0("1/", 2^-at)), pos = 4, cex = 0.65, xpd = NA)
  text(mean(xb), yb[102], sprintf("%s /\n%s", x$B[1], x$A[1]), pos = 3, cex = 0.62, xpd = NA)
  mtext(sprintf("fold change %s / %s of the posterior medians (colour capped at 8-fold); grey = rate not in this model",
                x$B[1], x$A[1]), side = 1, line = 3, cex = 0.6, col = "grey25", adj = 0)
}

# scatter: median rate in A vs B per rate; colour = topology, symbol = reporter configuration
draw_scatter <- function(d, title) {
  rl <- rate_levels(d$rate); nr <- length(rl)
  nc <- min(4, nr); par(mfrow = c(ceiling(nr / nc), nc), mar = c(3.6, 3.8, 2.2, 0.8), oma = c(4, 0, 3.2, 0), mgp = c(2.2, 0.6, 0))
  tops <- unique(c(intersect(TOP_ORDER, topology(d$model)), sort(setdiff(topology(d$model), TOP_ORDER))))
  base <- c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#17BECF", "#393B79", "#637939")
  tcol <- setNames(if (length(tops) <= length(base)) base[seq_along(tops)] else hcl.colors(length(tops), "Dark 3"), tops)
  cfgs <- sort(unique(substr(d$model, 2, 4)))
  ia <- if (length(unique(d$model)) > 30) 0.12 else 0.25      # fainter intervals when many models
  shp <- setNames(rep_len(c(16, 17, 15, 18, 1, 2, 0, 5, 6, 3, 4, 8), length(cfgs)), cfgs)
  for (r in rl) {
    x <- d[d$rate == r, ]
    rng <- range(c(x$lo_A, x$hi_A, x$lo_B, x$hi_B, x$median_A, x$median_B), na.rm = TRUE)
    rng <- 10^(log10(rng) + c(-0.1, 0.1))
    plot(NA, xlim = rng, ylim = rng, log = "xy", xlab = d$A[1], ylab = d$B[1], main = r, cex.main = 0.95, cex.axis = 0.75, cex.lab = 0.8)
    abline(0, 1, col = "grey30"); abline(log10(2), 1, lty = 3, col = "grey50"); abline(-log10(2), 1, lty = 3, col = "grey50")
    col <- tcol[topology(x$model)]
    segments(x$lo_A, x$median_B, x$hi_A, x$median_B, col = alpha(col, ia), lwd = 0.6)
    segments(x$median_A, x$lo_B, x$median_A, x$hi_B, col = alpha(col, ia), lwd = 0.6)
    points(x$median_A, x$median_B, pch = shp[substr(x$model, 2, 4)], col = col, cex = 0.9)
  }
  mtext(title, outer = TRUE, line = 1.5, font = 2, cex = 1.05)
  mtext("posterior medians with 95% intervals (log axes); solid line = equal, dotted = 2-fold",
        side = 3, outer = TRUE, line = 0.4, cex = 0.65, col = "grey25")
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
  plot.new()
  legend("bottom", legend = names(tcol), pch = 15, col = tcol, horiz = TRUE, bty = "n", cex = 0.72, inset = c(0, 0.035),
         title = "colour = promoter topology (G + topology)", title.cex = 0.7)
  legend("bottom", legend = paste0("RSI ", cfgs), pch = shp, col = "grey20", horiz = TRUE, bty = "n", cex = 0.72, inset = 0.002,
         title = "symbol = reporter configuration (R, S, insertstep)", title.cex = 0.7)
}

# ------------------------------------------------------------------------------------------------
# output
# ------------------------------------------------------------------------------------------------
b64 <- function(path) {
  r <- readBin(path, "raw", file.info(path)$size); n <- length(r); pad <- (3 - n %% 3) %% 3
  m <- matrix(as.integer(c(r, as.raw(rep(0, pad)))), nrow = 3)
  v <- m[1, ] * 65536 + m[2, ] * 256 + m[3, ]
  idx <- rbind(v %/% 262144, (v %/% 4096) %% 64, (v %/% 64) %% 64, v %% 64)
  ch <- strsplit("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", "")[[1]][as.vector(idx) + 1]
  if (pad) ch[(length(ch) - pad + 1):length(ch)] <- "="
  paste(ch, collapse = "")
}
esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
html_table <- function(t) {
  h <- paste0("<tr>", paste0("<th>", esc(names(t)), "</th>", collapse = ""), "</tr>")
  b <- vapply(seq_len(nrow(t)), function(i)
    paste0("<tr>", paste0("<td>", esc(format(t[i, ], digits = 3)), "</td>", collapse = ""), "</tr>"), "")
  paste0("<table>", h, paste(b, collapse = ""), "</table>")
}
W <- 11; H <- 8.5

report_set <- function(x, an, s, folders, outbase) {
  A <- x$A[1]; B <- x$B[1]; figs <- character()
  pdf(paste0(outbase, ".pdf"), width = W, height = H, onefile = TRUE, encoding = "WinAnsi")
  pdfdev <- dev.cur()
  emit <- function(f) {
    dev.set(pdfdev); f()
    tmp <- tempfile(fileext = ".png")
    png(tmp, width = W, height = H, units = "in", res = 110, type = if (capabilities("cairo")) "cairo" else "Xlib")
    f(); dev.off(); dev.set(pdfdev)
    figs <<- c(figs, b64(tmp)); unlink(tmp)
  }
  models <- model_order(unique(x$model))
  chunks <- split(models, ceiling(seq_along(models) / 45))
  for (k in seq_along(chunks)) {
    cm <- chunks[[k]]
    emit(function() draw_heatmap(x[x$model %in% cm, ], sprintf("%s vs %s  |  %s%s", B, A, s,
                                 if (length(chunks) > 1) sprintf("  (%d/%d)", k, length(chunks)) else ""), cm))
  }
  emit(function() draw_scatter(x, sprintf("%s vs %s  |  %s: posterior medians per rate", B, A, s)))
  invisible(dev.off())
  # HTML
  rl <- rate_levels(x$rate)
  st <- do.call(rbind, lapply(rl, function(r) {
    y <- x[x$rate == r, ]
    data.frame(rate = r, models = nrow(y), median_FC = fcfmt(median(y$FC)),
               range_FC = paste(fcfmt(min(y$FC)), "-", fcfmt(max(y$FC))),
               differs = sum(y$status == "differs"), higher = sum(y$status == "differs" & y$log2FC > 0),
               lower = sum(y$status == "differs" & y$log2FC < 0), fixed_in_both = sum(y$status == "fixed"),
               stringsAsFactors = FALSE)
  }))
  top <- x[x$status == "differs", ]; top <- top[order(-abs(top$z)), ][seq_len(min(25, nrow(top))), ]
  html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>", esc(paste(an, s)), "</title><style>",
            "body{font-family:Helvetica,Arial,sans-serif;max-width:1200px;margin:24px auto;color:#222;line-height:1.4}",
            "h1{font-size:21px}h3{font-size:15px;margin-top:22px}",
            "table{border-collapse:collapse;font-size:12px;margin:8px 0}td,th{border:1px solid #ddd;padding:3px 7px;text-align:right}",
            "th{background:#f3f3f3}img{width:100%;border:1px solid #eee;margin:6px 0}",
            ".note{font-size:13px;color:#444;background:#f8f8f8;padding:8px 12px;border-left:3px solid #bbb}</style></head><body>",
            sprintf("<h1>%s vs %s &mdash; %s</h1>", esc(B), esc(A), esc(s)),
            sprintf("<p><b>%s</b>: %s<br><b>%s</b>: %s</p>", esc(A), esc(paste(folders$A, collapse = ", ")),
                    esc(B), esc(paste(folders$B, collapse = ", "))),
            paste0("<p class='note'>FC = posterior median in ", esc(B), " / posterior median in ", esc(A),
                   ", per model and kinetic rate (noise not compared). ",
                   sprintf("In the tables a rate <b>differs</b> when |z| &gt; %.2f, z = ln FC / ", ZCRIT),
                   "sqrt(s<sub>A</sub><sup>2</sup> + s<sub>B</sub><sup>2</sup>), s = (ln q<sub>97.5</sub> &minus; ln q<sub>2.5</sub>) / 3.92 ",
                   "(posteriors treated as independent and log-normal). <b>Fixed in both</b>: frozen in both fits ",
                   "(Rshift and Eject in Task 2A / 2B), not tested. Convergence is not used (it is in the comparison CSV).</p>"),
            sprintf("<p>%d models, %d rates compared; %d differ (%d higher, %d lower in %s).</p>",
                    length(unique(x$model)), nrow(x), sum(x$status == "differs"),
                    sum(x$status == "differs" & x$log2FC > 0), sum(x$status == "differs" & x$log2FC < 0), esc(B)),
            "<h3>Per rate</h3>", html_table(st),
            "<h3>Figures</h3>", sprintf("<img src='data:image/png;base64,%s'>", figs))
  if (nrow(top)) {
    tt <- data.frame(model = top$model, rate = top$rate,
                     a = sprintf("%.3g [%.3g, %.3g]", top$median_A, top$lo_A, top$hi_A),
                     b = sprintf("%.3g [%.3g, %.3g]", top$median_B, top$lo_B, top$hi_B),
                     FC = fcfmt(top$FC), z = round(top$z, 1))
    names(tt)[3:4] <- c(paste(A, "median [95%]"), paste(B, "median [95%]"))
    html <- c(html, sprintf("<h3>Largest differences (top %d by |z|)</h3>", nrow(tt)), html_table(tt))
  }
  writeLines(c(html, "</body></html>"), paste0(outbase, ".html"), useBytes = TRUE)
}

for (an in names(ANALYSES)) {
  cfg <- ANALYSES[[an]]
  cat("\n==", an, "\n")
  ra <- read_set(cfg$A, cfg$la); rb <- read_set(cfg$B, cfg$lb)
  if (is.null(ra) || is.null(rb)) { message(an, ": no fits in one of the folder sets, skipped"); next }
  d <- compare(ra, rb, cfg$la, cfg$lb)
  if (is.null(d)) { message(an, ": no model fitted in both, skipped"); next }
  od <- file.path(OUTDIR, an); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  rates <- rbind(ra, rb); rownames(rates) <- NULL
  write.csv(rates, file.path(od, paste0(an, "_rates.csv")), row.names = FALSE)
  out <- d[c("A", "B", "set", "dataset", "condition", "model", "rate", "key_A", "key_B",
             "median_A", "lo_A", "hi_A", "fixed_A", "median_B", "lo_B", "hi_B", "fixed_B",
             "FC", "log2FC", "z", "status", "ci_overlap", "converged_A", "converged_B")]
  write.csv(out, file.path(od, paste0(an, "_comparison.csv")), row.names = FALSE)
  for (s in sort(unique(d$set))) {
    x <- d[d$set == s, ]
    outbase <- file.path(od, paste0(an, "_", gsub("[^A-Za-z0-9]+", "_", s)))
    report_set(x, an, s, list(A = SETS[[cfg$A]], B = SETS[[cfg$B]]), outbase)
    cat(sprintf("  %-22s %3d models, %4d rates, %3d differ -> %s.pdf / .html\n", s, length(unique(x$model)), nrow(x),
                sum(x$status == "differs"), outbase))
  }
  cat("  tables:", file.path(od, paste0(an, "_comparison.csv")), "\n")
}
