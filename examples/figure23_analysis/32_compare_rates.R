#!/usr/bin/env Rscript
# 32_compare_rates.R -- compare the posterior kinetic rates of the SAME model fitted in two ways:
#   traces vs dwell times      (e.g. Task 1 or Task 2A trace fits vs the direct dwell-time fits)
#   own noise vs reference     (Task 2A: each model's own frozen noise vs Task 2B: frozen from the reference)
# Writes one PDF and one self-contained HTML report (figures embedded) plus two CSV tables.
# Base R only (no extra packages).
#
#   Rscript 32_compare_rates.R --out OUTPREFIX \
#       --fit LABEL=FOLDER[,FOLDER...] [--fit ...] [--compare LABEL_A:LABEL_B ...] [--z 1.96]
#
#   --fit LABEL=FOLDER    a set of fits; FOLDER is a folder under $SG_ROOT/results or a path. Several folders
#                         may share one label (comma-separated), e.g. the gene and enhancer dwell-fit folders.
#   --compare A:B         fold change = B / A for every model and rate present in both. Without --compare,
#                         the first --fit is compared with each of the others.
#   --out OUTPREFIX       writes OUTPREFIX.pdf, OUTPREFIX.html, OUTPREFIX_rates.csv, OUTPREFIX_comparison.csv
#                         [default $SG_ROOT/results/rate_comparison/rate_comparison]
#   --z Z                 threshold on |z| for "differs" [1.96]
#
# What is read (per fit key, key = <dataset>-<tr|trs|dt>-<model>-<condition>):
#   param-stats_<key>.txt  StochasticGene posterior summaries of the FITTED parameters: median and the 2.5% /
#                          97.5% quantiles (rows 4, 6, 8). Trace fits: the population (hyper_) block; joint
#                          fits: the shared (_top) rates.
#   rates_<key>.txt        median row (row 4): Initiate / Rshift / Eject when they are not fitted (frozen in
#                          Task 2A/2B), shown as fixed values without an interval.
#   convergence            trace folders: fig23_fit_table.csv (kinetic_converged, else converged; 23_fit_table.jl),
#                          dwell folders: dwelltime_report/fits.csv (converged; 31_dwell_report.jl).
#                          Missing table = unknown. Only written to the comparison CSV, not used in the figures.
# Kinetic rates only (noise and decay are not compared). Labels are put on one scale for all fit types:
#   k12, k21, k23, k32, ...  promoter transitions G_i -> G_j        Initiate, Rshift (= Rshift_1, all tied), Eject
#   hidden kf / kb           hidden regime unit low -> high / high -> low
#   gamma(R12|R23|Ini)       coupling of the hidden unit to that promoter rate (target order of the model name)
# Dwell fits of hidden-unit models number the units the other way round (unit 1 = hidden regime); this is
# undone here, as in 31_dwell_report.jl.
#
# Difference of one rate between fit A and fit B (posteriors treated as independent and log-normal):
#   log2FC = log2(median_B / median_A)
#   z = ln(median_B / median_A) / sqrt(s_A^2 + s_B^2),  s = (ln q97.5 - ln q2.5) / (2 * 1.96)  (0 if fixed)
#   status: differs (|z| > Z), consistent, or fixed (fixed in both fits: no uncertainty to test).
# ci_overlap (do the two 95% intervals overlap) is in the CSV as a more conservative check.

args <- commandArgs(trailingOnly = TRUE)
ROOT <- Sys.getenv("SG_ROOT", ".")
OUT <- ""
FITS <- list()
COMPS <- character()
ZCRIT <- qnorm(0.975)
i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (i == length(args)) stop(a, " needs a value")
  v <- args[i + 1]
  if (a == "--fit") {
    kv <- regmatches(v, regexec("^([^=]+)=(.+)$", v))[[1]]
    if (!length(kv)) stop("--fit needs LABEL=FOLDER, got ", v)
    FITS[[kv[2]]] <- strsplit(kv[3], ",", fixed = TRUE)[[1]]
  } else if (a == "--compare") {
    COMPS <- c(COMPS, v)
  } else if (a == "--out") {
    OUT <- v
  } else if (a == "--z") {
    ZCRIT <- as.numeric(v)
  } else if (a == "--root") {
    ROOT <- v
  } else stop("unknown argument ", a)
  i <- i + 2
}
if (length(FITS) < 2) stop("give at least two --fit LABEL=FOLDER")
if (!length(COMPS)) COMPS <- paste(names(FITS)[1], names(FITS)[-1], sep = ":")
if (OUT == "") OUT <- file.path(ROOT, "results", "rate_comparison", "rate_comparison")
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
for (cp in COMPS) {
  ab <- strsplit(cp, ":", fixed = TRUE)[[1]]
  if (length(ab) != 2 || !all(ab %in% names(FITS))) stop("--compare ", cp, ": both labels must be given with --fit")
}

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

cat("reading fits\n")
RATES <- do.call(rbind, lapply(names(FITS), function(lab) {
  do.call(rbind, lapply(FITS[[lab]], function(f) {
    d <- read_folder(lab, folder_path(f))
    cat(sprintf("  %-14s %-45s %4d fits\n", lab, f, if (is.null(d)) 0L else length(unique(d$key))))
    d
  }))
}))
if (is.null(RATES) || !nrow(RATES)) stop("no fits found")
rownames(RATES) <- NULL
write.csv(RATES, paste0(OUT, "_rates.csv"), row.names = FALSE)

RATE_ORDER <- c("k12", "k21", "k23", "k32", "k13", "k31", "k24", "k42", "k34", "k43", "Initiate", "Rshift", "Eject",
                "hidden kf", "hidden kb", "gamma(R12)", "gamma(R23)", "gamma(Ini)")
rate_levels <- function(r) { u <- unique(r); c(intersect(RATE_ORDER, u), sort(setdiff(u, RATE_ORDER))) }

# ------------------------------------------------------------------------------------------------
# comparison
# ------------------------------------------------------------------------------------------------
compare <- function(la, lb) {
  a <- RATES[RATES$fit == la, ]; b <- RATES[RATES$fit == lb, ]
  by <- c("dataset", "condition", "model", "rate")
  keep <- c(by, "key", "kind", "median", "lo", "hi", "fixed", "converged")
  m <- merge(a[keep], b[keep], by = by, suffixes = c("_A", "_B"))
  if (!nrow(m)) return(NULL)
  sdl <- function(lo, hi, fx) ifelse(fx, 0, (log(hi) - log(lo)) / (2 * qnorm(0.975)))
  se <- sqrt(sdl(m$lo_A, m$hi_A, m$fixed_A)^2 + sdl(m$lo_B, m$hi_B, m$fixed_B)^2)
  lr <- log(m$median_B / m$median_A)
  m$log2FC <- lr / log(2)
  m$z <- ifelse(se > 0, lr / se, NA)
  m$ci_overlap <- !(m$lo_B > m$hi_A | m$hi_B < m$lo_A)
  m$status <- ifelse(m$fixed_A & m$fixed_B, "fixed", ifelse(!is.na(m$z) & abs(m$z) > ZCRIT, "differs", "consistent"))
  m$both_converged <- ifelse(is.na(m$converged_A) | is.na(m$converged_B), NA, m$converged_A & m$converged_B)
  m$set <- paste(m$dataset, m$condition)
  m$A <- la; m$B <- lb
  m
}
CMP <- list()
for (cp in COMPS) {
  ab <- strsplit(cp, ":", fixed = TRUE)[[1]]
  d <- compare(ab[1], ab[2])
  if (is.null(d)) { message("no common model/rate between ", ab[1], " and ", ab[2], ": skipped"); next }
  CMP[[cp]] <- d
  cat(sprintf("%s vs %s: %d models, %d rates compared, %d differ (|z| > %.2f)\n", ab[2], ab[1],
              length(unique(paste(d$set, d$model))), nrow(d), sum(d$status == "differs"), ZCRIT))
}
if (!length(CMP)) stop("nothing to compare")
allcmp <- do.call(rbind, lapply(CMP, function(d) d[c("A", "B", "set", "dataset", "condition", "model", "rate", "key_A", "key_B",
                                                       "median_A", "lo_A", "hi_A", "fixed_A", "median_B", "lo_B", "hi_B", "fixed_B",
                                                       "log2FC", "z", "status", "ci_overlap", "converged_A", "converged_B")]))
rownames(allcmp) <- NULL
write.csv(allcmp, paste0(OUT, "_comparison.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------------------------
# figures (base graphics; each drawn to the PDF and to a PNG for the HTML)
# ------------------------------------------------------------------------------------------------
PAL <- colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))(101)
FCMAX <- 3                                  # colour scale and strip-plot clip: 8-fold
UP <- "#B2182B"; DOWN <- "#2166AC"; GREY <- "grey55"
fccol <- function(x) PAL[pmax(1, pmin(101, round((pmax(-FCMAX, pmin(FCMAX, x)) + FCMAX) / (2 * FCMAX) * 100) + 1))]
foldlab <- function(x) ifelse(x >= 0, sprintf("x%.1f", 2^x), sprintf("/%.1f", 2^-x))
alpha <- function(col, a) {                    # vectorised over col and a
  n <- max(length(col), length(a)); m <- col2rgb(rep_len(col, n)) / 255
  rgb(m[1, ], m[2, ], m[3, ], rep_len(a, n))
}
fcaxis <- function(side, lim) {
  at <- seq(-floor(lim), floor(lim))
  axis(side, at = at, labels = ifelse(at >= 0, 2^at, paste0("1/", 2^-at)), las = 1, cex.axis = 0.8)
}
model_order <- function(models) {
  top <- sub("^[23][0-9]{3}", "", models); G <- substr(models, 1, 1); cfg <- substr(models, 2, 4)
  models[order(G, factor(top, levels = unique(c("none", "cyc", "kp", "gior", "hR12", "hR23", "hIni", "hR12R23", "hR12R23Ini", sort(unique(top))))), cfg)]
}

# 1. overview: every model's fold change per rate, one panel per dataset
draw_overview <- function(d, title) {
  sets <- sort(unique(d$set)); ns <- length(sets)
  par(mfrow = c(ceiling(ns / 2), min(ns, 2)), mar = c(6.5, 4.5, 3, 1), oma = c(2.2, 0, 2.5, 0))
  lim <- max(1.5, min(FCMAX + 0.3, max(abs(d$log2FC), na.rm = TRUE) + 0.3))
  for (s in sets) {
    x <- d[d$set == s, ]; rl <- rate_levels(x$rate); xi <- match(x$rate, rl)
    set.seed(1); jx <- xi + runif(nrow(x), -0.28, 0.28)
    y <- pmax(-lim, pmin(lim, x$log2FC))
    plot(NA, xlim = c(0.5, length(rl) + 0.5), ylim = c(-lim, lim * 1.12), xaxt = "n", yaxt = "n", xlab = "",
         ylab = sprintf("fold change  %s / %s", d$B[1], d$A[1]), main = s, cex.main = 1)
    rect(seq_along(rl) - 0.45, -lim, seq_along(rl) + 0.45, lim, col = rep(c("grey97", NA), length.out = length(rl)), border = NA)
    abline(h = 0, col = "grey30"); abline(h = c(-1, 1), lty = 3, col = "grey50")
    fcaxis(2, lim); axis(1, at = seq_along(rl), labels = rl, las = 2, cex.axis = 0.85)
    st <- x$status
    col <- ifelse(st == "differs", ifelse(x$log2FC > 0, UP, DOWN), GREY)
    points(jx, y, pch = ifelse(st == "fixed", 2, ifelse(st == "differs", 21, 1)), cex = 1.1,
           col = ifelse(st == "fixed", "black", col), bg = alpha(col, 0.85), lwd = 1.2)
    med <- tapply(x$log2FC, factor(x$rate, rl), median)
    segments(seq_along(rl) - 0.38, pmax(-lim, pmin(lim, med)), seq_along(rl) + 0.38, pmax(-lim, pmin(lim, med)), lwd = 2.5)
    nd <- tapply(st == "differs", factor(x$rate, rl), sum); nn <- tapply(st, factor(x$rate, rl), length)
    text(seq_along(rl), lim * 1.07, paste0(nd, "/", nn), cex = 0.72, col = ifelse(nd > 0, UP, "grey40"))
  }
  mtext(title, outer = TRUE, line = 0.8, font = 2, cex = 1.05)
  mtext(sprintf(paste("one point per model.  filled = differs (|z| > %.2f; red higher, blue lower in %s);",
                      "open = consistent;  triangle = fixed in both;",
                      "bar = median;  top: models that differ / compared;  values beyond 8-fold drawn at the edge"),
                ZCRIT, d$B[1]), side = 1, outer = TRUE, line = 0.8, cex = 0.62, col = "grey25")
}

# 2. heatmap: model x rate, fold change colour, fold printed where the rate differs
draw_heatmap <- function(x, title, models) {
  rl <- rate_levels(x$rate)
  par(mar = c(6, 11, 8, 7), fig = c(0, 1, 0, 1))
  nr <- length(models); nc <- length(rl)
  plot(NA, xlim = c(0.5, nc + 0.5), ylim = c(nr + 0.5, 0.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i", yaxs = "i")
  title(main = title, line = 6, cex.main = 1.05)
  ix <- match(x$rate, rl); iy <- match(x$model, models); ok <- !is.na(iy)
  rect(0.5, 0.5, nc + 0.5, nr + 0.5, col = "grey92", border = NA)
  rect(ix[ok] - 0.5, iy[ok] - 0.5, ix[ok] + 0.5, iy[ok] + 0.5, col = fccol(x$log2FC[ok]), border = "white", lwd = 0.6)
  dif <- ok & x$status == "differs"
  if (any(dif)) {
    rect(ix[dif] - 0.47, iy[dif] - 0.47, ix[dif] + 0.47, iy[dif] + 0.47, border = "black", lwd = 1.3)
    text(ix[dif], iy[dif], foldlab(x$log2FC[dif]), cex = 0.6, font = 2, col = ifelse(abs(x$log2FC[dif]) > 2, "white", "black"))
  }
  fx <- ok & x$status == "fixed"
  if (any(fx)) text(ix[fx], iy[fx], ifelse(abs(x$log2FC[fx]) < 1e-9, "=", foldlab(x$log2FC[fx])), cex = 0.55, col = "grey20", font = 3)
  axis(3, at = seq_len(nc), labels = rl, las = 2, tick = FALSE, cex.axis = 0.8, line = -0.6)
  axis(2, at = seq_len(nr), labels = models, las = 1, tick = FALSE, cex.axis = if (nr > 40) 0.55 else 0.7, line = -0.6)
  top <- sub("^[23][0-9]{3}", "", models); brk <- which(top[-1] != top[-nr])
  if (length(brk)) abline(h = brk + 0.5, col = "grey35", lwd = 0.8)
  # colour bar
  usr <- par("usr"); xb <- usr[2] + diff(usr[1:2]) * c(0.04, 0.08)
  yb <- seq(nr * 0.85, nr * 0.15, length.out = 102)
  rect(xb[1], yb[-102], xb[2], yb[-1], col = PAL, border = NA, xpd = NA)
  at <- -FCMAX:FCMAX; ya <- yb[1] + (at + FCMAX) / (2 * FCMAX) * (yb[102] - yb[1])
  text(xb[2], ya, ifelse(at >= 0, 2^at, paste0("1/", 2^-at)), pos = 4, cex = 0.65, xpd = NA)
  text(mean(xb), yb[102], sprintf("%s /\n%s", x$B[1], x$A[1]), pos = 3, cex = 0.62, xpd = NA)
  mtext(sprintf(paste("colour = fold change %s / %s (capped at 8-fold); outlined with fold printed = differs (|z| > %.2f);",
                      "'=' / italic = fixed in both fits; grey = rate not in this model"),
                x$B[1], x$A[1], ZCRIT), side = 1, line = 4, cex = 0.6, col = "grey25", adj = 0)
}

# 3. scatter: median rate in A vs B, per rate, all datasets
draw_scatter <- function(d, title) {
  rl <- rate_levels(d$rate); nr <- length(rl)
  nc <- min(4, nr); par(mfrow = c(ceiling(nr / nc), nc), mar = c(3.6, 3.8, 2.2, 0.8), oma = c(2.2, 0, 3.2, 0), mgp = c(2.2, 0.6, 0))
  sets <- sort(unique(d$set)); scol <- setNames(c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02")[seq_along(sets)], sets)
  for (r in rl) {
    x <- d[d$rate == r, ]
    rng <- range(c(x$lo_A, x$hi_A, x$lo_B, x$hi_B, x$median_A, x$median_B), na.rm = TRUE)
    rng <- 10^(log10(rng) + c(-0.1, 0.1))
    plot(NA, xlim = rng, ylim = rng, log = "xy", xlab = d$A[1], ylab = d$B[1], main = r, cex.main = 0.95, cex.axis = 0.75, cex.lab = 0.8)
    abline(0, 1, col = "grey30"); abline(log10(2), 1, lty = 3, col = "grey50"); abline(-log10(2), 1, lty = 3, col = "grey50")
    c0 <- alpha(scol[x$set], 0.35)
    segments(x$lo_A, x$median_B, x$hi_A, x$median_B, col = c0, lwd = 0.8)
    segments(x$median_A, x$lo_B, x$median_A, x$hi_B, col = c0, lwd = 0.8)
    points(x$median_A, x$median_B, pch = ifelse(x$status == "fixed", 2, 21), col = scol[x$set],
           bg = ifelse(x$status == "differs", scol[x$set], "white"), cex = 1)
  }
  mtext(title, outer = TRUE, line = 1.5, font = 2, cex = 1.05)
  mtext("posterior medians with 95% intervals (log axes); solid line = equal, dotted = 2-fold",
        side = 3, outer = TRUE, line = 0.4, cex = 0.65, col = "grey25")
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
  plot.new(); legend("bottom", legend = c(sets, "differs (filled)", "consistent (open)", "fixed in both"),
                     pch = c(rep(15, length(sets)), 21, 21, 2), col = c(scol, "grey30", "grey30", "grey30"),
                     pt.bg = c(rep(NA, length(sets)), "grey30", "white", NA), horiz = TRUE, bty = "n", cex = 0.75, inset = 0.005)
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
W <- 11; H <- 8.5
pdf_file <- paste0(OUT, ".pdf")
grDevices::pdf(pdf_file, width = W, height = H, onefile = TRUE, encoding = "WinAnsi")
PDFDEV <- dev.cur()
FIGS <- list()                                  # per comparison: list of base64 PNGs
emit <- function(cp, f, h = H) {
  dev.set(PDFDEV); f()
  tmp <- tempfile(fileext = ".png")
  png(tmp, width = W, height = h, units = "in", res = 110, type = if (capabilities("cairo")) "cairo" else "Xlib")
  f(); dev.off(); dev.set(PDFDEV)
  FIGS[[cp]] <<- c(FIGS[[cp]], b64(tmp)); unlink(tmp)
}

for (cp in names(CMP)) {
  d <- CMP[[cp]]; A <- d$A[1]; B <- d$B[1]
  emit(cp, function() draw_overview(d, sprintf("%s vs %s: fold change of each rate, every model", B, A)))
  for (s in sort(unique(d$set))) {
    x <- d[d$set == s, ]; models <- model_order(unique(x$model))
    chunks <- split(models, ceiling(seq_along(models) / 45))
    for (k in seq_along(chunks)) {
      cm <- chunks[[k]]
      emit(cp, function() draw_heatmap(x[x$model %in% cm, ], sprintf("%s vs %s  |  %s%s", B, A, s,
                                                                        if (length(chunks) > 1) sprintf("  (%d/%d)", k, length(chunks)) else ""), cm))
    }
  }
  emit(cp, function() draw_scatter(d, sprintf("%s vs %s: posterior medians per rate", B, A)))
}
invisible(dev.off())

# summary table per comparison: dataset x rate
summ <- function(d) {
  g <- split(d, list(d$set, factor(d$rate, rate_levels(d$rate))), drop = TRUE)
  do.call(rbind, lapply(g, function(x) data.frame(
    set = x$set[1], rate = x$rate[1], models = nrow(x),
    median_fold = foldlab(median(x$log2FC)),
    differs = sum(x$status == "differs"), higher = sum(x$status == "differs" & x$log2FC > 0),
    lower = sum(x$status == "differs" & x$log2FC < 0), fixed = sum(x$status == "fixed"),
    stringsAsFactors = FALSE)))
}
esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s)))
html_table <- function(t, hl = NULL) {
  h <- paste0("<tr>", paste0("<th>", esc(names(t)), "</th>", collapse = ""), "</tr>")
  b <- vapply(seq_len(nrow(t)), function(i) {
    cls <- if (!is.null(hl) && hl[i]) " class='hl'" else ""
    paste0("<tr", cls, ">", paste0("<td>", esc(format(t[i, ], digits = 3)), "</td>", collapse = ""), "</tr>")
  }, "")
  paste0("<table>", h, paste(b, collapse = ""), "</table>")
}
# compact summary: rate x dataset, cell = median fold (models that differ / compared), shaded when any differ
html_pivot <- function(s, B) {
  sets <- sort(unique(s$set)); rl <- rate_levels(s$rate)
  h <- paste0("<tr><th>rate</th>", paste0("<th>", esc(sets), "</th>", collapse = ""), "</tr>")
  b <- vapply(rl, function(r) {
    cells <- vapply(sets, function(st) {
      x <- s[s$rate == r & s$set == st, ]
      if (!nrow(x)) return("<td class='na'></td>")
      txt <- sprintf("%s <span class='n'>(%d/%d%s)</span>", x$median_fold, x$differs, x$models,
                     if (x$differs > 0) sprintf(": %d&uarr; %d&darr;", x$higher, x$lower) else "")
      if (x$fixed == x$models) txt <- sprintf("%s <span class='n'>(fixed in both)</span>", x$median_fold)
      sprintf("<td%s>%s</td>", if (x$differs > 0) " class='hl'" else "", txt)
    }, "")
    paste0("<tr><th>", esc(r), "</th>", paste(cells, collapse = ""), "</tr>")
  }, "")
  paste0("<table class='pv'>", h, paste(b, collapse = ""), "</table>",
         sprintf("<p class='n'>median fold change %s / A over models (x = higher, / = lower in %s); ", esc(B), esc(B)),
         "in brackets: models where the rate differs / models compared, with how many are higher (&uarr;) or lower (&darr;).</p>")
}
html <- c("<!DOCTYPE html><html><head><meta charset='utf-8'><title>Rate comparison</title><style>",
          "body{font-family:Helvetica,Arial,sans-serif;max-width:1200px;margin:24px auto;color:#222;line-height:1.4}",
          "h1{font-size:22px}h2{font-size:18px;border-bottom:2px solid #ddd;padding-top:18px}h3{font-size:15px}",
          "table{border-collapse:collapse;font-size:12px;margin:8px 0}td,th{border:1px solid #ddd;padding:3px 7px;text-align:right}",
          "th{background:#f3f3f3}tr.hl td,td.hl{background:#fde0dc}td.na{background:#fafafa}.n{color:#666;font-size:11px}table.pv th{text-align:left}img{width:100%;border:1px solid #eee;margin:6px 0}",
          ".note{font-size:13px;color:#444;background:#f8f8f8;padding:8px 12px;border-left:3px solid #bbb}",
          "nav a{margin-right:14px}</style></head><body>",
          "<h1>Kinetic rates of the same model under different fits</h1>",
          paste0("<p class='note'>Fold change = B / A of posterior medians (one point / cell per model and rate). ",
                 sprintf("A rate <b>differs</b> when |z| &gt; %.2f, z = ln(median<sub>B</sub>/median<sub>A</sub>) / ", ZCRIT),
                 "sqrt(s<sub>A</sub><sup>2</sup> + s<sub>B</sub><sup>2</sup>), s = (ln q<sub>97.5</sub> &minus; ln q<sub>2.5</sub>) / 3.92, ",
                 "treating the two posteriors as independent and log-normal. <b>Fixed</b>: the rate is frozen in both fits ",
                 "(Rshift and Eject in Task 2A / 2B), so it is shown but not tested. Noise parameters are not compared. ",
                 "Convergence is not used in the figures (it is in the comparison CSV: converged_A / converged_B).</p>"),
          "<p>Fits: ", paste(sprintf("<b>%s</b> = %s", esc(names(FITS)), esc(vapply(FITS, paste, "", collapse = ", "))), collapse = "; "), "</p>",
          "<nav>", paste(sprintf("<a href='#c%d'>%s vs %s</a>", seq_along(CMP), esc(sapply(CMP, function(d) d$B[1])),
                                 esc(sapply(CMP, function(d) d$A[1]))), collapse = ""), "</nav>")
for (k in seq_along(CMP)) {
  d <- CMP[[k]]; cp <- names(CMP)[k]; s <- summ(d)
  top <- d[d$status == "differs", ]; top <- top[order(-abs(top$z)), ][seq_len(min(25, nrow(top))), ]
  html <- c(html, sprintf("<h2 id='c%d'>%s vs %s</h2>", k, esc(d$B[1]), esc(d$A[1])),
            sprintf("<p>%d models, %d rates compared; %d differ (%d higher, %d lower in %s).</p>",
                    length(unique(paste(d$set, d$model))), nrow(d), sum(d$status == "differs"),
                    sum(d$status == "differs" & d$log2FC > 0), sum(d$status == "differs" & d$log2FC < 0), esc(d$B[1])),
            "<h3>Per rate and dataset</h3>", html_pivot(s, d$B[1]),
            "<h3>Figures</h3>", sprintf("<img src='data:image/png;base64,%s'>", FIGS[[cp]]))
  if (nrow(top)) {
    tt <- data.frame(set = top$set, model = top$model, rate = top$rate,
                     A = sprintf("%.3g [%.3g, %.3g]", top$median_A, top$lo_A, top$hi_A),
                     B = sprintf("%.3g [%.3g, %.3g]", top$median_B, top$lo_B, top$hi_B),
                     fold = foldlab(top$log2FC), z = round(top$z, 1))
    names(tt)[4:5] <- c(paste(d$A[1], "median [95%]"), paste(d$B[1], "median [95%]"))
    html <- c(html, sprintf("<h3>Largest differences (top %d by |z|)</h3>", nrow(tt)), html_table(tt))
  }
}
html <- c(html, sprintf("<p>Tables: %s, %s</p></body></html>", esc(basename(paste0(OUT, "_rates.csv"))),
                        esc(basename(paste0(OUT, "_comparison.csv")))))
writeLines(html, paste0(OUT, ".html"), useBytes = TRUE)
cat("wrote", pdf_file, "\n     ", paste0(OUT, ".html"), "\n     ", paste0(OUT, "_comparison.csv"), "\n     ", paste0(OUT, "_rates.csv"), "\n")
