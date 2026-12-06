#!/usr/bin/env python3
"""Plots of the ON/OFF dwell-time report (step 2 of 2, after 31_dwell_report.jl), in two SEPARATE PDF files:
the dwell-time fits (fitted to the ON/OFF histograms) and the trace fits (decoded experiment vs simulated reporter counts).

    python3 31_dwell_report.py FOLDER [FOLDER ...] --out report.pdf [--root SG_ROOT] [--dwell | --trace]

FOLDER: a results folder under <root>/results (root: --root, else $SG_ROOT, else /data/Larsonlab/Nadya/StochasticGene)
or an absolute path. Each folder is recognised by what 31_dwell_report.jl wrote into it:
  dwell-time-fit folder  <FOLDER>/dwelltime_report/fits.csv + distributions.csv
  trace-fit folder       <FOLDER>/simulations/dwell_report/trace_dwell_fits.csv + trace_dwell_distributions.csv
                         (or <FOLDER>/dwell_report/... when FOLDER is the simulations folder itself)
--dwell / --trace use only that kind (a folder without it is an error). Outputs, next to --out (report.pdf):
  report_dwellfits.pdf  + report_dwellfits_model_ranking.csv   when any dwell-time-fit folder is given
  report_tracefits.pdf  + report_tracefits_model_ranking.csv   when any trace-fit folder is given
The two analyses are never mixed (separate files, separate rankings).

Dwell-time fits (report_dwellfits.pdf). Fits are compared only with fits of the same histograms (same source, sample
and condition, i.e. the same data files); folders with fits of the same histograms are compared together. Per set of
histograms (dataset):
  1. ranking page: models ranked by AIC: delta AIC (below 2 = as good as the best, above 10 = clearly worse), delta
     WAIC, Akaike weight, KS distance ON / OFF (largest gap between the data and model CDFs), largest Rhat, number of
     parameters; NOT CONVERGED unless max Rhat < 1.1, min ESS > 100 and max |Geweke| < 3
  2. overview page: ON and OFF, data (points) and every model (lines; the three best by AIC in colour), CDF and
     survival
  3. summary pages, for ON and OFF and for PDF, CDF and survival separately (data = points in every panel):
     a. panels = promoter architecture (G + topology: 2none, 2gior, 3none, 3cyc, 3kp, 3hR12, ...),
        colour = reporter configuration (R S insertstep: 301, 401, ...)
     b. panels = reporter configuration, colour = architecture
     c. 2-state vs 3-state: one panel per 3-state architecture with its 2-state counterpart (3none / 3cyc / 3kp vs
        2none; hidden-unit architectures vs 2gior), colour = reporter configuration, open circles + dashed = 2-state,
        filled triangles + solid = 3-state
  4. model pages, two models per page in order of delta AIC: per model 2 rows (ON, OFF) x 3 columns (PDF, CDF,
     survival), data (points) vs the fitted model (line); title: key, dAIC, dWAIC, KS ON/OFF, Rhat
Trace fits (report_tracefits.pdf). Per folder and dataset (condition x sample, joint fits separately):
  1. ranking page: models ranked by AIC_sim (simulation-based: -2 sum_k n_k log p_k + 2 n_params, p_k the pooled
     pmf of the simulations), with LL per event, p_KS and p_LL (Monte-Carlo goodness of fit; small = the
     experiment is unlike the model's own simulations), band coverage ON / OFF and the trace fit's own delta AIC
  2. model pages, two models per page in order of delta AIC_sim: 3 rows x 3 columns per model:
     rows 1-2 (ON, OFF) x (PDF, CDF, survival): decoded experiment (points, grey = 95% cell bootstrap), simulated
       reporter counts (mean over simulations = line, 2.5-97.5% band over simulations = shading);
     row 3, autocorrelation G(tau) (25_fcs.R, fcs_<key>.csv.gz; positive lags, log time axis) of the raw intensity,
       ON (binary, reporter > 0) and the reporter count: experiment (points, grey = +/- 1.96 bootstrap SE) vs
       simulations (mean, 2.5-97.5% band of the simulated ON / reporter count; the raw intensity is not
       simulated, so that panel shows the experiment only). ACF coverage = fraction of lags where the
       experimental G lies inside the simulation band. The row is empty when 25_fcs.R has not run for the key.
     title: key, dAIC_sim, LL/event, p_KS and coverage ON/OFF, ACF coverage, trace-fit dAIC
  Also written: report_tracefits_acf.csv (the plotted autocorrelation summaries); the ranking CSV gets
  acf_coverage_signal / _binary / _reporter.
PDF and survival on a log y axis (zeros and values below 1e-5 of the largest left out); CDF linear.
The metric definitions are in the header of 31_dwell_report.jl.
"""
import argparse, itertools, os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BEST = ["#d1495b", "#2a78d6", "#3c9d5d"]     # the three best models (validated categorical order)
OTHER = "#c8c8c8"
DATA = "black"
MODEL = "#d1495b"                            # dwell fits: fitted model
SIM = "#2a78d6"                              # trace fits: simulations
TRUTH = "#555555"                            # trace fits: simulated truth
KINDS = ["pdf", "cdf", "survival"]
YLABEL = {"pdf": "probability per bin", "cdf": "fraction in this bin or earlier",
          "survival": "fraction in this bin or later"}


# ------------------------------------------------------------------------------------------------
# reading
# ------------------------------------------------------------------------------------------------
def folder_path(folder, root):
    return Path(folder) if os.path.isabs(folder) else Path(root) / "results" / folder


def trace_report_dir(path):
    for d in (path / "simulations" / "dwell_report", path / "fig23_sim" / "dwell_report", path / "dwell_report"):
        if (d / "trace_dwell_fits.csv").exists():
            return d
    return None


def classify(folders, root, force):
    dwell, trace = [], []
    for folder in folders:
        path = folder_path(folder, root)
        has_dwell = (path / "dwelltime_report" / "fits.csv").exists()
        tdir = trace_report_dir(path)
        if force == "dwell":
            if not has_dwell:
                raise SystemExit(f"{path / 'dwelltime_report' / 'fits.csv'} not found: run 31_dwell_report.jl {folder} first")
            dwell.append(path)
        elif force == "trace":
            if tdir is None:
                raise SystemExit(f"no trace_dwell_fits.csv under {path}: run 31_dwell_report.jl {folder} first")
            trace.append(tdir)
        elif tdir is not None:
            trace.append(tdir)
        elif has_dwell:
            dwell.append(path)
        else:
            raise SystemExit(f"{path}: neither dwelltime_report/fits.csv nor simulations/dwell_report/trace_dwell_fits.csv; "
                             f"run 31_dwell_report.jl {folder} first")
    return dwell, trace


def read_dwell(paths):
    fits, dists = [], []
    for path in paths:
        report = path / "dwelltime_report"
        f = pd.read_csv(report / "fits.csv")
        d = pd.read_csv(report / "distributions.csv").rename(columns={"data_pdf": "data", "model_pdf": "model"})
        f["folder"] = d["folder"] = path.name
        fits.append(f)
        dists.append(d)
    dists = pd.concat(dists, ignore_index=True)
    # older dwelltime_report.jl CSVs have only the probabilities: derive cdf and survival
    if "data_cdf" not in dists.columns:
        dists = dists.sort_values(["folder", "key", "dttype", "time"])
        g = dists.groupby(["folder", "key", "dttype"], sort=False)
        for col in ("data", "model"):
            dists[f"{col}_cdf"] = g[col].cumsum()
            dists[f"{col}_survival"] = 1 - dists[f"{col}_cdf"] + dists[col]
    return pd.concat(fits, ignore_index=True), dists


def read_trace(dirs):
    fits, dists = [], []
    for d in dirs:
        f = pd.read_csv(d / "trace_dwell_fits.csv")
        f["_simdir"] = str(d.parent)          # <folder>/simulations: per-key folders with fcs_<key>.csv.gz
        fits.append(f)
        dists.append(pd.read_csv(d / "trace_dwell_distributions.csv"))
    return pd.concat(fits, ignore_index=True), pd.concat(dists, ignore_index=True)


# ------------------------------------------------------------------------------------------------
# dwell-time fits: ranking and overview (unchanged pages of the previous report)
# ------------------------------------------------------------------------------------------------
def rank(fits):
    """Delta AIC and Akaike weight within each set of histograms; label = model, plus the folder where the same model
    name was fitted in two folders."""
    fits = fits.copy()
    fits["delta_AIC"] = fits["AIC"] - fits.groupby("data")["AIC"].transform("min")
    w = np.exp(-0.5 * fits["delta_AIC"])
    fits["weight"] = w / w.groupby(fits["data"]).transform("sum")
    repeated = fits.duplicated(["data", "model"], keep=False)
    fits["label"] = np.where(repeated, fits["model"] + " (" + fits["folder"] + ")", fits["model"])
    return fits.sort_values(["data", "AIC"]).reset_index(drop=True)


def title_of(group):
    """'model / 3Prime / enhancer' from the data files of a group."""
    first = str(group["data"].iloc[0]).split(";")[0]
    source = Path(first).parent.name
    name = Path(first).stem.split("_")                  # 3Prime_enhancer_ON
    return f"{source} histograms, {name[0]}, {name[1] if len(name) > 1 else ''}"


def bar_ranking(ax, labels, delta, texts, xlabel):
    n = len(labels)
    y = np.arange(n)[::-1]
    colours = [BEST[i] if i < 3 else "#7a7a7a" for i in range(n)]
    d = np.where(np.isfinite(delta), np.maximum(delta, 0), np.nan)
    ax.barh(y, np.nan_to_num(d, nan=0) + 1, color=colours, height=0.7)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.axvline(3, color="black", lw=0.6, ls=":")      # delta = 2
    ax.axvline(11, color="black", lw=0.6, ls="--")    # delta = 10
    ax.set_xlabel(xlabel)
    for yi, t in zip(y, texts):
        ax.text(1.03, yi, t, va="center", fontsize=7, family="monospace", transform=ax.get_yaxis_transform())


def not_converged(row, prefix=""):
    """Convergence flag: the 'converged' column (Rhat, ESS and Geweke checks) when present, else max Rhat > 1.1."""
    c = row.get(prefix + "converged") if hasattr(row, "get") else None
    if c is not None and pd.notna(c) and str(c) not in ("", "NA"):
        if str(c).lower() == "true":
            return ""
        why = row.get(prefix + "convergence_failed", "")
        return f"  NOT CONVERGED ({why})" if pd.notna(why) and str(why) else "  NOT CONVERGED"
    r = row.get(prefix + "max_rhat")
    return "  NOT CONVERGED (Rhat)" if r is not None and pd.notna(r) and r > 1.1 else ""


def ranking_page(group, title):
    n = len(group)
    fig, ax = plt.subplots(figsize=(13, max(3.0, 0.32 * n + 1.6)))
    texts = []
    for _, row in group.iterrows():
        flag = not_converged(row)
        dwaic = f'   dWAIC {row["delta_WAIC"]:8.1f}' if "delta_WAIC" in row and pd.notna(row["delta_WAIC"]) else ""
        texts.append(f'dAIC {row["delta_AIC"]:8.1f}{dwaic}   w {row["weight"]:.2f}   KS ON {row["KS_ON"]:.3f}   '
                     f'KS OFF {row["KS_OFF"]:.3f}   Rhat {row["max_rhat"]:.2f}   k {row["parameters"]}{flag}')
    bar_ranking(ax, group["label"], group["delta_AIC"].to_numpy(), texts,
                "delta AIC + 1 (log scale; dotted = delta AIC 2, dashed = 10)")
    events = f'{group["events_ON"].iloc[0]:.0f} ON and {group["events_OFF"].iloc[0]:.0f} OFF events'
    ax.set_title(f"DWELL-TIME FITS. {title}: models ranked by AIC ({events})", fontsize=10, loc="left")
    h = fig.get_size_inches()[1]
    fig.subplots_adjust(left=0.17, right=0.42, bottom=0.7 / h, top=1 - 0.45 / h)
    return fig


def distribution_page(group, dists, title):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    order = list(group.index)
    for col, dttype in enumerate(["ON", "OFF"]):
        for row, kind in enumerate(["cdf", "survival"]):
            ax = axes[row, col]
            data_drawn = False
            for rank_i, i in reversed(list(enumerate(order))):      # best drawn last, on top
                fit = group.loc[i]
                d = dists[(dists["folder"] == fit["folder"]) & (dists["key"] == fit["key"]) & (dists["dttype"] == dttype)]
                if d.empty:
                    continue
                d = d.sort_values("time")
                if not data_drawn:
                    ax.plot(d["time"], curve(d, "data", kind), "o", ms=3, color="black", label="data", zorder=10)
                    data_drawn = True
                best = rank_i < 3
                ax.plot(d["time"], curve(d, "model", kind), color=BEST[rank_i] if best else OTHER,
                        lw=1.6 if best else 0.7, zorder=5 if best else 1,
                        label=f'{fit["label"]} (dAIC {fit["delta_AIC"]:.1f})' if best else None)
            if kind == "cdf":
                ax.set_ylim(-0.02, 1.02)
            else:
                ax.set_yscale("log")
            ax.set_xlabel("dwell time (as in the histogram files)")
            ax.set_ylabel(YLABEL[kind])
            ax.set_title(f"{dttype} times, {'CDF' if kind == 'cdf' else kind}", fontsize=9)
    axes[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle(f"DWELL-TIME FITS. {title}: data and models (grey = the other models)", fontsize=10, x=0.01, ha="left")
    fig.tight_layout()
    return fig


def curve(d, col, kind):
    """One plotted curve of distributions.csv rows (sorted by time): col = data or model; kind = pdf, cdf, survival.
    PDF and survival: values a log axis can show (> 1e-5 of the largest), CDF: as is."""
    v = d[col if kind == "pdf" else f"{col}_{kind}"].to_numpy(float)
    return v if kind == "cdf" else logmask(v)


# ------------------------------------------------------------------------------------------------
# dwell-time fits: summary pages (all models of a set of histograms on one page, faceted)
# ------------------------------------------------------------------------------------------------
# architecture = G + promoter topology (2none, 3kp, 3hIni, ...), reporter configuration = R S insertstep (301, ...),
# both from the model name <G><R><S><insertstep><topology>.
ARCH_ORDER = ["2none", "2gior", "3none", "3cyc", "3kp", "3hR12", "3hR23", "3hIni", "3hR12R23", "3hR12R23Ini"]
CONFIG_ORDER = ["301", "302", "303", "401", "403", "404", "501", "504", "505"]
PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]
# 2-state counterpart of each 3-state architecture: no hidden unit -> 2none, hidden unit -> 2gior (the only 2-state
# hidden-unit model; its hidden regime acts on R12)
TWO_STATE_OF = {"3none": "2none", "3cyc": "2none", "3kp": "2none", "3hR12": "2gior", "3hR23": "2gior",
                "3hIni": "2gior", "3hR12R23": "2gior", "3hR12R23Ini": "2gior"}
KIND_NAME = {"pdf": "PDF", "cdf": "CDF", "survival": "survival"}


def arch_config(model):
    m = str(model)
    return (m[0] + m[4:], m[1:4]) if len(m) > 4 and m[:4].isdigit() else (m, "")


def ordered(values, order):
    return [v for v in order if v in values] + sorted(v for v in values if v not in order)


def colour_map(values, order):
    return {v: PALETTE[i % len(PALETTE)] for i, v in enumerate(ordered(values, order))}


def facet_axes(n, figsize=(15, 10.5)):
    ncol = 4 if n > 9 else 3 if n > 4 else n
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize, sharex=True, sharey=True, squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_axis_off()
    return fig, list(axes.flat)


def summary_frame(group, dists, dttype):
    """Rows of the set's fits with architecture, configuration and the (time-sorted) distribution rows."""
    out = []
    for _, fit in group.iterrows():
        d = dists[(dists["folder"] == fit["folder"]) & (dists["key"] == fit["key"]) & (dists["dttype"] == dttype)]
        if d.empty:
            continue
        a, c = arch_config(fit["model"])
        out.append((a, c, fit, d.sort_values("time")))
    return out


def finish_summary(fig, axes, kind, dttype, handles, title, what, xmax):
    for ax in axes:
        if not ax.axison:
            continue
        if kind == "cdf":
            ax.set_ylim(-0.02, 1.02)
        else:
            ax.set_yscale("log")
        ax.set_xlim(0, 1.03 * xmax)
        ax.tick_params(labelsize=7)
    ncol = fig.axes[0].get_subplotspec().get_gridspec().ncols
    for i, ax in enumerate(axes):
        if ax.axison:
            ax.tick_params(labelbottom=True)
            i % ncol == 0 and ax.set_ylabel(YLABEL[kind], fontsize=7)
            ax.set_xlabel("dwell time (histogram units)", fontsize=7)
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 12), fontsize=8, frameon=False)
    fig.suptitle(f"DWELL-TIME FITS. {title}: {dttype} times, {KIND_NAME[kind]}. {what}", fontsize=10, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    return fig


def data_handle():
    return plt.Line2D([], [], ls="none", marker="o", ms=3, color=DATA, label="data")


def facet_page(rows, kind, dttype, title, by):
    """by = 'arch': one panel per architecture, colour = reporter configuration; by = 'config': the reverse."""
    panel_of, colour_of = (0, 1) if by == "arch" else (1, 0)
    panels = ordered({r[panel_of] for r in rows}, ARCH_ORDER if by == "arch" else CONFIG_ORDER)
    colours = colour_map({r[colour_of] for r in rows}, CONFIG_ORDER if by == "arch" else ARCH_ORDER)
    fig, axes = facet_axes(len(panels))
    xmax = max(xmax_of(d["time"].to_numpy(), d["data"].to_numpy(), d["model"].to_numpy()) for *_, d in rows)
    for ax, p in zip(axes, panels):
        sel = [r for r in rows if r[panel_of] == p]
        d0 = sel[0][3]
        ax.plot(d0["time"], curve(d0, "data", kind), "o", ms=2.2, color=DATA, zorder=10)
        for r in sel:
            ax.plot(r[3]["time"], curve(r[3], "model", kind), color=colours[r[colour_of]], lw=1.2)
        ax.set_title(p if by == "arch" else f"reporter configuration {p}", fontsize=9)
    handles = [data_handle()] + [plt.Line2D([], [], color=c, lw=1.5, label=k) for k, c in colours.items()]
    what = ("panels = promoter architecture, colour = reporter configuration (R S insertstep)" if by == "arch" else
            "panels = reporter configuration (R S insertstep), colour = promoter architecture")
    return finish_summary(fig, axes, kind, dttype, handles, title, what, xmax)


def two_vs_three_page(rows, kind, dttype, title):
    """One panel per 3-state architecture with its 2-state counterpart (TWO_STATE_OF); colour = reporter
    configuration, marker = 2-state (open circle, dashed) or 3-state (filled triangle, solid)."""
    archs = {r[0] for r in rows}
    panels = [a for a in ordered(archs, ARCH_ORDER) if a in TWO_STATE_OF and TWO_STATE_OF[a] in archs]
    if not panels:
        return None
    colours = colour_map({r[1] for r in rows}, CONFIG_ORDER)
    fig, axes = facet_axes(len(panels))
    xmax = max(xmax_of(d["time"].to_numpy(), d["data"].to_numpy(), d["model"].to_numpy()) for *_, d in rows)
    for ax, a3 in zip(axes, panels):
        a2 = TWO_STATE_OF[a3]
        sel = [r for r in rows if r[0] in (a2, a3)]
        d0 = sel[0][3]
        ax.plot(d0["time"], curve(d0, "data", kind), "o", ms=2.2, color=DATA, zorder=10)
        for a, c, _, d in sel:
            three = a == a3
            n = len(d)
            ax.plot(d["time"], curve(d, "model", kind), color=colours[c], lw=1.1, ls="-" if three else "--",
                    marker="^" if three else "o", ms=3.5, mfc=colours[c] if three else "white",
                    markevery=max(1, n // 12), zorder=3 if three else 2)
        ax.set_title(f"{a2} vs {a3}", fontsize=9)
    handles = ([data_handle()] + [plt.Line2D([], [], color=c, lw=1.5, label=k) for k, c in colours.items()] +
               [plt.Line2D([], [], color="black", ls="--", marker="o", mfc="white", ms=4, label="2-state"),
                plt.Line2D([], [], color="black", ls="-", marker="^", ms=4, label="3-state")])
    return finish_summary(fig, axes, kind, dttype, handles, title,
                          "2-state vs 3-state models per architecture; colour = reporter configuration", xmax)


def summary_pages(group, dists, title):
    """Per ON / OFF and per PDF / CDF / survival: by architecture, by reporter configuration, 2- vs 3-state."""
    for dttype in ["ON", "OFF"]:
        rows = summary_frame(group, dists, dttype)
        if not rows:
            continue
        for kind in KINDS:
            yield facet_page(rows, kind, dttype, title, "arch")
            yield facet_page(rows, kind, dttype, title, "config")
            fig = two_vs_three_page(rows, kind, dttype, title)
            if fig is not None:
                yield fig


# ------------------------------------------------------------------------------------------------
# per-model pages (both kinds): two models per page, each 2 rows (ON, OFF) x 3 columns (PDF, CDF, survival)
# ------------------------------------------------------------------------------------------------
def logmask(v, ref=None):
    """Values a log axis can show: > 1e-5 of the largest of ref (default v), else NaN."""
    v = np.asarray(v, float)
    r = np.asarray(v if ref is None else ref, float)
    top = np.nanmax(r) if np.any(np.isfinite(r)) else np.nan
    return np.where(np.isfinite(v) & (v > 1e-5 * top), v, np.nan)


def short_folder(folder):
    """Results-folder name for titles: the last path component, skipping simulations / dwell_report."""
    parts = [x for x in str(folder).replace("\\", "/").split("/") if x and x not in ("simulations", "fig23_sim", "dwell_report")]
    return parts[-1] if parts else str(folder)


def model_pages(blocks, draw, suptitle, nrows=2):
    """blocks: list of (block title, payload); two per page. draw(axes nrows x 3, payload) fills one block. Yields
    one figure per page (saved and closed by the caller before the next is drawn)."""
    for start in range(0, len(blocks), 2):
        fig = plt.figure(figsize=(11, 13.5 if nrows == 2 else 19.5))
        head, *subs = fig.subfigures(3, 1, height_ratios=[0.035, 1, 1], hspace=0.02)
        head.text(0.01, 0.5, suptitle, fontsize=9, ha="left", va="center", color="#444444")
        for j, sub in enumerate(subs):
            if start + j >= len(blocks):
                sub.set_facecolor("none")
                continue
            title, payload = blocks[start + j]
            axes = sub.subplots(nrows, 3)
            draw(axes, payload)
            sub.suptitle(title, fontsize=9, x=0.01, ha="left", family="monospace")
            handles, labels = axes[0, 0].get_legend_handles_labels()
            # legend below the block, so it never collides with the (long) block title
            sub.legend(handles, labels, loc="lower center", fontsize=7.5, frameon=False, ncol=4,
                       bbox_to_anchor=(0.5, 0.0))
            sub.subplots_adjust(left=0.08, right=0.98, top=0.88 if nrows == 2 else 0.875,
                                bottom=0.13 if nrows == 2 else 0.09, hspace=0.42 if nrows == 2 else 0.5, wspace=0.28)
        yield fig


def style_axis(ax, kind, dttype, xlabel):
    if kind != "cdf":
        ax.set_yscale("log")
    else:
        ax.set_ylim(-0.02, 1.02)
    ax.set_title(f"{dttype}, {kind.upper() if kind != 'survival' else 'survival'}", fontsize=8)
    ax.set_xlabel(xlabel, fontsize=7)
    ax.set_ylabel(YLABEL[kind], fontsize=7)
    ax.tick_params(labelsize=7)


def xmax_of(t, *pdfs):
    """Last time at which any of the probabilities is visible on the log axis (same x range for a row)."""
    shown_any = np.zeros(len(t), bool)
    for p in pdfs:
        shown_any |= np.isfinite(logmask(p))
    return t[shown_any].max() if shown_any.any() else t.max()


def draw_exp_band(ax, t, dd, prefix, kind, label):
    """95% bootstrap band of the experimental curve (columns <prefix>_q025_<kind>, <prefix>_q975_<kind>)."""
    lo_c, hi_c = f"{prefix}_q025_{kind}", f"{prefix}_q975_{kind}"
    if lo_c not in dd.columns or dd[lo_c].isna().all():
        return
    lo, hi = dd[lo_c].to_numpy(float), dd[hi_c].to_numpy(float)
    if kind != "cdf":
        floor = 1e-5 * np.nanmax(hi) if np.isfinite(hi).any() else 0.0
        show = hi > floor
        lo = np.where(show, np.maximum(lo, floor), np.nan)
        hi = np.where(show, hi, np.nan)
    ax.fill_between(t, lo, hi, color=DATA, alpha=0.18, lw=0, label=label, zorder=0)


def draw_dwell_block(axes, payload):
    d = payload
    for r, dttype in enumerate(["ON", "OFF"]):
        dd = d[d["dttype"] == dttype].sort_values("time")
        for c, kind in enumerate(KINDS):
            ax = axes[r, c]
            if dd.empty:
                ax.set_axis_off()
                continue
            dcol, mcol = ("data", "model") if kind == "pdf" else (f"data_{kind}", f"model_{kind}")
            y_d, y_m = dd[dcol].to_numpy(), dd[mcol].to_numpy()
            if kind != "cdf":
                y_d, y_m = logmask(y_d), logmask(y_m)
            draw_exp_band(ax, dd["time"].to_numpy(), dd, "data", kind, "data, 95% bootstrap (dwells)")
            ax.plot(dd["time"], y_d, "o", ms=2.8, color=DATA, label="data (histogram)", zorder=5)
            ax.plot(dd["time"], y_m, color=MODEL, lw=1.6, label="fitted model", zorder=4)
            style_axis(ax, kind, dttype, "dwell time (histogram units)")
            ax.set_xlim(0, 1.03 * xmax_of(dd["time"].to_numpy(), dd["data"].to_numpy(), dd["model"].to_numpy()))


def dwell_model_pages(group, dists, title):
    blocks = []
    for _, fit in group.iterrows():
        d = dists[(dists["folder"] == fit["folder"]) & (dists["key"] == fit["key"])]
        flag = not_converged(fit)
        dw = f'{fit["delta_WAIC"]:.1f}' if "delta_WAIC" in fit and pd.notna(fit["delta_WAIC"]) else "NA"
        t = (f'{fit["key"]}   [{short_folder(fit["folder"])}]\n'
             f'dAIC {fit["delta_AIC"]:.1f}   dWAIC {dw}   KS ON {fit["KS_ON"]:.3f}   KS OFF {fit["KS_OFF"]:.3f}   '
             f'Rhat {fit["max_rhat"]:.2f}   k {fit["parameters"]}{flag}')
        blocks.append((t, d))
    yield from model_pages(blocks, draw_dwell_block,
                       f"DWELL-TIME FITS. {title}: experimental histogram (points, grey = 95% dwell bootstrap) vs "
                       f"fitted model at posterior-median rates (line), ordered by delta AIC")


ACF_OBS = [("signal", "raw intensity"), ("binary", "ON (reporter > 0)"), ("reporter", "reporter count")]


def load_acf(simdir, key):
    """Autocorrelation summaries of one key from 25_fcs.R (fcs_<key>.csv.gz), positive lags only: per observable
    and lag the experimental G and bootstrap SE, and over the simulations (simulated reporter counts, sim_truth;
    the raw intensity is not simulated) the mean and 2.5/97.5% quantiles. Older runs with decoded simulations:
    ON / reporter from sim_decoded plus the sim_truth mean.
    None when the file is missing."""
    f = Path(simdir) / key / f"fcs_{key}.csv.gz"
    if not f.exists():
        return None
    a = pd.read_csv(f, usecols=["sim", "source", "observable", "statistic", "x", "value"])
    a = a[a["x"] > 0]
    has_dec = bool((a["source"] == "sim_decoded").any())   # older runs of 24 decoded the simulations
    out = []
    for obs, _ in ACF_OBS:
        e = a[(a["source"] == "experimental") & (a["observable"] == obs)]
        res = pd.DataFrame({"exp_G": e[e["statistic"] == "G"].groupby("x")["value"].mean(),
                            "exp_G_se": e[e["statistic"] == "G_se"].groupby("x")["value"].mean()})
        simsrc = "sim_decoded" if (has_dec and obs != "signal") else "sim_truth"
        sm = a[(a["source"] == simsrc) & (a["observable"] == obs) & (a["statistic"] == "G")]
        if not sm.empty:
            g = sm.groupby("x")["value"]
            res = res.join(pd.DataFrame({"sim_mean": g.mean(), "sim_q025": g.quantile(0.025),
                                         "sim_q975": g.quantile(0.975)}), how="outer")
        if obs != "signal" and has_dec:
            tr = a[(a["source"] == "sim_truth") & (a["observable"] == obs) & (a["statistic"] == "G")]
            if not tr.empty:
                res = res.join(tr.groupby("x")["value"].mean().rename("truth_mean"), how="outer")
        res = res.reset_index().rename(columns={"x": "lag_min"})
        res.insert(0, "sim_source", simsrc)
        res.insert(0, "observable", obs)
        out.append(res)
    acf = pd.concat(out, ignore_index=True)
    for c in ("exp_G", "exp_G_se", "sim_mean", "sim_q025", "sim_q975", "truth_mean"):
        if c not in acf.columns:
            acf[c] = np.nan
    return acf


def acf_coverage(acf, obs):
    """Fraction of lags where the experimental G lies inside the 2.5-97.5% simulation band."""
    if acf is None:
        return np.nan
    x = acf[(acf["observable"] == obs)].dropna(subset=["exp_G", "sim_q025", "sim_q975"])
    if x.empty:
        return np.nan
    return float(((x["exp_G"] >= x["sim_q025"]) & (x["exp_G"] <= x["sim_q975"])).mean())


def draw_acf_row(axes, acf):
    for c, (obs, name) in enumerate(ACF_OBS):
        ax = axes[c]
        x = None if acf is None else acf[acf["observable"] == obs].sort_values("lag_min")
        if x is None or x.empty or x["exp_G"].isna().all():
            ax.text(0.5, 0.5, "no autocorrelation\n(run 25_fcs.R)", ha="center", va="center", fontsize=8,
                    color="#777777", transform=ax.transAxes)
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(f"autocorrelation, {name}", fontsize=8)
            continue
        t = x["lag_min"].to_numpy(float)
        if x["sim_q025"].notna().any():
            ax.fill_between(t, x["sim_q025"], x["sim_q975"], color=SIM, alpha=0.22, lw=0, zorder=1)
            ax.plot(t, x["sim_mean"], color=SIM, lw=1.6, zorder=3)
        if obs != "signal" and x["truth_mean"].notna().any():
            ax.plot(t, x["truth_mean"], color=TRUTH, lw=0.8, ls="--", zorder=2)
        if x["exp_G_se"].notna().any():
            ax.fill_between(t, x["exp_G"] - 1.96 * x["exp_G_se"], x["exp_G"] + 1.96 * x["exp_G_se"], color=DATA,
                            alpha=0.18, lw=0, zorder=0)
        ax.plot(t, x["exp_G"], "o", ms=2.8, color=DATA, zorder=5)
        ax.axhline(0, color="#999999", lw=0.5, zorder=0)
        ax.set_xscale("log")
        ax.set_title(f"autocorrelation, {name}", fontsize=8)
        ax.set_xlabel("lag (min)", fontsize=7)
        ax.set_ylabel("G(tau)", fontsize=7)
        ax.tick_params(labelsize=7)


def draw_trace_block(axes, payload):
    d, acf = payload
    if axes.shape[0] > 2:
        draw_acf_row(axes[2], acf)
    for r, dttype in enumerate(["ON", "OFF"]):
        dd = d[d["dttype"] == dttype].sort_values("time")
        for c, kind in enumerate(KINDS):
            ax = axes[r, c]
            if dd.empty:
                ax.set_axis_off()
                continue
            t = dd["time"].to_numpy()
            e = dd[f"exp_{kind}"].to_numpy()
            mean = dd[f"sim_mean_{kind}"].to_numpy()
            lo, hi = dd[f"sim_q025_{kind}"].to_numpy(), dd[f"sim_q975_{kind}"].to_numpy()
            tr = dd[f"truth_{kind}"].to_numpy()
            if kind != "cdf":
                ref = np.concatenate([mean, e])
                floor = 1e-5 * np.nanmax(ref)
                e, mean, tr = logmask(e, ref), logmask(mean, ref), logmask(tr, ref)
                show = hi > floor
                lo = np.where(show, np.maximum(lo, floor), np.nan)
                hi = np.where(show, hi, np.nan)
            ax.fill_between(t, lo, hi, color=SIM, alpha=0.22, lw=0, label="simulations, 95% band", zorder=1)
            ax.plot(t, mean, color=SIM, lw=1.6, label="simulations, mean", zorder=3)
            if np.isfinite(tr).any():                      # only for older runs with decoded simulations
                ax.plot(t, tr, color=TRUTH, lw=0.8, ls="--", label="simulated truth", zorder=2)
            draw_exp_band(ax, t, dd, "exp", kind, "experiment, 95% bootstrap (cells)")
            ax.plot(t, e, "o", ms=2.8, color=DATA, label="decoded experiment", zorder=5)
            if kind != "cdf":
                vals = np.concatenate([v[np.isfinite(v)] for v in (e, mean)])
                if vals.size:
                    ax.set_ylim(vals.min() / 3, 1.5 * vals.max())
            style_axis(ax, kind, dttype, "dwell time (min)")
            ax.set_xlim(0, 1.03 * xmax_of(t, dd["exp_pdf"].to_numpy(), dd["sim_mean_pdf"].to_numpy()))


def fmt(v, spec):
    return "NA" if pd.isna(v) else format(v, spec)


def trace_model_pages(group, dists, title, acfs):
    blocks = []
    for _, fit in group.iterrows():
        d = dists[(dists["folder"] == fit["folder"]) & (dists["key"] == fit["key"])]
        acf = acfs.get((fit["_simdir"], fit["key"]))
        conv = not_converged(fit, "trace_").replace("NOT CONVERGED", "trace fit NOT CONVERGED")
        t = (f'{fit["key"]}   [{short_folder(fit["folder"])}]   {fit["nsim"]:.0f} sims, n_params {fmt(fit["n_params"], ".0f")}\n'
             f'dAIC_sim {fmt(fit["delta_AIC_sim"], ".1f")}   LL/event {fmt(fit["LL_per_event"], ".3f")}   '
             f'p_KS ON/OFF {fmt(fit["p_KS_ON"], ".2f")}/{fmt(fit["p_KS_OFF"], ".2f")}   '
             f'p_LL ON/OFF {fmt(fit["p_LL_ON"], ".2f")}/{fmt(fit["p_LL_OFF"], ".2f")}\n'
             f'coverage ON/OFF {fmt(fit["coverage_ON"], ".2f")}/{fmt(fit["coverage_OFF"], ".2f")}   '
             f'KS ON/OFF {fmt(fit["KS_ON"], ".3f")}/{fmt(fit["KS_OFF"], ".3f")}   '
             f'trace-fit dAIC {fmt(fit["trace_delta_AIC"], ".1f")}{conv}\n'
             f'ACF coverage raw/ON/reporter {fmt(fit.get("acf_coverage_signal"), ".2f")}/'
             f'{fmt(fit.get("acf_coverage_binary"), ".2f")}/{fmt(fit.get("acf_coverage_reporter"), ".2f")}')
        blocks.append((t, (d, acf)))
    yield from model_pages(blocks, draw_trace_block,
                       f"TRACE FITS. {title}: decoded experiment (points; grey: 95% cell bootstrap) vs "
                       f"simulations (blue: mean, 95% band); row 3: autocorrelation; by delta AIC_sim", nrows=3)


def trace_ranking_page(group, title):
    n = len(group)
    fig, ax = plt.subplots(figsize=(14, max(3.0, 0.32 * n + 1.8)))
    texts = []
    for _, r in group.iterrows():
        texts.append(f'dAIC_sim {fmt(r["delta_AIC_sim"], "8.1f")}   LL/ev {fmt(r["LL_per_event"], "6.3f")}   '
                     f'p_KS {fmt(r["p_KS_ON"], ".2f")}/{fmt(r["p_KS_OFF"], ".2f")}   '
                     f'p_LL {fmt(r["p_LL_ON"], ".2f")}/{fmt(r["p_LL_OFF"], ".2f")}   '
                     f'cov {fmt(r["coverage_ON"], ".2f")}/{fmt(r["coverage_OFF"], ".2f")}   '
                     f'trace dAIC {fmt(r["trace_delta_AIC"], "8.1f")}   k {fmt(r["n_params"], ".0f")}   '
                     f'events {fmt(r["events_ON_exp"], ".0f")}/{fmt(r["events_OFF_exp"], ".0f")}')
    bar_ranking(ax, group["model"], group["delta_AIC_sim"].to_numpy(), texts,
                "delta AIC_sim + 1 (log scale; dotted = 2, dashed = 10)")
    ax.set_title(f"TRACE FITS. {title}: models ranked by AIC_sim (decoded experimental dwells under the pooled "
                 f"simulated reporter counts); pairs are ON/OFF", fontsize=10, loc="left")
    h = fig.get_size_inches()[1]
    fig.text(0.01, 0.15 / h, "Each model decodes the experimental traces itself, so the experimental dwells (events) can "
             "differ between models. p_KS / p_LL >= 1/(1 + simulations).", fontsize=7, color="#444444")
    fig.subplots_adjust(left=0.12, right=0.36, bottom=0.85 / h, top=1 - 0.45 / h)
    return fig


# ------------------------------------------------------------------------------------------------
def with_suffix(out, tag, ext):
    return out.with_name(f"{out.stem}_{tag}{ext}")


def dwell_report(paths, out):
    fits, dists = read_dwell(paths)
    fits = rank(fits)
    pdf_path = with_suffix(out, "dwellfits", ".pdf")
    fits.drop(columns="label").to_csv(with_suffix(out, "dwellfits_model_ranking", ".csv"), index=False)
    with PdfPages(pdf_path) as pdf:
        for _, group in fits.groupby("data", sort=False):
            title = title_of(group)
            for figure in itertools.chain([ranking_page(group, title), distribution_page(group, dists, title)],
                                          summary_pages(group, dists, title), dwell_model_pages(group, dists, title)):
                pdf.savefig(figure)
                plt.close(figure)
    print(f"wrote {pdf_path} and {with_suffix(out, 'dwellfits_model_ranking', '.csv')}")


def trace_report(dirs, out):
    fits, dists = read_trace(dirs)
    fits = fits.sort_values(["folder", "condition", "sample", "joint", "delta_AIC_sim"]).reset_index(drop=True)
    pdf_path = with_suffix(out, "tracefits", ".pdf")
    acfs, acf_rows = {}, []
    for i, fit in fits.iterrows():
        acf = load_acf(fit["_simdir"], fit["key"])
        acfs[(fit["_simdir"], fit["key"])] = acf
        for obs, _ in ACF_OBS:
            fits.loc[i, f"acf_coverage_{obs}"] = acf_coverage(acf, obs)
        if acf is not None:
            acf_rows.append(acf.assign(folder=fit["folder"], key=fit["key"]))
    missing = int(sum(a is None for a in acfs.values()))
    if missing:
        print(f"{missing} of {len(acfs)} keys have no fcs_<key>.csv.gz (run 25_fcs.R): autocorrelation row left empty")
    if acf_rows:
        cols = ["folder", "key", "observable", "sim_source", "lag_min", "exp_G", "exp_G_se", "sim_mean", "sim_q025",
                "sim_q975", "truth_mean"]
        pd.concat(acf_rows, ignore_index=True)[cols].to_csv(with_suffix(out, "tracefits_acf", ".csv"), index=False)
    fits.drop(columns=["_simdir"]).to_csv(with_suffix(out, "tracefits_model_ranking", ".csv"), index=False)
    with PdfPages(pdf_path) as pdf:
        for (folder, dataset), group in fits.groupby(["folder", "dataset"], sort=False):
            title = f"{short_folder(folder)}, {dataset}"
            for figure in itertools.chain([trace_ranking_page(group, title)], trace_model_pages(group, dists, title, acfs)):
                pdf.savefig(figure)
                plt.close(figure)
    print(f"wrote {pdf_path} and {with_suffix(out, 'tracefits_model_ranking', '.csv')}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folders", nargs="+")
    parser.add_argument("--out", default="dwelltime_report.pdf",
                        help="base name: writes <stem>_dwellfits.pdf and/or <stem>_tracefits.pdf (+ ranking CSVs)")
    parser.add_argument("--root", default=os.environ.get("SG_ROOT", "/data/Larsonlab/Nadya/StochasticGene"))
    kind = parser.add_mutually_exclusive_group()
    kind.add_argument("--dwell", action="store_true", help="dwell-time-fit folders only")
    kind.add_argument("--trace", action="store_true", help="trace-fit folders only")
    args = parser.parse_args()
    force = "dwell" if args.dwell else "trace" if args.trace else None
    dwell, trace = classify(args.folders, args.root, force)
    out = Path(args.out)
    if dwell:
        dwell_report(dwell, out)
    if trace:
        trace_report(trace, out)


if __name__ == "__main__":
    main()
