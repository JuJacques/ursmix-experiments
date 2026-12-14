"""Tables and figure of the simulation study, from the summary files written by aggregate.R.

Usage: python make_sim_outputs.py SUMMARY_DIR OUT_DIR
Writes OUT_DIR/tab_sim_ari.tex, tab_sim_select.tex, tab_sim_time.tex and fig_sim_ari.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCEN = ["S1_noCov", "S2_cov", "S3_itemB", "S4_POM", "S5_CUB", "S6_BOS"]
SCEN_SHORT = ["S1", "S2", "S3", "S4", "S5", "S6"]
SCEN_TITLE = ["S1: URS (A)", "S2: URS (A), cov.", "S3: URS (B)",
              "S4: proportional odds", "S5: MLC-CUB", "S6: BOS"]
NS = [200, 500, 1000]
TRUE_VARIANT = {"S1_noCov": "A", "S2_cov": "A", "S3_itemB": "B"}
# (label in the table, method in the files, rule for S2: "cov" = with covariates when the method has
# them, "nocov" = without covariates, S2 only)
ROWS = [("URS A", "URS A", "cov"), ("URS B", "URS B", "cov"),
        ("URS A, no cov.", "URS A", "nocov"),
        ("MLC-CUB", "MLC-CUB", "cov"), ("poLCA", "poLCA", "cov"),
        ("clustord", "clustord (POM)", "cov"), ("mclust", "mclust", "cov"),
        ("ordinalClust", "ordinalClust (BOS)", "cov")]
ORACLE = ("True parameters", "oracle", "cov")
FIG_METHODS = [("URS A", "URS A"), ("URS B", "URS B"), ("MLC-CUB", "MLC-CUB"), ("poLCA", "poLCA"),
               ("clustord", "clustord (POM)"), ("mclust", "mclust"),
               ("ordinalClust", "ordinalClust (BOS)")]
# Okabe-Ito colours; the two variants of the proposed model in blues
COLORS = {"URS A": "#0072B2", "URS B": "#56B4E9", "MLC-CUB": "#E69F00", "poLCA": "#009E73",
          "clustord": "#CC79A7", "mclust": "#7F7F7F", "ordinalClust": "#8C564B"}
MARKERS = {"URS A": "o", "URS B": "s", "MLC-CUB": "^", "poLCA": "D", "clustord": "v",
           "mclust": "P", "ordinalClust": "X"}


def read(summary_dir):
    d = Path(summary_dir)
    ari = pd.read_csv(d / "sim_ari_rows.csv")
    grid = pd.read_csv(d / "sim_grid_rows.csv")
    sel = pd.read_csv(d / "sim_selection_rows.csv")
    for t in (ari, grid, sel):
        t["covariates"] = t["covariates"].astype(str).str.upper() == "TRUE"
    return ari, grid, sel


def cell_rows(ari, scen, n, method, rule):
    """ARI rows of one method in one scenario and sample size, following the covariate rule."""
    d = ari[(ari.scen == scen) & (ari.n == n) & (ari.method == method)]
    if rule == "nocov":
        return d[~d.covariates] if scen == "S2_cov" else d.iloc[0:0]
    if scen == "S2_cov" and d.covariates.any():
        return d[d.covariates]
    return d[~d.covariates]


def fmt3(x):
    s = f"{x:.3f}"
    return s[1:] if s.startswith("0") else s


def ari_summary(ari):
    out = []
    for lab, meth, rule in ROWS + [ORACLE]:
        for scen in SCEN:
            for n in NS:
                d = cell_rows(ari, scen, n, meth, rule)
                if len(d) == 0:
                    continue
                v = d.ARI.dropna()
                out.append(dict(label=lab, scen=scen, n=n, reps=len(d), failures=int(d.ARI.isna().sum()),
                                mean=v.mean() if len(v) else np.nan, sd=v.std() if len(v) > 1 else np.nan))
    return pd.DataFrame(out)


def tab_ari(ari):
    s = ari_summary(ari)
    lines = [r"\begin{tabular}{l" + "c" * len(SCEN) + "}", r"\toprule",
             "Method & " + " & ".join(SCEN_SHORT) + r" \\", r"\midrule"]
    for i, n in enumerate(NS):
        if i:
            lines.append(r"\midrule")
        lines.append(r"\multicolumn{%d}{l}{$n=%d$} \\" % (len(SCEN) + 1, n))
        sn = s[s.n == n]
        best = {}
        for scen in SCEN:
            c = sn[(sn.scen == scen) & (sn.label != ORACLE[0])]
            best[scen] = c["mean"].max() if len(c) else np.nan
        for lab, _, rule in ROWS + [ORACLE]:
            if lab == ORACLE[0]:
                lines.append(r"\addlinespace")
            cells = []
            for scen in SCEN:
                c = sn[(sn.label == lab) & (sn.scen == scen)]
                if len(c) == 0 or np.isnan(c["mean"].iloc[0]):
                    cells.append("--")
                    continue
                r = c.iloc[0]
                txt = f"{fmt3(r['mean'])} ({fmt3(r['sd'])})" if not np.isnan(r["sd"]) else fmt3(r["mean"])
                if lab != ORACLE[0] and abs(r["mean"] - best[scen]) < 5e-4:
                    txt = r"\textbf{" + txt + "}"
                if r["failures"] > 0:
                    txt += r"$^{%d}$" % r["failures"]
                cells.append(txt)
            if rule == "nocov" and all(x == "--" for x in cells):
                continue
            lines.append(lab + " & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def tab_select(sel):
    lines = [r"\begin{tabular}{ll" + "c" * len(SCEN) + "}", r"\toprule",
             "Criterion & Selected & " + " & ".join(SCEN_SHORT) + r" \\", r"\midrule"]
    for i, n in enumerate(NS):
        if i:
            lines.append(r"\midrule")
        lines.append(r"\multicolumn{%d}{l}{$n=%d$} \\" % (len(SCEN) + 2, n))
        for crit in ["BIC", "ICL"]:
            row_k, row_v = [], []
            for scen in SCEN:
                d = sel[(sel.scen == scen) & (sel.n == n) & (sel.criterion == crit)
                        & (sel.covariates == (scen == "S2_cov"))]
                if len(d) == 0:
                    row_k.append("--"); row_v.append("--"); continue
                row_k.append(f"{100 * np.mean(d.K_joint == 3):.0f}")
                row_v.append(f"{100 * np.mean(d.variant_joint == TRUE_VARIANT[scen]):.0f}"
                             if scen in TRUE_VARIANT else "--")
            lines.append(f"{crit} & $K=3$ & " + " & ".join(row_k) + r" \\")
            lines.append(r" & true variant & " + " & ".join(row_v) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def fmt_secs(x):
    if np.isnan(x):
        return "--"
    if x < 10:
        return f"{x:.1f}"
    return f"{x:,.0f}".replace(",", "{,}")


def tab_time(ari, grid):
    lines = [r"\begin{tabular}{l" + "r" * len(NS) + "}", r"\toprule",
             "Method & " + " & ".join(f"$n={n}$" for n in NS) + r" \\", r"\midrule"]
    nocov = ari[~ari.covariates]
    for lab, meth, rule in ROWS:
        if rule == "nocov":
            continue
        vals = [nocov[(nocov.method == meth) & (nocov.n == n)].secs.median() for n in NS]
        lines.append(lab + " & " + " & ".join(fmt_secs(v) for v in vals) + r" \\")
    g = grid[~grid.covariates].groupby(["id", "n"]).secs.sum().reset_index()
    vals = [g[g.n == n].secs.median() for n in NS]
    lines.append(r"\addlinespace")
    lines.append(r"URS A and B, $K=1,\ldots,6$ & " + " & ".join(fmt_secs(v) for v in vals) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines) + "\n"


def fig_ari(ari, path):
    """Mean ARI against n, one panel per scenario; the style is set by the caller."""
    import matplotlib.pyplot as plt
    s = ari_summary(ari)
    fig, axes = plt.subplots(2, 3, figsize=(5.4, 3.9), sharex=True, sharey=True)
    xs = np.arange(len(NS))
    for ax, scen, title in zip(axes.ravel(), SCEN, SCEN_TITLE):
        ss = s[s.scen == scen]
        o = ss[ss.label == ORACLE[0]].set_index("n")["mean"].reindex(NS)
        ax.plot(xs, o.values, color="black", ls="--", lw=1, zorder=1)
        for lab, _ in FIG_METHODS:
            m = ss[ss.label == lab].set_index("n")["mean"].reindex(NS)
            focal = lab in ("URS A", "URS B")
            ax.plot(xs, m.values, color=COLORS[lab], marker=MARKERS[lab], ms=3.5 if focal else 3,
                    lw=1.6 if focal else 0.9, zorder=3 if focal else 2)
        if ss.empty:
            ax.text(0.5, 0.5, "pending", transform=ax.transAxes, ha="center", va="center",
                    color="0.5")
        ax.set_title(title, loc="left")
        ax.set_xticks(xs)
        ax.set_xticklabels([str(n) for n in NS])
        ax.set_xlim(-0.3, len(NS) - 0.7)
        ax.set_ylim(0, 1.0)
    for ax in axes[1]:
        ax.set_xlabel("Sample size $n$")
    for ax in axes[:, 0]:
        ax.set_ylabel("Mean ARI")
    handles = [plt.Line2D([], [], color=COLORS[l], marker=MARKERS[l], lw=1.6 if l.startswith("URS") else 0.9,
                          ms=3.5) for l, _ in FIG_METHODS]
    handles.append(plt.Line2D([], [], color="black", ls="--", lw=1))
    labels = [l for l, _ in FIG_METHODS] + ["True parameters"]
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01),
               handlelength=2.2, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.11, 1, 1), h_pad=0.8, w_pad=0.4)
    fig.savefig(path)
    return fig


def main(summary_dir, out_dir):
    ari, grid, sel = read(summary_dir)
    out = Path(out_dir)
    (out / "tab_sim_ari.tex").write_text(tab_ari(ari))
    (out / "tab_sim_select.tex").write_text(tab_select(sel))
    (out / "tab_sim_time.tex").write_text(tab_time(ari, grid))
    return ari, grid, sel


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
                         "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
    ari, _, _ = main(sys.argv[1], sys.argv[2])
    fig_ari(ari, Path(sys.argv[2]) / "fig_sim_ari.png")
