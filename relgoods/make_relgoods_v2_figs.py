"""Figures of the relational goods application, from the CSV files written by relgoods_v2_export.R.

fig_profiles: expected rating of each item in each cluster, and uncertainty tau_k with 95% CI.
fig_membership: average predicted membership probabilities by age, for women and men.
fig_marginal: observed and fitted distribution of each item (appendix).
fig_pairs: observed minus fitted Kendall's tau-b of each pair of items, BVR bootstrap p-values.
The style (font sizes, frame) is set by the caller.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ITEMS = ["WalkOut", "Parents", "MeetRelatives", "Association", "RelFriends", "RelNeighbours",
         "NeedHelp", "Environment", "Safety", "EndofMonth"]


def fig_profiles(d, path, width=5.4):
    import matplotlib.pyplot as plt
    d = Path(d)
    prof = pd.read_csv(d / "profiles.csv")
    cl = pd.read_csv(d / "clusters.csv").set_index("cluster").sort_index()
    K = len(cl)
    M = prof.pivot(index="cluster", columns="item_name", values="expected")[ITEMS].sort_index().values
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(width, 1.0 + 0.36 * K + 1.0), sharey=True,
                                 gridspec_kw={"wspace": 0.05, "width_ratios": [4.2, 1.2]})
    im = a1.imshow(M, cmap="viridis", vmin=1, vmax=10, aspect="auto")
    for i in range(K):
        for j in range(len(ITEMS)):
            a1.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center", fontsize=7,
                    color="white" if M[i, j] < 6.5 else "black")
    a1.set_xticks(range(len(ITEMS)))
    a1.set_xticklabels(ITEMS, rotation=40, ha="right")
    a1.set_yticks(range(K))
    a1.set_yticklabels([f"Cluster {k} ({cl.loc[k, 'proportion'] * 100:.0f}%)" for k in cl.index])
    a1.tick_params(length=0)
    for s in a1.spines.values():
        s.set_visible(False)
    a1.set_title("Expected rating (1 to 10)", loc="left")
    tau = cl["tau"].values
    se = cl["tau_se"].values
    ref = cl["reference"].astype(str).str.upper().eq("TRUE").values
    ys = np.arange(K)
    nr = ~ref
    a2.hlines(ys[nr], tau[nr] - 1.96 * se[nr], tau[nr] + 1.96 * se[nr], color="#9AA3AD", lw=1.2)
    a2.plot(tau[nr], ys[nr], "o", ms=4.5, color="#0072B2")
    a2.plot(tau[ref], ys[ref], "o", ms=4.5, mfc="white", mec="#0072B2")
    a2.axvline(0, color="#9AA3AD", lw=0.8, ls="--")
    lo = np.nanmin(np.r_[tau - 1.96 * np.nan_to_num(se), 0]); hi = np.nanmax(np.r_[tau + 1.96 * np.nan_to_num(se), 0])
    pad = 0.15 * (hi - lo + 1e-9)
    a2.set_xlim(lo - pad, hi + pad)
    a2.set_title(r"Uncertainty $\tau_k$", loc="left")
    a2.tick_params(axis="y", length=0)
    a2.set_ylim(K - 0.5, -0.5)
    cb = fig.colorbar(im, ax=[a1, a2], orientation="horizontal", fraction=0.05, pad=0.32, aspect=45, shrink=0.8)
    cb.set_label("Expected rating")
    cb.set_ticks([1, 4, 7, 10])
    fig.savefig(path)
    return fig


def fig_membership(d, path, width=5.4):
    import matplotlib.pyplot as plt
    m = pd.read_csv(Path(d) / "membership_age_gender.csv")
    cl = pd.read_csv(Path(d) / "clusters.csv").set_index("cluster").sort_index()
    K = len(cl)
    ncol = min(K, 4)
    nrow = int(np.ceil(K / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(width, 1.9 * nrow + 0.5), sharex=True, sharey=True,
                             squeeze=False)
    ymax = min(1.0, m.prob.max() * 1.1)
    for k, ax in zip(cl.index, axes.ravel()):
        for w, ls, lab in [(1, "-", "Women"), (0, "--", "Men")]:
            s = m[(m.cluster == k) & (m.woman == w)]
            ax.plot(s.age, s.prob, ls=ls, color="#0072B2", lw=1.3, label=lab)
        ax.set_title(f"Cluster {k}", loc="left")
        ax.set_ylim(0, ymax)
        ax.set_xticks([20, 40, 60, 80])
    for ax in axes.ravel()[K:]:
        ax.axis("off")
    for ax in axes[-1]:
        ax.set_xlabel("Age (years)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Probability")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handlelength=2.2)
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=0.6, h_pad=0.8)
    fig.savefig(path)
    return fig


def fig_marginal(d, path, width=5.4):
    import matplotlib.pyplot as plt
    mf = pd.read_csv(Path(d) / "marginal_fit.csv")
    fig, axes = plt.subplots(2, 5, figsize=(width, 2.9), sharex=True, sharey=True)
    for it, ax in zip(ITEMS, axes.ravel()):
        s = mf[mf["item"] == it]
        tot = s.observed.sum()
        ax.bar(s.rating, s.observed / tot, color="#C9D3DD", width=0.8, label="Observed")
        ax.plot(s.rating, s.fitted / tot, "o", ms=2.8, color="#0072B2", label="Fitted")
        ax.set_title(it, loc="left")
        ax.set_xticks([1, 5, 10])
    for ax in axes[1]:
        ax.set_xlabel("Rating")
    for ax in axes[:, 0]:
        ax.set_ylabel("Proportion")
    axes[0, 0].legend(loc="upper left", handlelength=1.2, borderaxespad=0.1)
    fig.tight_layout(w_pad=0.3, h_pad=0.6)
    fig.savefig(path)
    return fig


def fig_pairs(d, path, width=5.0):
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    pf = pd.read_csv(Path(d) / "pair_fit.csv")
    J = len(ITEMS)
    D = np.full((J, J), np.nan)
    P = np.full((J, J), np.nan)
    for _, r in pf.iterrows():
        D[r.l - 1, r.j - 1] = r.tau_obs - r.tau_fit
        if "p_boot" in pf:
            P[r.l - 1, r.j - 1] = r.p_boot
    all_sig = bool(np.all(P[~np.isnan(P)] < 0.05)) if np.any(~np.isnan(P)) else False
    lim = np.nanmax(np.abs(D))
    fig, ax = plt.subplots(figsize=(width, width * 0.92))
    im = ax.imshow(D, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim))
    for i in range(J):
        for j in range(i):
            star = "*" if (not all_sig and not np.isnan(P[i, j]) and P[i, j] < 0.05) else ""
            v = 0.0 if abs(D[i, j]) < 0.005 else D[i, j]
            ax.text(j, i, f"{v:.2f}{star}".replace("0.", ".").replace("-.", "−."),
                    ha="center", va="center", fontsize=7.5,
                    color="white" if abs(D[i, j]) > 0.6 * lim else "black")
    ax.set_xticks(range(J - 1))
    ax.set_xticklabels(ITEMS[:-1], rotation=40, ha="right")
    ax.set_yticks(range(1, J))
    ax.set_yticklabels(ITEMS[1:])
    ax.set_xlim(-0.5, J - 1.5)
    ax.set_ylim(J - 0.5, 0.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label(r"Observed $-$ fitted Kendall's $\tau_b$")
    fig.savefig(path)
    return fig


# ---- tables ---------------------------------------------------------------------------------------
COLS = [("A", "nocov"), ("A", "sel"), ("B", "nocov"), ("B", "sel")]


def _fmt(x):
    return "--" if pd.isna(x) else f"{x:,.1f}".replace(",", "{,}")


def tab_bic(crit_csv, path):
    c = pd.read_csv(crit_csv)
    c = c[c.covset.isin(["nocov", "sel"])]
    Ks = sorted(c.K.unique())
    lines = [r"\begin{tabular}{rcccc}", r"\toprule",
             r" & \multicolumn{2}{c}{Variant A} & \multicolumn{2}{c}{Variant B} \\",
             r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}",
             r"$K$ & no covariates & covariates & no covariates & covariates \\", r"\midrule"]
    for crit in ["BIC", "ICL"]:
        lines.append(r"\multicolumn{5}{l}{" + crit + r"} \\")
        tab = {col: c[(c.variant == col[0]) & (c.covset == col[1])].set_index("K")[crit] for col in COLS}
        colmin = {col: tab[col].min() for col in COLS}
        allmin = min(colmin.values())
        for K in Ks:
            cells = []
            for col in COLS:
                v = tab[col].get(K, np.nan)
                s = _fmt(v)
                if not pd.isna(v) and v == colmin[col]:
                    s = r"\textbf{" + s + "}"
                if not pd.isna(v) and v == allmin:
                    s = r"\underline{" + s + "}"
                cells.append(s)
            lines.append(f"{K} & " + " & ".join(cells) + r" \\")
        if crit == "BIC":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(path).write_text("\n".join(lines) + "\n")


COV_LABEL = {"(Intercept)": "Intercept", "woman": "Woman", "age10": "Age (decades, centred at 40)",
             "smoker": "Smoker", "walkalone": "Usually walks alone", "sport2": "Individual sport",
             "sport3": "Team sport"}


def tab_effects(d, path):
    e = pd.read_csv(Path(d) / "effects.csv")
    e = e[e.part == "membership"]
    cl = sorted(e.cluster.unique())
    ref = pd.read_csv(Path(d) / "clusters.csv").query("reference == True").cluster.iloc[0]
    lines = [r"\begin{tabular}{l" + "r" * len(cl) + "}", r"\toprule",
             " & " + " & ".join(f"Cluster {k} vs {ref}" for k in cl) + r" \\", r"\midrule"]
    for cv in e.covariate.unique():
        cells = []
        for k in cl:
            r = e[(e.covariate == cv) & (e.cluster == k)].iloc[0]
            cells.append(f"{r.estimate:.2f} ({r.se:.2f})".replace("-", "$-$"))
        lines.append(COV_LABEL.get(cv, cv) + " & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(path).write_text("\n".join(lines) + "\n")


PART = {"membership": "membership", "uncertainty": "uncertainty"}
UNIT_LABEL = {"woman": "gender", "age": "age", "family": "family size", "child12": "child under 12",
              "educ": "education", "marital": "marital status", "resid": "residence", "smoker": "smoking",
              "walkalone": "walking alone", "job": "occupation", "sport": "sport", "pets": "pets"}


def tab_select(csv, path):
    s = pd.read_csv(csv)
    lines = [r"\begin{tabular}{rllr}", r"\toprule", r"Step & Covariate removed & from & BIC \\", r"\midrule"]
    for _, r in s.iterrows():
        if r.step == 0:
            lines.append(r"0 & \multicolumn{2}{l}{all 12 covariates} & " + _fmt(r.BIC) + r" \\")
        else:
            lines.append(f"{int(r.step)} & {UNIT_LABEL.get(r.removed, r.removed)} & {PART[r.part]} & {_fmt(r.BIC)}" + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(path).write_text("\n".join(lines) + "\n")


def tab_mlccub(csv, path):
    m = pd.read_csv(csv)
    lines = [r"\begin{tabular}{lrrrrr}", r"\toprule",
             r"Model & $K$ & $\nu$ & log-likelihood & BIC & ARI \\", r"\midrule"]
    for _, r in m.iterrows():
        ari = "--" if pd.isna(r.ARI_mlccub) else f"{r.ARI_mlccub:.2f}"
        model = r.model.replace("URS, variant ", "URS ")
        lines.append(f"{model} & {int(r.K)} & {int(r.npar)} & {_fmt(r.loglik)} & {_fmt(r.BIC)} & {ari}" + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    Path(path).write_text("\n".join(lines).replace("$-$", "-").replace("-4", "$-$4") + "\n")
