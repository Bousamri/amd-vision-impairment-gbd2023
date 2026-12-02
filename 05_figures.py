"""Figures of the article and its supplement.

Writes, in output/figures/:
  Figure1.png   revision of the global estimates between GBD 2021 and GBD 2023
  Figure2.png   revision of the 2021 estimates by GBD region
  Figure3.png   GBD 2023 estimates for 1990-2023 and projections to 2050
  FigureS1.png  burden in 1990-2023 and decomposition of the change in cases
  FigureS2.png  revision of 2021 DALYs by cause of vision loss
  FigureS3.png  check of the published GBD 2021-based projection

Run after scripts 01 to 04, whose outputs it reads.
"""

import json
import runpy

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

DATA = "data/"
RES = "output/"
FIG = "output/figures/"
plt.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "font.size": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
    }
)
DARK, GREY, RED = "#333333", "#8C8C8C", "#B2182B"
FEMALE, MALE = "#C44E52", "#4C72B0"
GBD21, GBD23 = "#4C72B0", "#C44E52"  # colors of the two GBD rounds
SAVE = dict(dpi=300, bbox_inches="tight", pad_inches=0.12)


def panel(ax, letter, x=-0.12, y=1.04):
    """Bold panel letter at the top left of an axis."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")


reg = pd.read_csv(DATA + "IHME-GBD_2023_DATA-67c190e0-1.csv")
with open(RES + "descriptive_statistics.json") as f:
    decomp = json.load(f)["decomp_1990_2023"]
projection = runpy.run_path("02_projection.py", run_name="projection")
out, pub_proj, wpp_tot = projection["out"], projection["pub_proj"], projection["wpp_tot"]


def series(loc, sex, measure, age_name, metric):
    x = reg[
        (reg.location_name == loc)
        & (reg.sex_name == sex)
        & (reg.measure_name == measure)
        & (reg.age_name == age_name)
        & (reg.metric_name == metric)
    ]
    return x.sort_values("year")


# Supplementary Fig. S1: cases (a) and age-standardized prevalence (b) by sex, 1990-2023, and
# the decomposition of the change in cases (c)
fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.0), gridspec_kw={"width_ratios": [1, 1, 1.2]})
for sex, col, lab in [
    ("Both", DARK, "Both sexes"),
    ("Female", FEMALE, "Female"),
    ("Male", MALE, "Male"),
]:
    s = series("Global", sex, "Prevalence", "All ages", "Number")
    ax[0].fill_between(s.year, s.lower / 1e6, s.upper / 1e6, color=col, alpha=0.13, lw=0)
    ax[0].plot(s.year, s.val / 1e6, color=col, lw=1.6, label=lab)
    s = series("Global", sex, "Prevalence", "Age-standardized", "Rate")
    ax[1].fill_between(s.year, s.lower, s.upper, color=col, alpha=0.13, lw=0)
    ax[1].plot(s.year, s.val, color=col, lw=1.6)
ax[0].set_ylabel("Prevalent cases (millions)")
ax[1].set_ylabel("Age-standardized prevalence\n(per 100 000)")
ax[0].set_ylim(0, 8)
ax[1].set_ylim(0, 110)
for a in ax[:2]:
    a.set_xlim(1990, 2023)
    a.set_xticks([1990, 2000, 2010, 2020])
ax[0].legend(loc="upper left", fontsize=7.5)
effects = [
    ("Population growth", decomp["N"] / 1e6, "#6BAED6"),
    ("Population aging", decomp["s"] / 1e6, "#2171B5"),
    ("Age- and sex-specific\nprevalence", decomp["r"] / 1e6, "#FB6A4A"),
    ("Net change", decomp["total"] / 1e6, DARK),
]
yy = np.arange(len(effects))[::-1]
ax[2].barh(yy, [v for _, v, _ in effects], color=[c for _, _, c in effects], height=0.6)
ax[2].axvline(0, color="black", lw=0.8)
for y, (lab, v, _) in zip(yy, effects):
    ax[2].text(
        max(v, 0) + 0.1, y, f"{v:+.2f}".replace("-", "–"), va="center", ha="left", fontsize=7.5
    )
ax[2].set_yticks(yy, [lab for lab, _, _ in effects], fontsize=7.5)
ax[2].set_xlim(-0.8, 4.6)
ax[2].set_xlabel("Change in cases, 1990–2023\n(millions)")
panel(ax[0], "a", x=-0.3)
panel(ax[1], "b", x=-0.33)
panel(ax[2], "c", x=-0.55)
fig.tight_layout(w_pad=1.2)
fig.savefig(FIG + "FigureS1.png", **SAVE)
plt.close(fig)

# Fig. 1: global cases in both rounds (a), 2021 cases by severity (b), and the revision of 2021
# prevalence rates by age and sex (c)
glob = pd.read_pickle(RES + "gbd2021_gbd2023_global.pkl")
sev = pd.read_csv(RES + "severity_2021.csv")
by_age = pd.read_csv(RES + "age_revision_2021.csv")
ROUNDS = [("GBD2021", GBD21, "GBD 2021"), ("GBD2023", GBD23, "GBD 2023")]
fig = plt.figure(figsize=(7.4, 6.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], hspace=0.45, wspace=0.42)
ax_cases = fig.add_subplot(gs[0, :])
for rnd, col, lab in ROUNDS:
    x = glob[
        (glob["round"] == rnd)
        & (glob.cause_name == "Age-related macular degeneration")
        & (glob.key == "Prev_n_Number")
    ].sort_values("year")
    ax_cases.fill_between(x.year, x.lower / 1e6, x.upper / 1e6, color=col, alpha=0.15, lw=0)
    ax_cases.plot(x.year, x.val / 1e6, color=col, lw=1.8, label=lab)
ax_cases.set_xlim(1990, 2023)
ax_cases.set_ylim(0, 10.5)
ax_cases.set_ylabel("People with vision impairment\ndue to AMD (millions)")
ax_cases.legend(loc="upper left", fontsize=7.5)
panel(ax_cases, "a", x=-0.09)

ax_sev = fig.add_subplot(gs[1, 0])
amd_sev = sev[(sev.cause == "Age-related macular degeneration") & (sev.severity != "Total")]
xx = np.arange(3)
wd = 0.38
for j, (rnd, col, lab) in enumerate(ROUNDS):
    v = amd_sev[f"{rnd}_prev"].values / 1e6
    lo = amd_sev[f"{rnd}_prev_lo"].values / 1e6
    hi = amd_sev[f"{rnd}_prev_hi"].values / 1e6
    ax_sev.bar(xx + (j - 0.5) * wd, v, width=wd, color=col, label=lab)
    ax_sev.errorbar(
        xx + (j - 0.5) * wd,
        v,
        yerr=[v - lo, hi - v],
        fmt="none",
        ecolor="#444444",
        elinewidth=0.7,
        capsize=2,
    )
ax_sev.set_xticks(xx, ["Moderate", "Severe", "Blindness"])
ax_sev.set_ylabel("Prevalent cases in 2021 (millions)")
ax_sev.legend(loc="upper right", fontsize=7.5)
panel(ax_sev, "b", x=-0.25)

# Filled markers: outside both rounds' 95% UIs; open markers: within at least one
ax_age = fig.add_subplot(gs[1, 1])
ages = sorted(by_age.a0.unique())
xa = np.arange(len(ages))
for sex, col, mk in [("Female", FEMALE, "o"), ("Male", MALE, "s")]:
    g = by_age[by_age.sex_name == sex].set_index("a0").loc[ages]
    ax_age.plot(xa, g.revision_pct, color=col, lw=1.3, label=sex)
    filled = g.outside_both.values.astype(bool)
    ax_age.scatter(xa[filled], g.revision_pct.values[filled], color=col, marker=mk, s=18, zorder=3)
    ax_age.scatter(
        xa[~filled],
        g.revision_pct.values[~filled],
        facecolors="white",
        edgecolors=col,
        marker=mk,
        s=18,
        zorder=3,
    )
ax_age.axhline(0, color="black", lw=0.8)
ax_age.set_xticks(
    xa,
    [f"{a}–{a + 4}" if a < 95 else "≥95" for a in ages],
    rotation=45,
    ha="right",
    fontsize=6.8,
)
ax_age.set_ylabel("Revision of 2021 prevalence rate,\nGBD 2023 vs GBD 2021 (%)")
ax_age.set_xlabel("Age group (years)")
ax_age.legend(loc="lower right", fontsize=7.2)
panel(ax_age, "c", x=-0.28)
fig.savefig(FIG + "Figure1.png", **SAVE)
plt.close(fig)

# Fig. 2: revision of 2021 cases (a) and age-standardized prevalence (b) by GBD region
regions = pd.read_csv(RES + "regional_revision_2021.csv", index_col=0)
fig = plt.figure(figsize=(7.4, 3.7))
gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.06)
ax_change = fig.add_subplot(gs[0, 0])
ax_asr = fig.add_subplot(gs[0, 1], sharey=ax_change)
yy = np.arange(len(regions))
ax_change.barh(yy, regions.change / 1e3, color="#7F7F7F", height=0.7)
ax_change.axvline(0, color="black", lw=0.8)
ax_change.set_yticks(yy, regions.index, fontsize=6.8)
ax_change.invert_yaxis()
ax_change.set_xlabel("Change in prevalent cases in 2021,\nGBD 2023 minus GBD 2021 (thousands)")
panel(ax_change, "a", x=-0.62)
cols = ["#8C2D04" if o in (True, "True") else "#FDAE6B" for o in regions.outside_both]
ax_asr.barh(yy, regions.asr_revision_pct, color=cols, height=0.7)
ax_asr.axvline(0, color="black", lw=0.8)
ax_asr.tick_params(axis="y", labelleft=False)
ax_asr.set_xlabel("Revision of age-standardized prevalence\nin 2021, GBD 2023 vs GBD 2021 (%)")
handles = [
    Patch(facecolor="#8C2D04", label="Outside both rounds’ 95% UIs"),
    Patch(facecolor="#FDAE6B", label="Within at least one 95% UI"),
]
ax_asr.set_xlim(-105, 72)
ax_asr.legend(handles=handles, loc="lower left", fontsize=6.3)
panel(ax_asr, "b", x=-0.06)
fig.savefig(FIG + "Figure2.png", **SAVE)
plt.close(fig)

# Fig. 3: GBD 2023 estimates, the updated projections and the published projection
h = series("Global", "Both", "Prevalence", "All ages", "Number")
fig, ax = plt.subplots(figsize=(7.2, 3.8))
ax.fill_between(
    h.year,
    h.lower / 1e6,
    h.upper / 1e6,
    color=RED,
    alpha=0.18,
    lw=0,
    label="GBD 2023 95% uncertainty interval",
)
ax.plot(h.year, h.val / 1e6, color=RED, lw=1.8, label="GBD 2023 estimates")
# the bounds start from the 2023 count implied by the lower and upper 2023 rates
lo_b, hi_b = out.New_constant_lo.copy(), out.New_constant_hi.copy()
cases, pop_gbd = projection["cases"], projection["pop_gbd"]
lo_b.loc[2023] = cases(projection["rlo"][2023], pop_gbd[2023])
hi_b.loc[2023] = cases(projection["rhi"][2023], pop_gbd[2023])
yrs = np.arange(2023, 2051)
ax.fill_between(
    yrs,
    lo_b.loc[yrs] / 1e6,
    hi_b.loc[yrs] / 1e6,
    facecolor="none",
    edgecolor="#9E9E9E",
    hatch="////",
    lw=0.0,
    label="Conditional projection bounds (not a prediction interval)",
)
ax.plot(
    yrs,
    out.New_constant_rates.loc[yrs] / 1e6,
    color=RED,
    lw=1.8,
    ls="--",
    label="Demographic projection (2023 rates held constant)",
)
ax.plot(
    yrs,
    out.New_trend_1990_2023.loc[yrs] / 1e6,
    color=RED,
    lw=1.2,
    ls=":",
    label="Trend projection (1990–2023 trends continued)",
)
py = np.arange(2021, 2051)
ax.plot(
    py,
    out.published_projection.loc[py] / 1e6,
    color=GREY,
    lw=1.4,
    ls="-.",
    label="Previously published projection (GBD 2021)",
)
ax.annotate(
    "+31% in one year\n(2021 to 2022)",
    xy=(2021.6, 9.4),
    xytext=(2008.5, 13.2),
    fontsize=7.2,
    color="#555555",
    arrowprops=dict(arrowstyle="->", color="#777777", lw=0.8),
)
for name, dy in [
    ("New_constant_rates", 0.35),
    ("New_trend_1990_2023", -0.35),
    ("published_projection", 0),
]:
    ax.text(
        2050.7,
        out.loc[2050, name] / 1e6 + dy,
        f"{out.loc[2050, name] / 1e6:.1f}",
        va="center",
        fontsize=7.5,
    )
ax.axvline(2023.5, color="#BDBDBD", lw=0.8)
ax.set_xlim(1990, 2053)
ax.set_ylim(0, 23)
ax.set_xticks([1990, 2000, 2010, 2020, 2030, 2040, 2050])
ax.set_ylabel("People with vision impairment\ndue to AMD (millions)")
handles, labels = ax.get_legend_handles_labels()
order = [1, 0, 3, 2, 4, 5]
ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left", fontsize=7.0)
fig.tight_layout()
fig.savefig(FIG + "Figure3.png", **SAVE)
plt.close(fig)

# Supplementary Fig. S2: 2021 DALYs from vision loss by cause in both rounds (a), and their
# revision (b)
causes = [
    ("Near vision loss", "Near vision loss", "#BBBBBB"),
    ("Refraction disorders", "Refraction disorders", "#56B4E9"),
    ("Cataract", "Cataract", "#E69F00"),
    ("Other vision loss", "Other vision loss", "#009E73"),
    ("Glaucoma", "Glaucoma", "#0072B2"),
    ("Age-related macular degeneration", "AMD", "#CC79A7"),
]
dalys = (
    glob[(glob.year == 2021) & (glob.key == "DALY_n_Number")].pivot_table(
        index="cause_name", columns="round", values="val"
    )
    / 1e6
)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 4.0), gridspec_kw={"width_ratios": [1, 1.3]})
for j, rnd in enumerate(["GBD2021", "GBD2023"]):
    bottom = 0
    for cause, lab, col in causes:
        ax[0].bar(
            j,
            dalys.loc[cause, rnd],
            bottom=bottom,
            color=col,
            width=0.6,
            edgecolor="white",
            lw=0.5,
            label=lab if j == 0 else None,
        )
        bottom += dalys.loc[cause, rnd]
    ax[0].text(j, bottom + 0.4, f"{bottom:.1f}", ha="center", va="bottom", fontsize=8.5)
ax[0].set_xticks([0, 1], ["GBD 2021", "GBD 2023"])
ax[0].set_ylabel("DALYs from vision loss in 2021 (millions)")
ax[0].set_ylim(0, 33)
handles, labels = ax[0].get_legend_handles_labels()
ax[0].legend(
    handles,
    labels,
    fontsize=7.3,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.12),
    ncol=2,
    handlelength=1.2,
    columnspacing=1.0,
)
# Distance vision loss: all vision loss ("Blindness and vision loss") minus near vision loss
total = dalys.loc["Blindness and vision loss"]
distance = total - dalys.loc["Near vision loss"]
revisions = [
    ("All causes", 100 * (total["GBD2023"] / total["GBD2021"] - 1), "#555555"),
    ("Distance vision loss", 100 * (distance["GBD2023"] / distance["GBD2021"] - 1), "#555555"),
] + [
    (lab, 100 * (dalys.loc[c, "GBD2023"] / dalys.loc[c, "GBD2021"] - 1), col)
    for c, lab, col in causes
]
revisions = revisions[::-1]
yy = np.arange(len(revisions))
ax[1].barh(yy, [v for _, v, _ in revisions], color=[c for _, _, c in revisions], height=0.62)
ax[1].axvline(0, color="black", lw=0.8)
for i, (lab, v, _) in enumerate(revisions):
    ax[1].text(
        v + (1.5 if v >= 0 else -1.5),
        i,
        f"{v:+.1f}%".replace("-", "–"),
        va="center",
        ha="left" if v >= 0 else "right",
        fontsize=8,
    )
ax[1].set_yticks(yy, [lab for lab, _, _ in revisions])
ax[1].set_xlim(-90, 65)
ax[1].set_xlabel("Revision of 2021 DALYs,\nGBD 2023 vs GBD 2021 (%)")
panel(ax[0], "a", x=-0.28, y=1.03)
panel(ax[1], "b", x=-0.45, y=1.03)
fig.tight_layout()
fig.savefig(FIG + "FigureS2.png", **SAVE)
plt.close(fig)

# Supplementary Fig. S3: world population implied by the published counts and rates (a), and the
# published projection beside its rates applied to WPP 2024 populations (b)
implied = (
    pub_proj.m_n * 1e6 / (pub_proj.m_rate / 1e5) + pub_proj.f_n * 1e6 / (pub_proj.f_rate / 1e5)
) / 1e9
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
ax[0].plot(
    implied.index,
    implied.values,
    color=DARK,
    lw=1.6,
    ls="--",
    label="Implied by published\ncounts and rates",
)
ax[0].plot(
    wpp_tot.loc[2021:2050].index,
    wpp_tot.loc[2021:2050].sum(axis=1) / 1e9,
    color="#009E73",
    lw=1.6,
    label="WPP 2024",
)
ax[0].set_ylabel("World population (billions)")
ax[0].set_ylim(0, 17)
ax[0].set_xlim(2021, 2050)
ax[0].legend(loc="lower right", fontsize=7.5)
years = np.arange(2021, 2051)
ax[1].plot(
    years,
    out.published_projection.loc[years] / 1e6,
    color=DARK,
    lw=1.6,
    ls="--",
    label="Published projection",
)
ax[1].plot(
    years,
    out.published_rates_wpp.loc[years] / 1e6,
    color=DARK,
    lw=1.2,
    ls=":",
    label="Published rates × WPP 2024 population",
)
ax[1].plot(
    np.arange(2021, 2024),
    out.GBD2023_estimate.loc[np.arange(2021, 2024)] / 1e6,
    color=GBD23,
    lw=2.2,
    label="GBD 2023 estimates (2021–2023)",
)
ax[1].plot(
    np.arange(2023, 2051),
    out.New_constant_rates.loc[np.arange(2023, 2051)] / 1e6,
    color=GBD23,
    lw=1.4,
    ls="--",
    label="Updated reference projection (2024–2050)",
)
ax[1].set_ylabel("People with vision impairment\ndue to AMD (millions)")
ax[1].set_ylim(0, 23)
ax[1].set_xlim(2021, 2050)
ax[1].legend(loc="lower right", fontsize=6.8)
for a, letter in zip(ax, ["a", "b"]):
    a.text(-0.2, 1.03, letter, transform=a.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(w_pad=1.5)
fig.savefig(FIG + "FigureS3.png", **SAVE)
plt.close(fig)
