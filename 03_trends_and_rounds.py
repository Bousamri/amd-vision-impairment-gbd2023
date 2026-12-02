"""Revisions by severity, projection scenarios and the check of the published projection.

Writes, in output/:
  severity_2021.csv               2021 prevalence and YLDs by severity in both rounds (Table S3;
                                  script 04 adds the uncertainty flags)
  age_sex_rates_2023.csv          2023 prevalence by sex and age, and its annual change (Table S10)
  projections_by_scenario.csv     cases in 2030, 2040 and 2050 under each scenario (Table S7)
  published_projection_check.csv  the published projection against WPP 2024 populations (Table S12)
  summary_statistics.json         numbers quoted in the text
"""

import json
import runpy

import numpy as np
import pandas as pd

DATA = "data/"
OUT = "output/"
AMD = "Age-related macular degeneration"
MOD, SEV, BLIND = "Moderate vision loss", "Severe vision loss", "Blindness"
summary = {}

# 2021 prevalence and YLDs by severity, for AMD and for all causes of vision loss, in both rounds


def by_severity(file):
    d = pd.read_csv(DATA + file)
    d["m"] = d.measure_name.str[:4]  # "Prev" or "YLDs"
    return d.pivot_table(
        index=["cause_name", "rei_name"], columns="m", values=["val", "lower", "upper"]
    )


rounds = {
    "GBD2021": by_severity("IHME-GBD_2021_DATA-110219a5-1.csv"),
    "GBD2023": by_severity("IHME-GBD_2023_DATA-7c64da8e-1.csv"),
}
rows = []
for cause in [AMD, "All causes"]:
    for severity in [MOD, SEV, BLIND, "Total"]:
        rec = dict(cause=cause, severity=severity)
        for rnd, t in rounds.items():
            if severity == "Total":
                rec[f"{rnd}_prev"] = sum(
                    t.loc[(cause, s), ("val", "Prev")] for s in (MOD, SEV, BLIND)
                )
                rec[f"{rnd}_yld"] = sum(
                    t.loc[(cause, s), ("val", "YLDs")] for s in (MOD, SEV, BLIND)
                )
                rec[f"{rnd}_prev_lo"] = rec[f"{rnd}_prev_hi"] = np.nan
            else:
                rec[f"{rnd}_prev"] = t.loc[(cause, severity), ("val", "Prev")]
                rec[f"{rnd}_prev_lo"] = t.loc[(cause, severity), ("lower", "Prev")]
                rec[f"{rnd}_prev_hi"] = t.loc[(cause, severity), ("upper", "Prev")]
                rec[f"{rnd}_yld"] = t.loc[(cause, severity), ("val", "YLDs")]
        rec["prev_revision_pct"] = 100 * (rec["GBD2023_prev"] / rec["GBD2021_prev"] - 1)
        rec["yld_revision_pct"] = 100 * (rec["GBD2023_yld"] / rec["GBD2021_yld"] - 1)
        # YLDs per prevalent case
        rec["yld_per_case_21"] = rec["GBD2021_yld"] / rec["GBD2021_prev"]
        rec["yld_per_case_23"] = rec["GBD2023_yld"] / rec["GBD2023_prev"]
        rows.append(rec)
sev_table = pd.DataFrame(rows)
sev_table.to_csv(OUT + "severity_2021.csv", index=False)

s = sev_table.set_index(["cause", "severity"])
summary["severity"] = dict(
    mod21=s.loc[(AMD, MOD), "GBD2021_prev"],
    mod23=s.loc[(AMD, MOD), "GBD2023_prev"],
    sev21=s.loc[(AMD, SEV), "GBD2021_prev"],
    sev23=s.loc[(AMD, SEV), "GBD2023_prev"],
    bl21=s.loc[(AMD, BLIND), "GBD2021_prev"],
    bl23=s.loc[(AMD, BLIND), "GBD2023_prev"],
    mod_rev=s.loc[(AMD, MOD), "prev_revision_pct"],
    sev_rev=s.loc[(AMD, SEV), "prev_revision_pct"],
    bl_rev=s.loc[(AMD, BLIND), "prev_revision_pct"],
    # share of the net reduction in AMD cases that is moderate vision loss
    mod_share_of_revision=100
    * (s.loc[(AMD, MOD), "GBD2023_prev"] - s.loc[(AMD, MOD), "GBD2021_prev"])
    / (s.loc[(AMD, "Total"), "GBD2023_prev"] - s.loc[(AMD, "Total"), "GBD2021_prev"]),
    mod_pct21=100 * s.loc[(AMD, MOD), "GBD2021_prev"] / s.loc[(AMD, "Total"), "GBD2021_prev"],
    mod_pct23=100 * s.loc[(AMD, MOD), "GBD2023_prev"] / s.loc[(AMD, "Total"), "GBD2023_prev"],
    all_total21=s.loc[("All causes", "Total"), "GBD2021_prev"],
    all_total23=s.loc[("All causes", "Total"), "GBD2023_prev"],
    all_total_rev=s.loc[("All causes", "Total"), "prev_revision_pct"],
    all_yld_rev=s.loc[("All causes", "Total"), "yld_revision_pct"],
    all_bl_rev=s.loc[("All causes", BLIND), "prev_revision_pct"],
    all_mod_rev=s.loc[("All causes", MOD), "prev_revision_pct"],
    amd_bl_share21=100
    * s.loc[(AMD, BLIND), "GBD2021_prev"]
    / s.loc[("All causes", BLIND), "GBD2021_prev"],
    amd_bl_share23=100
    * s.loc[(AMD, BLIND), "GBD2023_prev"]
    / s.loc[("All causes", BLIND), "GBD2023_prev"],
    # YLDs per case for moderate vision loss, severe vision loss and blindness
    dw21=[s.loc[(AMD, x), "yld_per_case_21"] for x in (MOD, SEV, BLIND)],
    dw23=[s.loc[(AMD, x), "yld_per_case_23"] for x in (MOD, SEV, BLIND)],
)

# Projection inputs from script 02
projection = runpy.run_path("02_projection.py", run_name="projection")
rate, rlo, rhi, P = projection["rate"], projection["rlo"], projection["rhi"], projection["P"]
pop_gbd, cases, slopes = projection["pop_gbd"], projection["cases"], projection["slopes"]
pub_proj, wpp_tot, out = projection["pub_proj"], projection["wpp_tot"], projection["out"]

# 2023 rates by sex and age, and their annual change over 1990-2023 and 2013-2023
b90, b13 = slopes(1990, 2023), slopes(2013, 2023)
pd.DataFrame(
    {
        "rate_2023": rate[2023],
        "rate_2023_lo": rlo[2023],
        "rate_2023_hi": rhi[2023],
        "annual_change_1990_2023": 100 * (np.exp(b90) - 1),
        "annual_change_2013_2023": 100 * (np.exp(b13) - 1),
    }
).rename_axis(["sex", "age_group_start"]).round(4).to_csv(OUT + "age_sex_rates_2023.csv")


def projected(rates, year, sex):
    """Projected cases in a year, for one sex or both, from rates per 100 000."""
    by_sex = (rates / 1e5 * P[year]).groupby(level=0).sum()
    return float(by_sex.sum() if sex == "Both sexes" else by_sex[sex])


# Scenarios: 2023 rates (ref) with the lower and upper limits of their 95% UIs (lo, hi); rates
# continuing their 1990-2023 or 2013-2023 trends; and rates held at their 2019 value or their
# 2019-2023 mean
mean_2019_2023 = rate[[2019, 2020, 2021, 2022, 2023]].mean(axis=1)
scen_rows = []
for y in [2030, 2040, 2050]:
    for sex in ["Female", "Male", "Both sexes"]:
        scen_rows.append(
            dict(
                year=y,
                sex=sex,
                ref=projected(rate[2023], y, sex),
                lo=projected(rlo[2023], y, sex),
                hi=projected(rhi[2023], y, sex),
                trend90=projected(rate[2023] * np.exp(b90 * (y - 2023)), y, sex),
                trend13=projected(rate[2023] * np.exp(b13 * (y - 2023)), y, sex),
                anchor2019=projected(rate[2019], y, sex),
                anchor1923=projected(mean_2019_2023, y, sex),
            )
        )
scenarios = pd.DataFrame(scen_rows)
scenarios.to_csv(OUT + "projections_by_scenario.csv", index=False)
both = scenarios[scenarios.sex == "Both sexes"].set_index("year")
c23 = cases(rate[2023], pop_gbd[2023])
c50 = both.loc[2050, "ref"]
summary["projection"] = both.round(3).to_dict("index")
summary["proj_2050_pct_increase"] = 100 * (c50 / c23 - 1)

# Split of the 2023-2050 increase into population growth and population aging. The growth effect
# is the change expected if the world population grew without any change in its age structure,
# averaged over 2023 and 2050 as the base year; aging is the rest.
world_2023, world_2050 = wpp_tot.loc[2023].sum(), wpp_tot.loc[2050].sum()
growth = 0.5 * ((world_2050 / world_2023 - 1) * c23 + (1 - world_2023 / world_2050) * c50)
summary["decomp_2023_2050"] = dict(
    total=c50 - c23,
    growth=growth,
    aging=c50 - c23 - growth,
    growth_pct=100 * growth / (c50 - c23),
    aging_pct=100 * (1 - growth / (c50 - c23)),
)

# The published GBD 2021-based projection: the world population implied by its counts and rates
# (count / rate), its all-age rate, and its rates applied to WPP 2024 populations
implied_pop = pub_proj.m_n * 1e6 / (pub_proj.m_rate / 1e5) + pub_proj.f_n * 1e6 / (
    pub_proj.f_rate / 1e5
)
pub = pd.DataFrame(
    {
        "published_M": pub_proj.total / 1e6,
        "implied_pop_B": implied_pop / 1e9,
        "implied_allage_rate": pub_proj.total / implied_pop * 1e5,
    }
)
pub["wpp_pop_B"] = (wpp_tot.sum(axis=1) / 1e9).reindex(pub.index)
pub["rate_consistent_M"] = (
    pub_proj.m_rate / 1e5 * wpp_tot.popM.reindex(pub.index)
    + pub_proj.f_rate / 1e5 * wpp_tot.popF.reindex(pub.index)
) / 1e6
pub["updated_ref_M"] = (out.New_constant_rates / 1e6).reindex(pub.index)
pub["rate_consistent_vs_ref_pct"] = 100 * (pub.rate_consistent_M / pub.updated_ref_M - 1)
pub.round(4).to_csv(OUT + "published_projection_check.csv")
summary["published"] = pub.loc[[2021, 2022, 2023, 2030, 2040, 2050]].round(3).to_dict("index")
summary["published_rate_growth_2023_2050"] = 100 * (
    pub.loc[2050, "implied_allage_rate"] / pub.loc[2023, "implied_allage_rate"] - 1
)

# All-age rate of the updated projection, with WPP 2024 world populations in both years
summary["ref_crude_2023"] = float(c23 / world_2023 * 1e5)
summary["ref_crude_2050"] = float(c50 / world_2050 * 1e5)
summary["ref_crude_growth"] = 100 * (summary["ref_crude_2050"] / summary["ref_crude_2023"] - 1)

with open(OUT + "summary_statistics.json", "w") as f:
    json.dump(summary, f, indent=1, default=float)
