"""Sensitivity analyses, back-tests and checks of the projections.

1. Rolling back-tests: projections made from five past years (forecast origins) compared with the
   GBD 2023 estimates for the years that followed (Table S11).
2. Cross-round test: GBD 2021 rates applied to GBD 2023 populations (Table S11).
3. Check of the published GBD 2021-based projection: the population implied by its counts and
   rates and by their uncertainty bounds, and log-linear fits to its rates and counts (Table S13).
4. United Nations population scenarios: the WPP 2024 low and high variants, the prediction
   intervals of the WPP 2024 probabilistic projections, and the constant-mortality scenario
   (Table S8).
5. The published implied population against WPP 2024 populations.
6. The oldest age group (95 years and older).
7. GBD 2023 against WPP 2024 populations in 2023, and projections on WPP 2024 populations without
   anchoring them to GBD (Table S8).
8. Country-specific projection (Tables S8 and S9).

Runs script 02 to reuse its inputs. Writes to output/revision/: the tables for the supplement
(table_*.csv), supporting detail, and revision_summary.json with the numbers quoted in the text.

Inputs beyond those of scripts 01-05:
  data/IHME-GBD_2023_DATA-3d1451a9-1.csv  GBD Results Tool export: AMD prevalence (number and
                                          rate) for the 204 countries and territories, males and
                                          females, 5-year age groups 45-49 to 95+, 2023
  data/gbd_super_region.csv               GBD super-region of each country or territory
  data/gbd_iso3.csv                       ISO 3166-1 code of each country or territory, to match
                                          WPP 2024 country populations
  data/wpp2024_world_scenarios.csv        extract of WPP 2024 world populations for the
                                          probabilistic projections and the constant-mortality
                                          scenario
"""

import json
import math
import os
import runpy

import numpy as np
import pandas as pd
import pycountry
import pyreadr

DATA = "data/"
OUT = "output/revision/"
os.makedirs(OUT, exist_ok=True)
METHODS = ["constant", "trend_long", "trend_recent"]
summary = {}

projection = runpy.run_path("02_projection.py", run_name="projection")
rate, rlo, rhi, num = projection["rate"], projection["rlo"], projection["rhi"], projection["num"]
pop_gbd, wpp_tot, P = projection["pop_gbd"], projection["wpp_tot"], projection["P"]
cases, slopes, pub_proj = projection["cases"], projection["slopes"], projection["pub_proj"]
observed = num.sum()  # GBD 2023 global cases by year (GBD estimates no cases below 45)


def five_year(df, value_cols):
    """Sum single-year ages into 5-year groups from 45 to 95+."""
    df = df.copy()
    df["a0"] = np.minimum((df.age // 5) * 5, 95)
    return df[df.a0 >= 45].groupby(["year", "a0"])[value_cols].sum()


def midyear(wide):
    """WPP 2024 values refer to 31 December; mid-year is the mean of consecutive years."""
    return (wide + wide.shift(1, axis=1)) / 2


# 1. Rolling back-tests. From each origin year, project to every later year up to 2023 on the
# GBD 2023 populations of those years, with rates held at the origin value (constant), continuing
# their trend since 1990 (trend_long), or continuing their trend over the previous 10 years
# (trend_recent).
rows = []
for origin in [2000, 2005, 2010, 2013, 2018]:
    b_long, b_recent = slopes(1990, origin), slopes(origin - 10, origin)
    for target in range(origin + 1, 2024):
        h = target - origin
        rows.append(
            dict(
                origin=origin,
                target=target,
                horizon=h,
                observed=observed[target],
                constant=cases(rate[origin], pop_gbd[target]),
                trend_long=cases(rate[origin] * np.exp(b_long * h), pop_gbd[target]),
                trend_recent=cases(rate[origin] * np.exp(b_recent * h), pop_gbd[target]),
            )
        )
bt = pd.DataFrame(rows)
for m in METHODS:
    bt[m + "_err_pct"] = 100 * (bt[m] / bt.observed - 1)
bt.to_csv(OUT + "backtest_all.csv", index=False)
bt["band"] = pd.cut(bt.horizon, [0, 5, 10, 15, 23], labels=["1-5", "6-10", "11-15", "16-23"])
# forecasts 5 and 10 years ahead, and every forecast for 2023
selected = pd.concat([bt[bt.horizon.isin([5, 10])], bt[bt.target == 2023]])
selected = selected.drop_duplicates(["origin", "target"]).sort_values(["origin", "target"])
long_horizon = bt[bt.horizon >= 16]
summary["backtest_16_23_constant"] = dict(
    n=int(len(long_horizon)),
    mean_error=float(long_horizon.constant_err_pct.mean()),
    mape=float(long_horizon.constant_err_pct.abs().mean()),
    max_abs=float(long_horizon.constant_err_pct.abs().max()),
    n_overestimates=int((long_horizon.constant_err_pct > 0).sum()),
)
summary["backtest"] = dict(
    overall_mape={m: float(bt[m + "_err_pct"].abs().mean()) for m in METHODS},
    max_abs={m: float(bt[m + "_err_pct"].abs().max()) for m in METHODS},
    origin2013_to2023={
        m: float(bt[(bt.origin == 2013) & (bt.target == 2023)][m].iloc[0])
        for m in METHODS + ["observed"]
    },
)

# 2. Cross-round test: GBD 2021 rates for 2021, applied to the GBD 2023 populations of 2021 and 2023
gbd21_age = pd.read_csv(DATA + "IHME-GBD_2021_DATA-31a816dc-1.csv")
gbd21_age = gbd21_age[gbd21_age.metric_name == "Rate"].copy()
gbd21_age["a0"] = gbd21_age.age_name.str.extract(r"^(\d+)").astype(int)
rates21 = gbd21_age.set_index(["sex_name", "a0"]).val.reindex(rate.index)
pred23 = cases(rates21, pop_gbd[2023])
pred21 = cases(rates21, pop_gbd[2021])
summary["cross_round"] = dict(
    gbd2021_rates_on_2021_population=float(pred21),
    gbd2023_estimate_2021=float(observed[2021]),
    error_pct_2021=float(100 * (pred21 / observed[2021] - 1)),
    gbd2021_rates_constant_to_2023=float(pred23),
    gbd2023_estimate_2023=float(observed[2023]),
    error_pct=float(100 * (pred23 / observed[2023] - 1)),
    published_projection_2023=float(pub_proj.loc[2023, "total"]),
    published_error_pct=float(100 * (pub_proj.loc[2023, "total"] / observed[2023] - 1)),
    published_rates_x_wpp_2023=float(pub_proj.loc[2023, "rates_wpp"]),
    published_rates_x_wpp_error_pct=float(
        100 * (pub_proj.loc[2023, "rates_wpp"] / observed[2023] - 1)
    ),
)

# 3. Check of the published projection. Population implied by a count and a rate = count / rate.
d21 = pd.read_csv(DATA + "IHME-GBD_2021_DATA-48f5d8d4-1.csv")
d21 = d21[
    (d21.cause_name == "Age-related macular degeneration")
    & (d21.measure_name == "Prevalence")
    & (d21.age_name == "All ages")
    & (d21.year == 2021)
]
# GBD 2021 world population in 2021, from the all-age count and rate
gbd21_pop2021 = (
    d21[d21.metric_name == "Number"].val.iloc[0] / d21[d21.metric_name == "Rate"].val.iloc[0] * 1e5
)
check = pd.DataFrame(index=pub_proj.index)
check["males_count_M"], check["females_count_M"] = pub_proj.m_n, pub_proj.f_n
check["total_count_M"] = pub_proj.m_n + pub_proj.f_n
check["males_rate"], check["females_rate"] = pub_proj.m_rate, pub_proj.f_rate
check["implied_males_B"] = pub_proj.m_n * 1e6 / (pub_proj.m_rate / 1e5) / 1e9
check["implied_females_B"] = pub_proj.f_n * 1e6 / (pub_proj.f_rate / 1e5) / 1e9
check["implied_total_B"] = check.implied_males_B + check.implied_females_B
check["implied_total_change_pct"] = 100 * check.implied_total_B.pct_change()
check["implied_allage_rate"] = check.total_count_M * 1e6 / (check.implied_total_B * 1e9) * 1e5
check["wpp_males_B"] = wpp_tot.popM.reindex(check.index) / 1e9
check["wpp_females_B"] = wpp_tot.popF.reindex(check.index) / 1e9
check["rates_x_wpp_males_M"] = pub_proj.m_rate / 1e5 * wpp_tot.popM.reindex(check.index) / 1e6
check["rates_x_wpp_females_M"] = pub_proj.f_rate / 1e5 * wpp_tot.popF.reindex(check.index) / 1e6
check["rates_x_wpp_total_M"] = check.rates_x_wpp_males_M + check.rates_x_wpp_females_M
# the same implied populations from the lower bounds (lo) and from the upper bounds (hi)
for s, sex in (("m", "males"), ("f", "females")):
    for b in ("lo", "hi"):
        check[f"implied_{sex}_{b}_B"] = (
            pub_proj[f"{s}_n_{b}"] * 1e6 / (pub_proj[f"{s}_rate_{b}"] / 1e5) / 1e9
        )
check["implied_total_lo_B"] = check.implied_males_lo_B + check.implied_females_lo_B
check["implied_total_hi_B"] = check.implied_males_hi_B + check.implied_females_hi_B
check.round(4).to_csv(OUT + "published_projection_verification.csv")
forecast = check.loc[2022:2050]
bound_dev = pd.concat(
    [
        (forecast[f"implied_{sex}_{b}_B"] / forecast[f"implied_{sex}_B"] - 1).abs()
        for sex in ("males", "females")
        for b in ("lo", "hi")
    ],
    axis=1,
)

YEARS = np.arange(2022, 2051)


def loglinear(col):
    """Slope of log(value) on year over 2022-2050, and the largest absolute residual."""
    y = np.log(pub_proj.loc[2022:2050, col].values)
    coef = np.polyfit(YEARS, y, 1)
    return coef[0], np.abs(y - np.polyval(coef, YEARS)).max()


rate_fit = {sex: loglinear(col) for sex, col in (("males", "m_rate"), ("females", "f_rate"))}
count_fit = {sex: loglinear(col) for sex, col in (("males", "m_n"), ("females", "f_n"))}
summary["published_check"] = dict(
    gbd2021_world_population_2021_B=float(gbd21_pop2021 / 1e9),
    implied_2021_B=float(check.loc[2021, "implied_total_B"]),
    implied_2022_B=float(check.loc[2022, "implied_total_B"]),
    implied_jump_2021_2022_pct=float(check.loc[2022, "implied_total_change_pct"]),
    implied_change_after_2022_pct_per_year=[
        float(check.implied_total_change_pct.loc[2023:].min()),
        float(check.implied_total_change_pct.loc[2023:].max()),
    ],
    implied_2050_B=float(check.loc[2050, "implied_total_B"]),
    implied_males_2021_2022_B=[
        float(check.loc[2021, "implied_males_B"]),
        float(check.loc[2022, "implied_males_B"]),
    ],
    implied_females_2021_2022_B=[
        float(check.loc[2021, "implied_females_B"]),
        float(check.loc[2022, "implied_females_B"]),
    ],
    bounds_max_abs_diff_pct_2022_2050=float(100 * bound_dev.max().max()),
    n_sex_years_2022_2050=int(2 * len(forecast)),
    count_jump_2021_2022_pct=float(
        100 * (check.loc[2022, "total_count_M"] / check.loc[2021, "total_count_M"] - 1)
    ),
    rate_jump_2021_2022_pct=dict(
        males=float(100 * (pub_proj.loc[2022, "m_rate"] / pub_proj.loc[2021, "m_rate"] - 1)),
        females=float(100 * (pub_proj.loc[2022, "f_rate"] / pub_proj.loc[2021, "f_rate"] - 1)),
    ),
    rate_growth_2022_2050_pct_per_year={
        sex: float(100 * (math.exp(slope) - 1)) for sex, (slope, _) in rate_fit.items()
    },
    rate_loglinear_max_abs_residual={sex: float(res) for sex, (_, res) in rate_fit.items()},
    count_loglinear_max_abs_residual={sex: float(res) for sex, (_, res) in count_fit.items()},
)

# 4. United Nations population variants: the reference projection with the WPP 2024 low and high
# variants, and the split of the 2023-2050 increase into growth and aging (as in script 03)
est = pyreadr.read_r(DATA + "popAge1dt.rda")["popAge1dt"]
prj = pyreadr.read_r(DATA + "popprojAge1dt.rda")["popprojAge1dt"]
prj["year"] = prj.year.astype(int)
world_est = est[(est.country_code == 900) & (est.year >= 2015)]
world_prj = prj[(prj.country_code == 900) & (prj.year <= 2050)]
VARIANTS = {
    "medium": ("popM", "popF"),
    "low": ("popM_low", "popF_low"),
    "high": ("popM_high", "popF_high"),
}
c23 = cases(rate[2023], pop_gbd[2023])
var_rows, var_wpp = [], {}
for name, (cm, cf) in VARIANTS.items():
    w = pd.concat(
        [
            world_est[["year", "age", "popM", "popF"]],
            world_prj[["year", "age", cm, cf]].rename(columns={cm: "popM", cf: "popF"}),
        ]
    )
    world = midyear(w.groupby("year")[["popM", "popF"]].sum().T * 1000).T
    groups = five_year(w, ["popM", "popF"]) * 1000
    groups = groups.rename(columns={"popM": "Male", "popF": "Female"}).stack().rename("pop")
    groups = groups.reset_index()
    groups.columns = ["year", "a0", "sex_name", "pop"]
    wide = groups.pivot_table(index=["sex_name", "a0"], columns="year", values="pop")
    wide = midyear(wide).reindex(rate.index)
    var_wpp[name] = wide
    pop_var = {y: pop_gbd[2023] * wide[y] / wide[2023] for y in (2030, 2040, 2050)}
    c50 = cases(rate[2023], pop_var[2050])
    n1, n2 = world.loc[2023].sum(), world.loc[2050].sum()
    growth = 0.5 * ((n2 / n1 - 1) * c23 + (1 - n1 / n2) * c50)
    var_rows.append(
        dict(
            variant=name,
            cases_2030=cases(rate[2023], pop_var[2030]),
            cases_2040=cases(rate[2023], pop_var[2040]),
            cases_2050=c50,
            world_pop_2050_B=n2 / 1e9,
            pop45plus_2050_B=wide[2050].sum() / 1e9,
            growth_share_pct=100 * growth / (c50 - c23),
            aging_share_pct=100 * (1 - growth / (c50 - c23)),
        )
    )
variants = pd.DataFrame(var_rows)
variants.round(4).to_csv(OUT + "un_variants.csv", index=False)
summary["un_variants"] = variants.round(4).to_dict("records")

# The prediction intervals of the WPP 2024 probabilistic projections and the constant-mortality
# scenario (mortality kept at its 2024 level). The extract gives world populations by sex and 5-year
# age group from 45 years, and all-age totals, for 2030, 2040 and 2050. Each scenario multiplies the
# reference population of every age-sex group by the ratio of the scenario population to the median
# of the probabilistic projections (equal to the medium variant). The lower or upper limits of all
# groups are applied together, which slightly widens the range for the total.
un = pd.read_csv(DATA + "wpp2024_world_scenarios.csv")
un_age = un[un.age_group != "Total"].copy()
un_age["a0"] = un_age.age_group.str.extract(r"^(\d+)").astype(int).clip(upper=95)
un_age = un_age.groupby(["variant", "year", "sex", "a0"]).pop_thousands.sum()
un_total = un[un.age_group == "Total"].groupby(["variant", "year"]).pop_thousands.sum()
SCENARIOS = {
    "Lower 95 PI": "WPP 2024 95% prediction interval, lower limit",
    "Upper 95 PI": "WPP 2024 95% prediction interval, upper limit",
    "Lower 80 PI": "WPP 2024 80% prediction interval, lower limit",
    "Upper 80 PI": "WPP 2024 80% prediction interval, upper limit",
    "Constant mortality": "WPP 2024 constant-mortality scenario",
}
world_2023, world_2050 = wpp_tot.loc[2023].sum(), wpp_tot.loc[2050].sum()
ref_2050 = cases(rate[2023], P[2050])
scen_rows = []
for code, label in SCENARIOS.items():
    rec = dict(scenario=label)
    for y in (2030, 2040, 2050):
        ratio = un_age.loc[(code, y)] / un_age.loc[("Median PI", y)]
        ratio = ratio.rename_axis(["sex_name", "a0"]).reindex(rate.index)
        rec[f"cases_{y}"] = cases(rate[2023], P[y] * ratio)
    world = world_2050 * un_total.loc[(code, 2050)] / un_total.loc[("Median PI", 2050)]
    c50_s = rec["cases_2050"]
    growth = 0.5 * ((world / world_2023 - 1) * c23 + (1 - world_2023 / world) * c50_s)
    rec["world_pop_2050_B"] = world / 1e9
    rec["vs_reference_2050_pct"] = 100 * (c50_s / ref_2050 - 1)
    rec["aging_share_pct"] = 100 * (1 - growth / (c50_s - c23))
    scen_rows.append(rec)
un_scenarios = pd.DataFrame(scen_rows).set_index("scenario")
un_scenarios.round(4).to_csv(OUT + "un_scenarios.csv")
summary["un_scenarios"] = un_scenarios.round(4).reset_index().to_dict("records")

# 5. Published implied population against WPP 2024 (total, and aged 45 and older)
wpp45 = var_wpp["medium"].groupby(level="sex_name").sum()
wpp_world = wpp_tot.popM + wpp_tot.popF
summary["published_check"]["implied_vs_wpp_total_pct"] = {
    str(y): dict(
        males=float(100 * (check.loc[y, "implied_males_B"] / check.loc[y, "wpp_males_B"] - 1)),
        females=float(
            100 * (check.loc[y, "implied_females_B"] / check.loc[y, "wpp_females_B"] - 1)
        ),
    )
    for y in (2022, 2050)
}
summary["published_check"]["growth_2022_2050"] = dict(
    implied_males=float(check.loc[2050, "implied_males_B"] / check.loc[2022, "implied_males_B"]),
    implied_females=float(
        check.loc[2050, "implied_females_B"] / check.loc[2022, "implied_females_B"]
    ),
    implied_total=float(check.loc[2050, "implied_total_B"] / check.loc[2022, "implied_total_B"]),
    wpp45_males=float(wpp45.loc["Male", 2050] / wpp45.loc["Male", 2022]),
    wpp45_females=float(wpp45.loc["Female", 2050] / wpp45.loc["Female", 2022]),
    wpp_total=float(wpp_world.loc[2050] / wpp_world.loc[2022]),
)
ratio = pd.DataFrame(
    {
        "males": check.loc[2022:2050, "implied_males_B"] * 1e9 / wpp45.loc["Male", 2022:2050],
        "females": check.loc[2022:2050, "implied_females_B"] * 1e9 / wpp45.loc["Female", 2022:2050],
    }
)
summary["published_check"]["implied_to_wpp45_ratio_range"] = {
    c: [float(ratio[c].min()), float(ratio[c].max())] for c in ratio
}

# 6. The oldest age group: its share of 2050 cases, its growth, and how much higher prevalence at
# ages 100+ would add. GBD's oldest group is 95+, so one rate applies to ages 95-99 and 100+. The
# sensitivity analysis gives the 100+ part of the group the 95+ rate multiplied once more by the
# ratio of the 95+ to the 90-94 rate.
c50_by_group = rate[2023] / 1e5 * P[2050]
share95 = c50_by_group.xs(95, level="a0").sum() / c50_by_group.sum()
w95 = pd.concat(
    [world_est[["year", "age", "popM", "popF"]], world_prj[["year", "age", "popM", "popF"]]]
)
w95 = w95[w95.age >= 95].copy()
w95["grp"] = np.where(w95.age >= 100, "100+", "95-99")
g95 = w95.groupby(["year", "grp"])[["popM", "popF"]].sum()
share100 = {}
for y in (2023, 2050):
    for sex, col in (("Male", "popM"), ("Female", "popF")):
        p100 = (g95.loc[(y, "100+"), col] + g95.loc[(y - 1, "100+"), col]) / 2
        p95 = p100 + (g95.loc[(y, "95-99"), col] + g95.loc[(y - 1, "95-99"), col]) / 2
        share100[(y, sex)] = p100 / p95
extra = 0.0
for sex in ("Male", "Female"):
    r95, r90 = rate.loc[(sex, 95), 2023], rate.loc[(sex, 90), 2023]
    extra += (r95 * (r95 / r90) - r95) / 1e5 * P.loc[(sex, 95), 2050] * share100[(2050, sex)]
summary["age95"] = dict(
    share_of_2050_cases_pct=float(100 * share95),
    pop95_growth_2023_2050=float(
        P[2050].xs(95, level="a0").sum() / pop_gbd[2023].xs(95, level="a0").sum()
    ),
    pop45_growth_2023_2050=float(P[2050].sum() / pop_gbd[2023].sum()),
    share_100plus_within_95plus={f"{y}_{s}": float(v) for (y, s), v in share100.items()},
    sensitivity_extra_cases_2050=float(extra),
    sensitivity_extra_pct_of_2050=float(100 * extra / cases(rate[2023], P[2050])),
)

# 7. GBD 2023 against WPP 2024 populations aged 45 and older in 2023, and projections on WPP 2024
# populations without anchoring them to GBD
wpp_medium = var_wpp["medium"]
align = pd.DataFrame({"gbd_2023": pop_gbd[2023], "wpp_2023": wpp_medium[2023]})
by_sex = align.groupby(level="sex_name").sum()
by_sex.loc["Both"] = by_sex.sum()
by_sex["diff_pct"] = 100 * (by_sex.gbd_2023 / by_sex.wpp_2023 - 1)
c23_wpp, c50_wpp = cases(rate[2023], wpp_medium[2023]), cases(rate[2023], wpp_medium[2050])
c50 = cases(rate[2023], P[2050])
n1, n2 = wpp_tot.loc[2023].sum(), wpp_tot.loc[2050].sum()
growth_anchored = 0.5 * ((n2 / n1 - 1) * c23 + (1 - n1 / n2) * c50)
growth_wpp = 0.5 * ((n2 / n1 - 1) * c23_wpp + (1 - n1 / n2) * c50_wpp)
summary["alignment"] = dict(
    pop45plus_2023=by_sex.assign(gbd_2023=by_sex.gbd_2023 / 1e9, wpp_2023=by_sex.wpp_2023 / 1e9)
    .round(4)
    .reset_index()
    .to_dict("records"),
    anchored=dict(
        c2023=c23,
        c2050=c50,
        pct_increase=100 * (c50 / c23 - 1),
        growth_share=100 * growth_anchored / (c50 - c23),
    ),
    wpp_only=dict(
        c2023=c23_wpp,
        c2050=c50_wpp,
        pct_increase=100 * (c50_wpp / c23_wpp - 1),
        growth_share=100 * growth_wpp / (c50_wpp - c23_wpp),
    ),
    anchoring_effect_pct=dict(
        y2023=float(100 * (c23 / c23_wpp - 1)), y2050=float(100 * (c50 / c50_wpp - 1))
    ),
    pop_diff_by_age_pct={
        int(a0): float(100 * (g.gbd_2023.sum() / g.wpp_2023.sum() - 1))
        for a0, g in align.groupby(level="a0")
    },
)

# 8. Country-specific projection: each country's 2023 rates by sex and age group, applied to its
# GBD 2023 population carried forward with the growth of its WPP 2024 population. Groups with no
# WPP 2024 population in 2023 are held at their 2023 size.
cty = pd.read_csv(DATA + "IHME-GBD_2023_DATA-3d1451a9-1.csv")
cty = cty[
    (cty.measure_name == "Prevalence")
    & (cty.cause_name == "Age-related macular degeneration")
    & (cty.year == 2023)
    & cty.sex_name.isin(["Male", "Female"])
].copy()
cty["a0"] = cty.age_name.str.extract(r"^(\d+)").astype(int)
cty = (
    cty[cty.a0 >= 45]
    .pivot_table(
        index=["location_id", "location_name", "sex_name", "a0"],
        columns="metric_name",
        values="val",
    )
    .reset_index()
)
cty = cty.rename(columns={"Number": "count", "Rate": "rate"})
assert len(cty) == 204 * 2 * 11, len(cty)
cty["super_region_name"] = cty.location_name.map(
    pd.read_csv(DATA + "gbd_super_region.csv", index_col=0).super_region_name
)
iso3 = pd.read_csv(DATA + "gbd_iso3.csv", index_col=0).iso3
cty["m49"] = cty.location_name.map(iso3).map(
    lambda code: int(pycountry.countries.get(alpha_3=code).numeric)
)
assert cty.m49.notna().all() and cty.super_region_name.notna().all()
cty["pop_gbd"] = np.where(cty.rate > 0, cty["count"] / cty.rate * 1e5, 0.0)
codes = cty.m49.unique()
cols = ["country_code", "year", "age", "popM", "popF"]
cty_wpp = pd.concat(
    [
        est.loc[est.country_code.isin(codes) & (est.year >= 2022), cols],
        prj.loc[prj.country_code.isin(codes) & (prj.year <= 2050), cols],
    ]
)
cty_wpp["a0"] = np.minimum((cty_wpp.age // 5) * 5, 95)
cty_wpp = cty_wpp[cty_wpp.a0 >= 45].groupby(["country_code", "a0", "year"])[["popM", "popF"]].sum()
cty_wpp = cty_wpp.rename(columns={"popM": "Male", "popF": "Female"}).stack().rename("pop")
cty_wpp = cty_wpp.reset_index()
cty_wpp.columns = ["m49", "a0", "year", "sex_name", "pop"]
cty_wpp = cty_wpp.pivot_table(index=["m49", "sex_name", "a0"], columns="year", values="pop")
cty_wpp = midyear(cty_wpp)
cty = cty.set_index(["m49", "sex_name", "a0"])
for y in (2030, 2040, 2050):
    growth_ratio = (cty_wpp[y] / cty_wpp[2023]).reindex(cty.index)
    growth_ratio = growth_ratio.where(
        np.isfinite(growth_ratio) & (cty_wpp[2023].reindex(cty.index) > 0), 1.0
    )
    cty[f"pop_{y}"] = cty.pop_gbd * growth_ratio
    cty[f"cases_{y}"] = cty.rate / 1e5 * cty[f"pop_{y}"]
cty["cases_2023"] = cty["count"]
cty_total = cty[["cases_2023", "cases_2030", "cases_2040", "cases_2050"]].sum()
by_region = cty.groupby("super_region_name")[["cases_2023", "cases_2050"]].sum()
by_region["pct_increase"] = 100 * (by_region.cases_2050 / by_region.cases_2023 - 1)
by_region["share_2023"] = 100 * by_region.cases_2023 / by_region.cases_2023.sum()
by_region["share_2050"] = 100 * by_region.cases_2050 / by_region.cases_2050.sum()
cty.reset_index().to_csv(OUT + "country_level_projection_detail.csv", index=False)
ref = {y: cases(rate[2023], P[y]) for y in (2030, 2040, 2050)}
summary["country_level"] = dict(
    sum_countries_2023=float(cty_total.cases_2023),
    global_2023=float(c23),
    country_2030=float(cty_total.cases_2030),
    country_2040=float(cty_total.cases_2040),
    country_2050=float(cty_total.cases_2050),
    global_ref_2030=ref[2030],
    global_ref_2040=ref[2040],
    global_ref_2050=ref[2050],
    country_pct_increase=float(100 * (cty_total.cases_2050 / cty_total.cases_2023 - 1)),
    global_pct_increase=float(100 * (ref[2050] / c23 - 1)),
    country_vs_global_2050_pct=float(100 * (cty_total.cases_2050 / ref[2050] - 1)),
    by_super_region=by_region.round(3).reset_index().to_dict("records"),
)

# Tables for the supplement
# Table S8: sensitivity of the projection (cases in millions)
variants = variants.set_index("variant")
wpp_only = {y: cases(rate[2023], wpp_medium[y]) for y in (2023, 2030, 2040, 2050)}
sens = [
    dict(
        analysis="Reference",
        c2023=c23,
        c2030=ref[2030],
        c2040=ref[2040],
        c2050=ref[2050],
        aging_pct=float(variants.loc["medium", "aging_share_pct"]),
        world_pop_2050_B=float(variants.loc["medium", "world_pop_2050_B"]),
    )
]
for name in ("low", "high"):
    v = variants.loc[name]
    sens.append(
        dict(
            analysis=f"WPP 2024 {name} variant",
            c2023=c23,
            c2030=v.cases_2030,
            c2040=v.cases_2040,
            c2050=v.cases_2050,
            aging_pct=v.aging_share_pct,
            world_pop_2050_B=v.world_pop_2050_B,
        )
    )
for label in (
    "WPP 2024 95% prediction interval, lower limit",
    "WPP 2024 95% prediction interval, upper limit",
    "WPP 2024 constant-mortality scenario",
):
    v = un_scenarios.loc[label]
    sens.append(
        dict(
            analysis=label,
            c2023=c23,
            c2030=v.cases_2030,
            c2040=v.cases_2040,
            c2050=v.cases_2050,
            aging_pct=v.aging_share_pct,
            world_pop_2050_B=v.world_pop_2050_B,
        )
    )
sens.append(
    dict(
        analysis="WPP 2024 populations without anchoring",
        c2023=wpp_only[2023],
        c2030=wpp_only[2030],
        c2040=wpp_only[2040],
        c2050=wpp_only[2050],
        aging_pct=100 - 100 * growth_wpp / (c50_wpp - c23_wpp),
        world_pop_2050_B=float(n2 / 1e9),
    )
)
sens.append(
    dict(
        analysis="Country-specific rates and populations",
        c2023=float(cty_total.cases_2023),
        c2030=float(cty_total.cases_2030),
        c2040=float(cty_total.cases_2040),
        c2050=float(cty_total.cases_2050),
        aging_pct=np.nan,
        world_pop_2050_B=float(n2 / 1e9),
    )
)
sens = pd.DataFrame(sens)
sens["increase_pct"] = 100 * (sens.c2050 / sens.c2023 - 1)
for c in ("c2023", "c2030", "c2040", "c2050"):
    sens[c] = sens[c] / 1e6
sens.round(4).to_csv(OUT + "table_sensitivity.csv", index=False)

# Table S9: country-specific projection by super-region (cases in thousands)
country_table = by_region[
    ["cases_2023", "cases_2050", "pct_increase", "share_2023", "share_2050"]
].copy()
country_table.loc["All countries and territories"] = [
    cty_total.cases_2023,
    cty_total.cases_2050,
    100 * (cty_total.cases_2050 / cty_total.cases_2023 - 1),
    100.0,
    100.0,
]
country_table.loc["Reference projection (global rates)"] = [
    c23,
    ref[2050],
    100 * (ref[2050] / c23 - 1),
    np.nan,
    np.nan,
]
country_table[["cases_2023", "cases_2050"]] = country_table[["cases_2023", "cases_2050"]] / 1e3
country_table.round(4).to_csv(OUT + "table_country_projection.csv")

# Table S11: selected back-tests (observed cases in millions) and errors by forecast horizon
backtest_table = selected[
    [
        "origin",
        "target",
        "horizon",
        "observed",
        "constant_err_pct",
        "trend_long_err_pct",
        "trend_recent_err_pct",
    ]
].copy()
backtest_table["observed"] = backtest_table.observed / 1e6
backtest_table.round(4).to_csv(OUT + "table_backtests_selected.csv", index=False)
horizon_rows = []
for label, d in list(bt.groupby("band", observed=True)) + [("All", bt)]:
    rec = dict(horizon=str(label), n=len(d))
    for m in METHODS:
        e = d[m + "_err_pct"]
        rec[m + "_mean_error"] = e.mean()
        rec[m + "_mape"] = e.abs().mean()
        rec[m + "_max_abs"] = e.abs().max()
    horizon_rows.append(rec)
pd.DataFrame(horizon_rows).round(4).to_csv(OUT + "table_backtests_by_horizon.csv", index=False)

# Table S13: published projection by sex, with the implied populations
by_sex_table = check[
    [
        "males_count_M",
        "females_count_M",
        "males_rate",
        "females_rate",
        "implied_males_B",
        "implied_females_B",
        "implied_total_B",
        "implied_total_change_pct",
    ]
].copy()
by_sex_table["implied_total_lo_B"] = check.implied_total_lo_B
by_sex_table["implied_total_hi_B"] = check.implied_total_hi_B
by_sex_table["wpp_total_B"] = check.wpp_males_B + check.wpp_females_B
by_sex_table.round(4).to_csv(OUT + "table_published_projection_by_sex.csv")

with open(OUT + "revision_summary.json", "w") as f:
    json.dump(summary, f, indent=1, default=float)
