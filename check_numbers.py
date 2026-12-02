"""Compare the rerun with the numbers printed in the article and its supplement.

Run after scripts 01-06. Prints each number as printed and as recomputed, and how many match.
"""

import json
import runpy

import pandas as pd

OUT = "output/"


def load(file):
    with open(OUT + file) as f:
        return json.load(f)


desc = load("descriptive_statistics.json")
summary = load("summary_statistics.json")
revisions = load("revision_statistics.json")
checks = load("revision/revision_summary.json")
t1 = pd.read_csv(OUT + "prevalence_by_location.csv").set_index("location")
sev = pd.read_csv(OUT + "severity_2021.csv").set_index(["cause", "severity"])
reg = pd.read_csv(OUT + "regional_revision_2021.csv", index_col=0)
age = pd.read_csv(OUT + "age_revision_2021.csv")
pub = pd.read_csv(OUT + "published_projection_check.csv", index_col=0)
rates = pd.read_csv(OUT + "age_sex_rates_2023.csv")
causes = pd.read_csv(OUT + "causes_2021.csv")
flags_all = pd.read_csv(OUT + "global_revision_flags_all_years.csv").set_index("measure")
t_sens = pd.read_csv(OUT + "revision/table_sensitivity.csv").set_index("analysis")
t_cty = pd.read_csv(OUT + "revision/table_country_projection.csv", index_col=0)
bands = pd.read_csv(OUT + "revision/table_backtests_by_horizon.csv").set_index("horizon")
backtests = pd.read_csv(OUT + "revision/backtest_all.csv")
det = pd.read_csv(OUT + "revision/country_level_projection_detail.csv")
pbs = pd.read_csv(OUT + "revision/table_published_projection_by_sex.csv", index_col=0)
pub_proj = runpy.run_path("02_projection.py", run_name="projection")["pub_proj"]

rows = []


def chk(label, printed, value, fmt=""):
    got = fmt.format(value) if fmt else value
    rows.append((label, printed, got, "ok" if got == printed else "CHECK"))


amd = "Age-related macular degeneration"
mod = "Moderate vision loss"

# Burden in 2023 (Results 3.1 and abstract)
g = t1.loc["Global"]
chk("Cases 2023, millions", "6.31", g.n2023 / 1e6, "{:.2f}")
chk("Cases 2023 UI", "5.30–7.47", f"{g.n2023_lo/1e6:.2f}–{g.n2023_hi/1e6:.2f}")
chk(
    "Cases 1990, millions (UI)",
    "2.69 (2.24–3.22)",
    f"{g.n1990/1e6:.2f} ({g.n1990_lo/1e6:.2f}–{g.n1990_hi/1e6:.2f})",
)
chk(
    "Change in cases 1990–2023, % (UI)",
    "134.7 (121.6–147.9)",
    f"{g.count_change_pct:.1f} ({g.count_change_lo:.1f}–{g.count_change_hi:.1f})",
)
chk(
    "ASPR 2023 (UI)",
    "69.7 (58.5–82.9)",
    f"{g.asr2023:.1f} ({g.asr2023_lo:.1f}–{g.asr2023_hi:.1f})",
)
chk(
    "Change in ASPR, % (UI)",
    "-8.6 (-13.7 to -3.9)",
    f"{g.asr_change_pct:.1f} ({g.asr_change_lo:.1f} to {g.asr_change_hi:.1f})",
)
dec = desc["decomp_1990_2023"]
chk(
    "Decomposition: net, aging, growth, prevalence (millions)",
    "3.62, 2.25, 1.77, -0.40",
    f"{dec['total']/1e6:.2f}, {dec['s']/1e6:.2f}, {dec['N']/1e6:.2f}, {dec['r']/1e6:.2f}",
)

# Revisions (Results 3.2)
f = {r["year"]: r for r in revisions["global_flags"] if r["measure"] == "Prevalent cases"}
chk(
    "GBD 2021 estimate for 2021, millions (UI)",
    "8.06 (6.71–9.82)",
    f"{f[2021]['gbd21']/1e6:.2f} ({f[2021]['gbd21_lo']/1e6:.2f}–{f[2021]['gbd21_hi']/1e6:.2f})",
)
chk(
    "GBD 2023 estimate for 2021, millions (UI)",
    "6.10 (5.14–7.24)",
    f"{f[2021]['gbd23']/1e6:.2f} ({f[2021]['gbd23_lo']/1e6:.2f}–{f[2021]['gbd23_hi']/1e6:.2f})",
)
chk(
    "Revision of the 2021 count, % ('by a quarter', 24%)",
    "-24",
    f[2021]["revision_pct"],
    "{:.0f}",
)
rr = revisions["count_revision_range"]
chk(
    "Smallest and largest yearly revision",
    "-23.3 (1995), -26.8 (2004)",
    f"{rr['smallest']:.1f} ({rr['smallest_year']}), {rr['largest']:.1f} ({rr['largest_year']})",
)
chk(
    "Years outside both UIs: cases, ASPR, DALYs, ASDR (of 32)",
    "32, 32, 0, 0",
    ", ".join(
        str(flags_all.loc[m, "outside_both"])
        for m in (
            "Prevalent cases",
            "Age-standardized prevalence",
            "DALYs",
            "Age-standardized DALY rate",
        )
    ),
)
chk("Overlapping years", "32", str(flags_all.loc["Prevalent cases", "years"]))
chk(
    "Moderate 2021, GBD 2021 to GBD 2023, millions",
    "5.39 to 3.57",
    f"{sev.loc[(amd, mod), 'GBD2021_prev']/1e6:.2f} to "
    f"{sev.loc[(amd, mod), 'GBD2023_prev']/1e6:.2f}",
)
sv = summary["severity"]
chk(
    "Moderate, severe, blindness revision, %",
    "-33.9, -4.5, -5.1",
    f"{sv['mod_rev']:.1f}, {sv['sev_rev']:.1f}, {sv['bl_rev']:.1f}",
)
chk("Moderate share of reduction, %", "93.3", sv["mod_share_of_revision"], "{:.1f}")
chk("All-cause blindness revision, % (17%)", "17", sv["all_bl_rev"], "{:.0f}")
chk(
    "AMD share of all-cause blindness, %",
    "4.6 to 3.7",
    f"{sv['amd_bl_share21']:.1f} to {sv['amd_bl_share23']:.1f}",
)
m21 = 100 * sev.loc[(amd, mod), "GBD2021_prev"] / sev.loc[("All causes", mod), "GBD2021_prev"]
m23 = 100 * sev.loc[(amd, mod), "GBD2023_prev"] / sev.loc[("All causes", mod), "GBD2023_prev"]
chk("AMD share of all-cause moderate, %", "2.0 to 1.5", f"{m21:.1f} to {m23:.1f}")
dal = {r["year"]: r for r in revisions["global_flags"] if r["measure"] == "DALYs"}
dpc = 100 * ((dal[2021]["gbd23"] / f[2021]["gbd23"]) / (dal[2021]["gbd21"] / f[2021]["gbd21"]) - 1)
chk("Rise in DALYs per case (2021), %", "14.1", dpc, "{:.1f}")
dw = [
    abs(100 * (sev.loc[(amd, s), "yld_per_case_23"] / sev.loc[(amd, s), "yld_per_case_21"] - 1))
    for s in (mod, "Severe vision loss", "Blindness")
]
chk(
    "YLDs per case unchanged at each severity level (largest change, %, under 1)",
    "True",
    str(max(dw) < 1),
)
cnt = pd.read_csv(OUT + "age_revision_counts_2021.csv").set_index("age_name")
s5579 = cnt.loc[[f"{x}-{x+4} years" for x in (55, 60, 65, 70, 75)], "share_of_net_change"].sum()
chk("Ages 55–79 share of net reduction above 100%", "True", str(s5579 > 100))
a = age.set_index(["sex_name", "a0"]).revision_pct
r5569 = a[a.index.get_level_values(1).isin([55, 60, 65])]
r80 = a[a.index.get_level_values(1) >= 80]
chk("Age revision 55–69, %", "-54 to -42", f"{r5569.min():.0f} to {r5569.max():.0f}")
chk("Age revision 80+, %", "8 to 30", f"{r80.min():.0f} to {r80.max():.0f}")
top5 = reg.sort_values("change").head(5)
chk("Five regions' share of net reduction, %", "87", top5.share_of_net_change.sum(), "{:.0f}")
chk("Regions outside both UIs (of 21)", "16", str(revisions["regional"]["n_outside"]))
for name, printed in [
    ("Central Europe", "-69.9"),
    ("High-income Asia Pacific", "64.3"),
    ("Western Sub-Saharan Africa", "-57.7"),
    ("Tropical Latin America", "54.3"),
    ("North Africa and Middle East", "-52.3"),
]:
    chk(f"{name} ASPR revision, %", printed, reg.loc[name, "asr_revision_pct"], "{:.1f}")
c = causes[causes.measure_name == "Prevalence"].pivot_table(
    index="cause_name", columns="round", values="val"
)
dist = ["Refraction disorders", "Cataract", "Other vision loss", "Glaucoma", amd]
chk(
    "Distance causes, millions",
    "314.7 to 292.6",
    f"{c.loc[dist, 'GBD2021'].sum()/1e6:.1f} to {c.loc[dist, 'GBD2023'].sum()/1e6:.1f}",
)
cd = causes[causes.measure_name.str.startswith("DALYs")].pivot_table(
    index="cause_name", columns="round", values="val"
)
chk(
    "Refraction and other vision loss DALY change, millions",
    "-1.61, 1.32",
    ", ".join(
        f"{(cd.loc[k, 'GBD2023'] - cd.loc[k, 'GBD2021'])/1e6:.2f}"
        for k in ("Refraction disorders", "Other vision loss")
    ),
)

# Updated projection (Results 3.3)
P = summary["projection"]
chk(
    "Reference 2030, 2040, 2050, millions",
    "7.90, 10.66, 13.48",
    f"{P['2030']['ref']/1e6:.2f}, {P['2040']['ref']/1e6:.2f}, {P['2050']['ref']/1e6:.2f}",
)
chk(
    "Reference 2050 conditional bounds",
    "10.32–17.26",
    f"{P['2050']['lo']/1e6:.2f}–{P['2050']['hi']/1e6:.2f}",
)
chk("Increase 2023–2050, %", "113.8", summary["proj_2050_pct_increase"], "{:.1f}")
chk(
    "Aging share: medium, low, high variant, %",
    "76.2, 86.4, 66.7",
    f"{summary['decomp_2023_2050']['aging_pct']:.1f}, "
    f"{t_sens.loc['WPP 2024 low variant', 'aging_pct']:.1f}, "
    f"{t_sens.loc['WPP 2024 high variant', 'aging_pct']:.1f}",
)
chk(
    "Cases 2050 identical across variants",
    "13.48 13.48",
    f"{t_sens.loc['WPP 2024 low variant', 'c2050']:.2f} "
    f"{t_sens.loc['WPP 2024 high variant', 'c2050']:.2f}",
)
lo95 = t_sens.loc["WPP 2024 95% prediction interval, lower limit"]
hi95 = t_sens.loc["WPP 2024 95% prediction interval, upper limit"]
cmort = t_sens.loc["WPP 2024 constant-mortality scenario"]
ref50 = t_sens.loc["Reference", "c2050"]
chk(
    "UN 95% prediction interval, 2050, millions",
    "12.60 to 14.31",
    f"{lo95.c2050:.2f} to {hi95.c2050:.2f}",
)
chk("UN constant-mortality scenario, 2050, millions", "11.52", cmort.c2050, "{:.2f}")
chk(
    "UN 95% prediction interval and constant mortality vs reference, 2050, %",
    "-6.5, 6.2, -14.5",
    f"{100*(lo95.c2050/ref50-1):.1f}, {100*(hi95.c2050/ref50-1):.1f}, {100*(cmort.c2050/ref50-1):.1f}",
)
chk(
    "UN population uncertainty moves the 2050 projection by less than 7% (Discussion)",
    "True",
    str(max(abs(lo95.c2050 / ref50 - 1), abs(hi95.c2050 / ref50 - 1)) < 0.07),
)
chk(
    "Trends 2013–2023 and 1990–2023, 2050",
    "13.48, 12.31",
    f"{P['2050']['trend13']/1e6:.2f}, {P['2050']['trend90']/1e6:.2f}",
)
chk(
    "2019 and 2019–2023 mean rates, 2050",
    "13.84, 13.74",
    f"{P['2050']['anchor2019']/1e6:.2f}, {P['2050']['anchor1923']/1e6:.2f}",
)
cl = checks["country_level"]
chk("Country-specific projection 2050, millions", "14.96", cl["country_2050"] / 1e6, "{:.2f}")
chk("Country-specific vs reference 2050, %", "11.0", cl["country_vs_global_2050_pct"], "{:.1f}")
chk(
    "NAME, sub-Saharan Africa, South Asia increase, %",
    "214.5, 164.2, 157.9",
    ", ".join(
        f"{t_cty.loc[k, 'pct_increase']:.1f}"
        for k in ("North Africa and Middle East", "Sub-Saharan Africa", "South Asia")
    ),
)
chk(
    "Country sum vs global estimate 2023, %",
    "0.04",
    abs(100 * (cl["sum_countries_2023"] / cl["global_2023"] - 1)),
    "{:.2f}",
)
al = checks["alignment"]
chk(
    "Without anchoring, 2050, millions",
    "12.89",
    t_sens.loc["WPP 2024 populations without anchoring", "c2050"],
    "{:.2f}",
)
chk(
    "Anchoring effect, 2023 and 2050, %",
    "3.3, 4.5",
    f"{al['anchoring_effect_pct']['y2023']:.1f}, {al['anchoring_effect_pct']['y2050']:.1f}",
)
pa = al["pop_diff_by_age_pct"]
chk("GBD vs WPP population at 90–94 and 95+, %", "9.6, 29.7", f"{pa['90']:.1f}, {pa['95']:.1f}")
a45 = {r["sex_name"]: r["diff_pct"] for r in al["pop45plus_2023"]}
chk(
    "GBD vs WPP population 45+, % (both, male, female)",
    "0.6, 1.4, -0.2",
    f"{a45['Both']:.1f}, {a45['Male']:.1f}, {a45['Female']:.1f}",
)
a95 = checks["age95"]
chk("Share of 2050 cases aged 95+, %", "3.8", a95["share_of_2050_cases_pct"], "{:.1f}")
chk(
    "Growth of population 95+ and 45+, fold",
    "4.1, 1.5",
    f"{a95['pop95_growth_2023_2050']:.1f}, {a95['pop45_growth_2023_2050']:.1f}",
)
s100 = a95["share_100plus_within_95plus"]
chk(
    "Share aged 100+ within 95+, 2050, % (male, female)",
    "10.6, 14.3",
    f"{100*s100['2050_Male']:.1f}, {100*s100['2050_Female']:.1f}",
)
chk(
    "Higher prevalence at 100+: extra cases and %",
    "9840 (0.07)",
    f"{a95['sensitivity_extra_cases_2050']:.0f} ({a95['sensitivity_extra_pct_of_2050']:.2f})",
)
# groups whose population is held at its 2023 size (the same in 2030 and 2050)
same_2050 = det.pop_2050 == det.pop_gbd
held = int(same_2050.sum() - (same_2050 & (det.pop_2030 != det.pop_gbd)).sum())
chk("Age-sex groups held constant (of 4488)", "16", str(held))
chk("Age-sex groups in the country projection", "4488", str(len(det)))
r65 = rates[rates.age_group_start >= 65].annual_change_2013_2023
chk("Annual change since 2013 at 65+, %", "-0.27 to 0.51", f"{r65.min():.2f} to {r65.max():.2f}")
chk("Number of back-test forecasts", "69", str(len(backtests)))
bk = checks["backtest"]
methods = ("constant", "trend_long", "trend_recent")
chk(
    "Back-test MAPE, constant / trend 1990 / 10-year, %",
    "1.8 / 2.4 / 2.9",
    " / ".join(f"{bk['overall_mape'][m]:.1f}" for m in methods),
)
chk(
    "Back-test maximum error, %",
    "5.7 / 6.0 / 10.5",
    " / ".join(f"{bk['max_abs'][m]:.1f}" for m in methods),
)
lh = checks["backtest_16_23_constant"]
chk(
    "Constant rates, 16–23 years: n, overestimates, mean, max",
    "11, 11, 3.6, 5.7",
    f"{lh['n']}, {lh['n_overestimates']}, {lh['mean_error']:.1f}, {lh['max_abs']:.1f}",
)
for h, printed in [
    ("1-5", ("+0.6 / 0.8 / 2.7", "–0.8 / 0.9 / 2.4", "–0.6 / 1.1 / 2.7")),
    ("11-15", ("+2.8 / 2.8 / 4.0", "–3.4 / 3.4 / 5.9", "–3.9 / 4.4 / 10.2")),
]:
    for m, pr in zip(methods, printed):
        b = bands.loc[h]
        got = (
            f"{b[m + '_mean_error']:+.1f}".replace("-", "–")
            + f" / {b[m + '_mape']:.1f} / {b[m + '_max_abs']:.1f}"
        )
        chk(f"Table S11, horizon {h}, {m}", pr, got)
cr = checks["cross_round"]
chk(
    "Cross-round: prediction for 2023, millions, and error, %",
    "8.65, 37.2",
    f"{cr['gbd2021_rates_constant_to_2023']/1e6:.2f}, {cr['error_pct']:.1f}",
)
chk(
    "Cross-round on the 2021 population: prediction, millions, and error, %",
    "8.15, 33.6",
    f"{cr['gbd2021_rates_on_2021_population']/1e6:.2f}, {cr['error_pct_2021']:.1f}",
)

# Published projection (Results 3.4)
chk(
    "Published projection 2021 to 2022, % (8.06 to 10.57)",
    "31.1 (8.06 to 10.57)",
    f"{100*(pub.loc[2022, 'published_M']/pub.loc[2021, 'published_M']-1):.1f} "
    f"({pub.loc[2021, 'published_M']:.2f} to {pub.loc[2022, 'published_M']:.2f})",
)
chk(
    "Implied all-age rate 2021 to 2022, %",
    "4.0",
    100 * (pub.loc[2022, "implied_allage_rate"] / pub.loc[2021, "implied_allage_rate"] - 1),
    "{:.1f}",
)
chk(
    "Published rates 2021 to 2022, % (males, females)",
    "13.3, -3.3",
    f"{100*(pub_proj.loc[2022, 'm_rate']/pub_proj.loc[2021, 'm_rate']-1):.1f}, "
    f"{100*(pub_proj.loc[2022, 'f_rate']/pub_proj.loc[2021, 'f_rate']-1):.1f}",
)
pc = checks["published_check"]
chk(
    "Implied population 2021 vs GBD 2021, billions",
    "7.894 vs 7.891",
    f"{pc['implied_2021_B']:.3f} vs {pc['gbd2021_world_population_2021_B']:.3f}",
)
chk("Implied population jump 2021–2022, %", "26.1", pc["implied_jump_2021_2022_pct"], "{:.1f}")
mj = 100 * (pc["implied_males_2021_2022_B"][1] / pc["implied_males_2021_2022_B"][0] - 1)
fj = 100 * (pc["implied_females_2021_2022_B"][1] / pc["implied_females_2021_2022_B"][0] - 1)
chk("Implied jump by sex, % (males, females)", "21.2, 31.0", f"{mj:.1f}, {fj:.1f}")
chk(
    "Bounds: largest difference, %, across sex-years",
    "0.19, 58",
    f"{pc['bounds_max_abs_diff_pct_2022_2050']:.2f}, {pc['n_sex_years_2022_2050']}",
)
iv = pc["implied_vs_wpp_total_pct"]
chk(
    "Implied population above WPP 2024, % (2022 males, females; 2050 males, females)",
    "19, 29, 54, 68",
    f"{iv['2022']['males']:.0f}, {iv['2022']['females']:.0f}, "
    f"{iv['2050']['males']:.0f}, {iv['2050']['females']:.0f}",
)
gr = pc["rate_growth_2022_2050_pct_per_year"]
chk(
    "Published rates, log-linear growth per year, % (males, females)",
    "0.79, 1.02",
    f"{gr['males']:.2f}, {gr['females']:.2f}",
)
res = pc["rate_loglinear_max_abs_residual"]
chk(
    "Published rates, largest deviation from log-linear path, %",
    "0.007",
    100 * max(res.values()),
    "{:.3f}",
)
cres = pc["count_loglinear_max_abs_residual"]
chk(
    "Published counts, largest deviation from log-linear path, % (males, females)",
    "2.8, 3.5",
    f"{100*cres['males']:.1f}, {100*cres['females']:.1f}",
)
chk(
    "Implied world population 2050 vs WPP 2024, billions",
    "15.55 vs 9.66",
    f"{pub.loc[2050, 'implied_pop_B']:.2f} vs {pub.loc[2050, 'wpp_pop_B']:.2f}",
)
chk(
    "Implied 2050 population 'nearly twice' the 2026 world population (ratio 1.8–2.0)",
    "True",
    str(1.8 <= pub.loc[2050, "implied_pop_B"] / pub.loc[2026, "wpp_pop_B"] < 2.0),
)
chk(
    "Implied population above WPP 2024 in 2050, % (abstract: 61%)",
    "61",
    100 * (pub.loc[2050, "implied_pop_B"] / pub.loc[2050, "wpp_pop_B"] - 1),
    "{:.0f}",
)
chk(
    "Published rates x WPP 2024, 2050, millions",
    "13.20",
    pub.loc[2050, "rate_consistent_M"],
    "{:.2f}",
)
chk("Published projection 2050, millions", "21.34", pub.loc[2050, "published_M"], "{:.2f}")
chk(
    "Rate-consistent vs reference, % (2023, 2030, 2040)",
    "37.1, 23.4, 7.3",
    ", ".join(f"{pub.loc[y, 'rate_consistent_vs_ref_pct']:.1f}" for y in (2023, 2030, 2040)),
)
chk(
    "All-age rate growth 2023–2050, % (published vs reference)",
    "28.1 vs 79.0",
    f"{summary['published_rate_growth_2023_2050']:.1f} vs {summary['ref_crude_growth']:.1f}",
)
chk(
    "Table S13 lower/upper-bound totals, 2022, billions",
    "9.96, 9.96",
    f"{pbs.loc[2022, 'implied_total_lo_B']:.2f}, {pbs.loc[2022, 'implied_total_hi_B']:.2f}",
)
chk(
    "Apparent decline 8.06 (2021) to 6.31 (2023), %",
    "22",
    100 * (1 - g.n2023 / f[2021]["gbd21"]),
    "{:.0f}",
)

result = pd.DataFrame(rows, columns=["Item", "Printed", "Rerun", "Match"])
pd.set_option("display.width", 220, "display.max_colwidth", 70, "display.max_rows", 300)
print(result.to_string(index=False))
print(f"\n{(result.Match == 'ok').sum()} of {len(result)} match")
