"""Descriptive results for 1990-2023.

Builds Supplementary Table S1 (prevalent cases and age-standardized prevalence globally, by sex,
by SDI quintile and by GBD super-region), splits the change in cases between 1990 and 2023 into
population growth, population aging and change in prevalence (Supplementary Fig. S1c), and saves
the global estimates of both GBD rounds for all causes of vision loss (Supplementary Table S6).

Run this script first. It reads the GBD exports in data/ and writes to output/.
"""

import itertools
import json
import math
import os

import numpy as np
import pandas as pd

DATA = "data/"
OUT = "output/"
os.makedirs(OUT + "figures", exist_ok=True)

# AMD prevalence: global, SDI quintiles and super-regions, by sex (all ages and age-standardized),
# and global estimates by sex and 5-year age group
reg = pd.read_csv(DATA + "IHME-GBD_2023_DATA-67c190e0-1.csv")
reg = reg[reg.measure_name == "Prevalence"]
age = pd.read_csv(DATA + "IHME-GBD_2023_DATA-35224841-1.csv")

# Percent changes 1990-2023 with their 95% uncertainty intervals, as computed by the Results Tool.
# They were downloaded for both sexes combined only.
pc = pd.concat(
    [
        pd.read_csv(DATA + "IHME-GBD_2023_DATA-334dcb5b-1.csv"),
        pd.read_csv(DATA + "IHME-GBD_2023_DATA-8c88aea3-1.csv"),
    ]
)
pc = pc[pc.measure_name == "Prevalence"]

# Rows of Table S1: (label, sex, GBD location)
ROWS = [
    ("Global", "Both", "Global"),
    ("Female", "Female", "Global"),
    ("Male", "Male", "Global"),
    ("High SDI", "Both", "High SDI"),
    ("High-middle SDI", "Both", "High-middle SDI"),
    ("Middle SDI", "Both", "Middle SDI"),
    ("Low-middle SDI", "Both", "Low-middle SDI"),
    ("Low SDI", "Both", "Low SDI"),
    (
        "Central Europe, Eastern Europe, and Central Asia",
        "Both",
        "Central Europe, Eastern Europe, and Central Asia",
    ),
    ("High-income", "Both", "High-income"),
    ("Latin America and Caribbean", "Both", "Latin America and Caribbean"),
    ("North Africa and Middle East", "Both", "North Africa and Middle East"),
    ("South Asia", "Both", "South Asia"),
    (
        "Southeast Asia, East Asia, and Oceania",
        "Both",
        "Southeast Asia, East Asia, and Oceania",
    ),
    ("Sub-Saharan Africa", "Both", "Sub-Saharan Africa"),
]


def pick(loc, sex, age_name, metric, year):
    """One estimate (val, lower, upper) for a location, sex, age group, metric and year."""
    x = reg[
        (reg.location_name == loc)
        & (reg.sex_name == sex)
        & (reg.age_name == age_name)
        & (reg.metric_name == metric)
        & (reg.year == year)
    ]
    return x.iloc[0]


def change_ui(loc, age_name, metric):
    """Lower and upper bounds of the 1990-2023 percent change for a location."""
    x = pc[(pc.location_name == loc) & (pc.age_name == age_name) & (pc.metric_name == metric)]
    if len(x) == 0:
        return (np.nan, np.nan)
    r = x.iloc[0]
    return (100 * r.lower, 100 * r.upper)


rows = []
for label, sex, loc in ROWS:
    n90 = pick(loc, sex, "All ages", "Number", 1990)
    n23 = pick(loc, sex, "All ages", "Number", 2023)
    a90 = pick(loc, sex, "Age-standardized", "Rate", 1990)
    a23 = pick(loc, sex, "Age-standardized", "Rate", 2023)
    if sex == "Both":
        clo, chi = change_ui(loc, "All ages", "Number")
        alo, ahi = change_ui(loc, "Age-standardized", "Rate")
    else:
        clo = chi = alo = ahi = np.nan
    rows.append(
        dict(
            location=label,
            n1990=n90.val,
            n1990_lo=n90.lower,
            n1990_hi=n90.upper,
            n2023=n23.val,
            n2023_lo=n23.lower,
            n2023_hi=n23.upper,
            count_change_pct=100 * (n23.val / n90.val - 1),
            count_change_lo=clo,
            count_change_hi=chi,
            asr1990=a90.val,
            asr1990_lo=a90.lower,
            asr1990_hi=a90.upper,
            asr2023=a23.val,
            asr2023_lo=a23.lower,
            asr2023_hi=a23.upper,
            asr_change_pct=100 * (a23.val / a90.val - 1),
            asr_change_lo=alo,
            asr_change_hi=ahi,
        )
    )
pd.DataFrame(rows).to_csv(OUT + "prevalence_by_location.csv", index=False)

# Decomposition of the change in cases between 1990 and 2023.
# Cases = N x sum(s_i x r_i), with N the total population, s_i the share of the population in
# age-sex group i and r_i the prevalence in that group. Each factor's effect is averaged over all
# orders of substitution (Das Gupta), so the three effects add up to the observed change.
by_age = age[age.age_name != "All ages"].copy()
by_age["a0"] = by_age.age_name.str.extract(r"^(\d+)").astype(int)
num = by_age[by_age.metric_name == "Number"].pivot_table(
    index=["sex_name", "a0"], columns="year", values="val"
)
rate = by_age[by_age.metric_name == "Rate"].pivot_table(
    index=["sex_name", "a0"], columns="year", values="val"
)
pop = (num / rate * 1e5).fillna(0)  # population of each group, recovered from count and rate

# Total population by year (all ages), recovered from the all-age count and rate of each sex
all_ages = age[age.age_name == "All ages"]


def population(sex):
    x = all_ages[all_ages.sex_name == sex].pivot_table(
        index="year", columns="metric_name", values="val"
    )
    return x.Number / x.Rate * 1e5


total_pop = population("Male") + population("Female")


def decompose(y1, y2):
    """Change in cases from y1 to y2, and the effects of N (growth), s (aging), r (prevalence)."""
    groups = rate.index[rate.index.get_level_values("a0") >= 45]
    factors = {
        y: dict(N=total_pop[y], s=pop.loc[groups, y] / total_pop[y], r=rate.loc[groups, y] / 1e5)
        for y in (y1, y2)
    }

    def cases(years):
        # years gives, for each factor, the year whose value is used
        f = {k: factors[years[k]][k] for k in years}
        return f["N"] * (f["s"] * f["r"]).sum()

    names = ["N", "s", "r"]
    effects = {}
    for k in names:
        others = [x for x in names if x != k]
        effect = 0.0
        for m in range(len(others) + 1):
            for subset in itertools.combinations(others, m):
                weight = (
                    math.factorial(len(subset))
                    * math.factorial(len(names) - len(subset) - 1)
                    / math.factorial(len(names))
                )
                base = {x: (y2 if x in subset else y1) for x in names}
                effect += weight * (cases(dict(base, **{k: y2})) - cases(base))
        effects[k] = effect
    total = cases({x: y2 for x in names}) - cases({x: y1 for x in names})
    return total, effects


total, effects = decompose(1990, 2023)
with open(OUT + "descriptive_statistics.json", "w") as f:
    json.dump({"decomp_1990_2023": dict(total=total, **effects)}, f, indent=1, default=float)

# Global estimates of both rounds for all causes of vision loss, used by scripts 04 and 05,
# and the 2021 counts by cause (Table S6). The key combines measure, age (n = all ages,
# as = age-standardized) and metric, for example Prev_n_Number.
g21 = pd.read_csv(DATA + "IHME-GBD_2021_DATA-48f5d8d4-1.csv").assign(round="GBD2021")
g23 = pd.read_csv(DATA + "IHME-GBD_2023_DATA-8a125c94-1.csv").assign(round="GBD2023")
comb = pd.concat([g21, g23], ignore_index=True)
comb["m"] = comb.measure_name.str[:4]
comb["key"] = comb.m + np.where(comb.age_name == "All ages", "_n_", "_as_") + comb.metric_name
comb.to_pickle(OUT + "gbd2021_gbd2023_global.pkl")
c21 = comb[(comb.year == 2021) & (comb.age_name == "All ages") & (comb.metric_name == "Number")]
c21 = c21[["round", "cause_name", "measure_name", "val", "lower", "upper"]]
c21.sort_values(["cause_name", "measure_name", "round"]).to_csv(
    OUT + "causes_2021.csv", index=False
)
