"""Revisions between GBD 2021 and GBD 2023.

Compares the two rounds' estimates for the years they share: globally in every year from 1990 to
2021, and by severity, GBD region and age group in 2021. An estimate is flagged when each round's
value lies outside the other round's 95% uncertainty interval. The flag is descriptive, not a
statistical test.

Run after scripts 01 and 03, whose outputs it reads. Writes, in output/:
  global_revision_flags.csv            cases, age-standardized prevalence, DALYs and
                                       age-standardized DALY rate in 1990 and 2021 (Table S2)
  global_revision_flags_all_years.csv  number of flagged years for each of these, 1990-2021
  severity_2021.csv                    adds the flags to the file written by script 03 (Table S3)
  age_revision_2021.csv                prevalence rates by sex and age group (Table S4)
  age_revision_counts_2021.csv         cases by age group, both sexes combined (Table S4)
  regional_revision_2021.csv           by GBD region (Table S5)
  revision_statistics.json             numbers quoted in the text
"""

import json

import numpy as np
import pandas as pd

DATA = "data/"
OUT = "output/"
summary = {}

# Keys as defined in script 01: measure, age (n = all ages, as = age-standardized) and metric
MEASURES = [
    ("Prev_n_Number", "Prevalent cases"),
    ("Prev_as_Rate", "Age-standardized prevalence"),
    ("DALY_n_Number", "DALYs"),
    ("DALY_as_Rate", "Age-standardized DALY rate"),
]


def outside(v21, lo21, hi21, v23, lo23, hi23):
    """True when each round's estimate lies outside the other round's 95% uncertainty interval."""
    return bool((v23 < lo21 or v23 > hi21) and (v21 < lo23 or v21 > hi23))


def flagged(a, b, year):
    """outside() for one year, from the GBD 2021 (a) and GBD 2023 (b) estimates."""
    return outside(*a.loc[year, ["val", "lower", "upper"]], *b.loc[year, ["val", "lower", "upper"]])


# Global estimates for AMD
comb = pd.read_pickle(OUT + "gbd2021_gbd2023_global.pkl")
amd = comb[comb.cause_name == "Age-related macular degeneration"]
rows, yearly = [], []
for key, label in MEASURES:
    a = amd[(amd["round"] == "GBD2021") & (amd.key == key)].set_index("year")  # GBD 2021
    b = amd[(amd["round"] == "GBD2023") & (amd.key == key)].set_index("year")  # GBD 2023
    for yr in (1990, 2021):
        rows.append(
            dict(
                measure=label,
                year=yr,
                gbd21=a.loc[yr, "val"],
                gbd21_lo=a.loc[yr, "lower"],
                gbd21_hi=a.loc[yr, "upper"],
                gbd23=b.loc[yr, "val"],
                gbd23_lo=b.loc[yr, "lower"],
                gbd23_hi=b.loc[yr, "upper"],
                revision_pct=100 * (b.loc[yr, "val"] / a.loc[yr, "val"] - 1),
                outside_both=flagged(a, b, yr),
            )
        )
    # the same flag in every year both rounds cover
    years = sorted(set(a.index) & set(b.index))
    yearly.append(
        dict(
            measure=label,
            years=len(years),
            first=int(min(years)),
            last=int(max(years)),
            outside_both=int(sum(flagged(a, b, y) for y in years)),
        )
    )
glob = pd.DataFrame(rows)
glob.to_csv(OUT + "global_revision_flags.csv", index=False)
pd.DataFrame(yearly).to_csv(OUT + "global_revision_flags_all_years.csv", index=False)
summary["flags_all_years"] = yearly

# Smallest and largest revision of the global number of cases across 1990-2021
x = amd[amd.key == "Prev_n_Number"].pivot_table(index="year", columns="round", values="val")
x = x.dropna()  # years covered by both rounds
rev = 100 * (x.GBD2023 / x.GBD2021 - 1)
summary["count_revision_range"] = dict(
    smallest=float(rev.max()),
    smallest_year=int(rev.idxmax()),
    largest=float(rev.min()),
    largest_year=int(rev.idxmin()),
)

# Flags by severity in 2021
sev = pd.read_csv(OUT + "severity_2021.csv")
sev["outside_both"] = [
    (
        outside(
            r.GBD2021_prev,
            r.GBD2021_prev_lo,
            r.GBD2021_prev_hi,
            r.GBD2023_prev,
            r.GBD2023_prev_lo,
            r.GBD2023_prev_hi,
        )
        if r.severity != "Total"
        else np.nan
    )
    for r in sev.itertuples()
]
sev.to_csv(OUT + "severity_2021.csv", index=False)

# The 21 GBD regions in 2021: cases (all ages) and age-standardized prevalence
reg21 = pd.read_csv(DATA + "IHME-GBD_2021_DATA-322d9f23-1.csv")
reg23_n = pd.read_csv(DATA + "IHME-GBD_2023_DATA-c9a2b09d-1.csv")
reg23_as = pd.read_csv(DATA + "IHME-GBD_2023_DATA-3f2f59b1-1.csv")
regions = sorted(reg23_as.location_name.unique())


def regional(d, age, metric):
    x = d[(d.age_name == age) & (d.metric_name == metric) & d.location_name.isin(regions)]
    return x.set_index("location_name")[["val", "lower", "upper"]]


n21 = regional(reg21, "All ages", "Number")
n23 = regional(reg23_n, "All ages", "Number")
a21 = regional(reg21, "Age-standardized", "Rate")
a23 = regional(reg23_as, "Age-standardized", "Rate")
reg_rev = pd.DataFrame(
    {
        "gbd21": n21.val,
        "gbd21_lo": n21.lower,
        "gbd21_hi": n21.upper,
        "gbd23": n23.val,
        "gbd23_lo": n23.lower,
        "gbd23_hi": n23.upper,
        "asr21": a21.val,
        "asr21_lo": a21.lower,
        "asr21_hi": a21.upper,
        "asr23": a23.val,
        "asr23_lo": a23.lower,
        "asr23_hi": a23.upper,
    }
)
reg_rev["change"] = reg_rev.gbd23 - reg_rev.gbd21
reg_rev["count_revision_pct"] = 100 * (reg_rev.gbd23 / reg_rev.gbd21 - 1)
reg_rev["share_of_net_change"] = 100 * reg_rev.change / reg_rev.change.sum()
reg_rev["asr_revision_pct"] = 100 * (reg_rev.asr23 / reg_rev.asr21 - 1)
reg_rev["outside_both"] = [
    outside(r.asr21, r.asr21_lo, r.asr21_hi, r.asr23, r.asr23_lo, r.asr23_hi)
    for r in reg_rev.itertuples()
]
reg_rev = reg_rev.sort_values("change")
reg_rev.to_csv(OUT + "regional_revision_2021.csv")
summary["regional"] = dict(
    net_change=float(reg_rev.change.sum()),
    gbd21_total=float(reg_rev.gbd21.sum()),
    gbd23_total=float(reg_rev.gbd23.sum()),
    n_outside=int(reg_rev.outside_both.sum()),
    rows=reg_rev.round(4).reset_index().rename(columns={"index": "location"}).to_dict("records"),
)

# Age groups in 2021: prevalence rates by sex, and cases of both sexes
age21 = pd.read_csv(DATA + "IHME-GBD_2021_DATA-31a816dc-1.csv")
age23 = pd.read_csv(DATA + "IHME-GBD_2023_DATA-35224841-1.csv")
age23 = age23[(age23.year == 2021) & age23.age_name.isin(age21.age_name.unique())]
k = ["sex_name", "age_name", "metric_name"]
by_age = age21[k + ["val", "lower", "upper"]].merge(
    age23[k + ["val", "lower", "upper"]], on=k, suffixes=("_21", "_23")
)
rate = by_age[by_age.metric_name == "Rate"].copy()
rate["revision_pct"] = 100 * (rate.val_23 / rate.val_21 - 1)
rate["outside_both"] = [
    outside(r.val_21, r.lower_21, r.upper_21, r.val_23, r.lower_23, r.upper_23)
    for r in rate.itertuples()
]
num = by_age[by_age.metric_name == "Number"].groupby("age_name")[["val_21", "val_23"]].sum()
num["change"] = num.val_23 - num.val_21
num["share_of_net_change"] = 100 * num.change / num.change.sum()
rate["a0"] = rate.age_name.str.extract(r"^(\d+)").astype(int)
rate = rate.sort_values(["sex_name", "a0"])
rate.to_csv(OUT + "age_revision_2021.csv", index=False)
num.to_csv(OUT + "age_revision_counts_2021.csv")
summary["age"] = dict(
    rate_revision=rate.pivot_table(index="a0", columns="sex_name", values="revision_pct")
    .round(2)
    .to_dict(),
    outside=int(rate.outside_both.sum()),
    n=int(len(rate)),
    share=num.share_of_net_change.round(2).to_dict(),
)

summary["global_flags"] = glob.round(4).to_dict("records")
with open(OUT + "revision_statistics.json", "w") as f:
    json.dump(summary, f, indent=1, default=float)
