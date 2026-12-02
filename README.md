# Vision impairment from age-related macular degeneration in the Global Burden of Disease Study: analysis code

Analysis code for a study of vision impairment due to age-related macular degeneration (AMD) in the Global Burden of Disease Study (GBD). The study quantifies how GBD 2023 revised the GBD 2021 estimates, checks the internal consistency of a published GBD 2021-based projection to 2050, and updates the projection with GBD 2023 rates. The article is under review; its citation will be added here on publication.

The scripts reproduce every number, table and figure in the article and its supplement (Online Resource 1).

## Scripts

Run them in numerical order from this folder.

| Script | What it does | Article items |
|---|---|---|
| `01_descriptive.py` | Counts, rates and percent changes globally, by sex, Socio-demographic Index (SDI) quintile and super-region; decomposition of the 1990–2023 change; cause-level values from both rounds | Supplementary Fig. S1c; Supplementary Tables S1 and S6 |
| `02_projection.py` | Reference demographic projection and trend scenarios; inputs for the check of the published projection (scripts 03, 05 and 06 reuse them) | Fig. 3 |
| `03_trends_and_rounds.py` | Revision by severity; projection scenarios and decomposition of the 2023–2050 change; check of the published projection against United Nations populations; age- and sex-specific annual change | Supplementary Tables S3, S7, S10 and S12 |
| `04_revisions.py` | Global revisions in every year from 1990 to 2021, and regional and age-specific revisions in 2021, with uncertainty flags | Supplementary Tables S2 to S5 |
| `05_figures.py` | All figures | Figs. 1 to 3; Supplementary Figs. S1 to S3 |
| `06_revision_analyses.py` | Sensitivity analyses of the projection (United Nations population variants, prediction intervals and constant-mortality scenario, populations without anchoring, the oldest age group, country-specific rates); rolling back-tests; cross-round test; check of the published projection from its uncertainty bounds and log-linear fits; published projection by sex with implied populations | Supplementary Tables S8, S9, S11 and S13 |
| `check_numbers.py` | Optional. Compares the rerun with the numbers printed in the article and prints how many match | None |

Results are written to `output/` and figures to `output/figures/`; script 06 writes to `output/revision/`. A full run takes about one minute.

## Requirements

- Python 3.13 (tested with 3.13.18).
- Packages: `pip install -r requirements.txt`. The versions are pinned so that a rerun reproduces the figures exactly.
- The Liberation Sans font (free, preinstalled on most Linux systems). Without it, Matplotlib substitutes another font; figure layout then changes slightly, but no number changes.

## Data

All inputs go in `data/`. Four files are included: three prepared by the authors and an extract of United Nations population projections. The others are third-party data that must be downloaded; `data/README.md` gives the exact settings for each file.

- **GBD estimates (13 files).** These are not included. The Institute for Health Metrics and Evaluation (IHME) Free-of-Charge Non-Commercial User Agreement does not allow redistribution of downloaded data sets. They can be downloaded free of charge from the GBD Results Tool (https://vizhub.healthdata.org/gbd-results/). Only script 06 needs the thirteenth file (country prevalence by age and sex in 2023).
- **Population (2 files, plus 1 included extract).** United Nations World Population Prospects 2024: two files from the `wpp2024` R package, and an included extract of the probabilistic projections and the constant-mortality scenario for the world, under the Creative Commons Attribution 3.0 IGO license.

Source: Institute for Health Metrics and Evaluation. Used with permission. All rights reserved.

## Run

```
pip install -r requirements.txt
python 01_descriptive.py
python 02_projection.py
python 03_trends_and_rounds.py
python 04_revisions.py
python 05_figures.py
python 06_revision_analyses.py
python check_numbers.py
```

The last command should end with "91 of 91 match".

## Changes in version 2.1.0

- `06_revision_analyses.py`: the projection under the 80% and 95% prediction intervals of the WPP 2024 probabilistic projections and under the WPP 2024 constant-mortality scenario (Supplementary Table S8; `output/revision/un_scenarios.csv`).
- New input: `data/wpp2024_world_scenarios.csv`, an extract of World Population Prospects 2024 (see `data/README.md`).
- `check_numbers.py`: four new checks, 91 in all.

## Changes in version 2.0.0

- New script `06_revision_analyses.py`: sensitivity analyses of the projection, rolling back-tests from five forecast origins (69 forecasts), a cross-round test, a country-specific projection, and a check of the published projection from its uncertainty bounds, log-linear fits and implied populations by sex.
- `04_revisions.py`: uncertainty flags for every year from 1990 to 2021 (`output/global_revision_flags_all_years.csv`).
- `data/published_projection_gbd2021.csv`: adds the lower and upper bounds of every published value.
- New inputs: one GBD Results Tool export (AMD prevalence for 204 countries and territories by sex and 5-year age group, 2023) and one authors' file (`data/gbd_super_region.csv`).
- Removed with the parts of the article they served: joinpoint regression, the segmented model with a break at 2006, DALYs per case by year, the table of DALYs by location, country-level estimates, the world map, and the Natural Earth and country-level GBD inputs they needed.
- `05_figures.py`: the revision figure is split into a global figure (Fig. 1) and a regional figure (Fig. 2), and the figure of the 2023 burden becomes Supplementary Fig. S1; figures are numbered as in the article (Figs. 1 to 3 and Supplementary Figs. S1 to S3), with lowercase panel letters.
- `03_trends_and_rounds.py`: the reference all-age rate in 2023 now uses the World Population Prospects 2024 population, as in 2050, so the comparison with the published all-age rate uses one population series.
- New `check_numbers.py`.
- `requirements.txt`: adds `pycountry`; drops `geopandas`, `pyproj`, `shapely` and `pyogrio`.

## License

The code and the authors' data files are released under the MIT License (see `LICENSE`). `data/wpp2024_world_scenarios.csv` is United Nations data under the Creative Commons Attribution 3.0 IGO license (see `data/README.md`). The values in `data/published_projection_gbd2021.csv` were transcribed from a published article (see `data/README.md`); cite that article when using them. Third-party data remain under their providers' terms.

## Citation

See `CITATION.cff`. Please also cite the article once it is published.
