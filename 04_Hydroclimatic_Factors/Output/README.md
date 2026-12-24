# Code for rain-on-snow flood identification and analysis

*Warming may delay timing of rain-on-snow floods*

This repository provides five core analysis scripts accompanying the study.
The public workflow
focuses on the **annual-maximum rain-on-snow (RoS) flood timing identified
using the uniform seven-day flood-response window**.

| Module | Analysis |
|---|---|
| 01 | RoS flood identification and annual-maximum flood timing |
| 02 | Catchment-level Theil–Sen trends and Mann–Kendall significance tests |
| 03 | Sensitivity of RoS flood timing to annual and seasonal warming |
| 04 | Calculation of five hydroclimatic factors |
| 05 | Within-catchment Spearman associations with the five hydroclimatic factors |

The repository does not contain every analysis reported in the manuscript.
The equal-weighted and peak-discharge-weighted timing analyses, separate
area-dependent trend analysis, dominant-factor classification, grouped trend
analysis and temperature-adjusted partial correlations are outside the scope
of this release. Module 01 retains its original auxiliary window outputs.

The figure-specific plotting scripts and processed inputs for Figures 1–4
are provided separately in the [Code and data for Figs1–4 repository](https://github.com/lhmygis/Code-and-data-for-Figs1-4_PNAS_Warming-may-delay-timing-of-rain-on-snow-floods).

## Repository structure

```text
.
├── README.md
├── Data/
│   ├── Information on 1957 natural cold-catchments in the Northern Hemisphere.csv  # required metadata
│   ├── Canada_ERA5MET_Q/  # 10 example files
│   │   └── <catchment_id>.csv  # repeated for each of the 10 catchments
│   ├── GRDC_ERA5MET_Q/  # 10 example files
│   │   └── <catchment_id>.csv
│   ├── UNHRUS_ERA5MET_Q/  # 10 example files
│   │   └── <catchment_id>.csv
│   └── USGS_ERA5MET_Q/  # 10 example files
│       └── <catchment_id>.csv
├── 01_RoS_Flood_Identification/
│   ├── Code/
│   │   └── identify_ros_floods.py
│   └── Output/
├── 02_RoS_Timing_Trends/
│   ├── Code/
│   │   └── calculate_uniform_7day_ros_timing_trends.py
│   └── Output/
├── 03_Warming_Sensitivity/
│   ├── Code/
│   │   └── calculate_ros_warming_sensitivity.py
│   └── Output/
├── 04_Hydroclimatic_Factors/
│   ├── Code/
│   │   └── calculate_hydroclimatic_factors.py
│   └── Output/
└── 05_Hydroclimatic_Correlations/
    ├── Code/
    │   └── calculate_hydroclimatic_correlations.py
    └── Output/
```

Generated `Output/` directories are created automatically; they need not
be pre-created or committed to GitHub. Original file names, source folders,
CSV headers and leading zeros in catchment IDs should be preserved.

## Example data and required metadata

The `Data/` directory contains **40 example daily time-series CSVs**:
ten catchments in each of the four source directories. These files are
provided to illustrate the expected data format and to demonstrate the
analysis workflow. They are a subset of the original 1,957 catchments,
not a representative sample or the complete dataset used in the manuscript.
Results calculated from the examples should not be compared directly with
the manuscript's reported counts, means, correlations or spatial patterns.

Each daily file should contain the following exact column names:

| Column | Definition and input unit |
|---|---|
| `date` | Daily calendar date, preferably YYYY-MM-DD |
| `rainfall-13` | Daily rainfall, mm |
| `snow_depth_water_equivalent` | Snow water equivalent, m |
| `temperature_2m` | Daily mean air temperature, K |
| `streamflow` | Daily streamflow in its original unit; use a consistent unit within each catchment |

The original daily-data units must be preserved; the scripts convert SWE
and temperature internally. Do not convert the raw SWE from metres to
millimetres or temperature from kelvin to Celsius before running them.

**Required metadata:** Module 01 also requires the catchment area metadata file
`Data/Information on 1957 natural cold-catchments in the Northern Hemisphere.csv`.
If it is not already present, supply a CSV with the actual corresponding
catchment identifiers and areas (minimum headers: `Catchment_ID` and
`Area (km2)`), under that filename or using module 01's `--area-file`
argument. The full metadata table or a subset covering the 40 examples
can be used. Do not use fabricated areas. For spatial outputs, include
coordinates if available (e.g. `Lat`, `lon`, and optionally `Source`);
module 03 can read this table for coordinates, but coordinates are not
required to estimate temperature sensitivities.

## Software requirements

Python 3.9 or later, with NumPy, pandas, SciPy and Matplotlib.

Create a Python environment if desired, then install the dependencies:

```bash
python -m pip install numpy pandas scipy matplotlib
```

All default paths are constructed relative to each script's location in
the repository. The commands below assume that the working directory is
the repository root. The examples use `python`; on systems where Python 3
is invoked as `python3`, substitute that command.

## Quick start: run with the 40 example catchments

After confirming the required metadata file is available, execute the
following commands in order from the repository root:

```bash
python 01_RoS_Flood_Identification/Code/identify_ros_floods.py
python 02_RoS_Timing_Trends/Code/calculate_uniform_7day_ros_timing_trends.py
python 03_Warming_Sensitivity/Code/calculate_ros_warming_sensitivity.py
python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py --max-basins 40
python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py
```

**Important for the example run:**

- Module 01 reports that the number of input catchments differs from the
  full-study count. This is expected for the example dataset.
- Module 04 requires exactly 1,957 input files by default. The
  `--max-basins 40` option enables processing the example subset without
  changing any scientific calculation settings. It selects up to the
  specified number of input catchments; keep only the intended 40 files
  in the four source folders for this example.
- Do not use `--strict-1215` or `--strict-original-groups` in module 05
  with the example data. These options enforce the original study
  counts and would reject the example subset.
- Modules 02–05 retain their original sample-size, coverage and
  missing-data criteria. Some example catchments may not have enough
  valid flood years or paired observations to support estimation.
  Module 05 needs at least one eligible catchment in module 02's output.
  If none qualify, the correlation analysis cannot be completed using
  that subset. Do not relax the scientific criteria just to reproduce
  the manuscript values.
- Check the CSV quality-control reports before interpreting results.
  Default output paths can be overwritten by another run.

Modules 02 and 03 read the baseline annual flood table from module 01.
Module 04 reads the daily data directly, independently of the flood
response window. Module 05 reads the outputs of modules 01, 02 and 04.
No renaming or copying of intermediate files is necessary when using
the default paths. Every module in the example workflow uses the same
set of input catchments.

## Run with the original full-study dataset

The complete study used 1,957 catchments and water years 1980–2020.
The full daily-data collection is not included in this example release.
Users who have access to the original full dataset can replace the
40 example files with the corresponding 1,957 files, provide matching
metadata and run:

```bash
python 01_RoS_Flood_Identification/Code/identify_ros_floods.py
python 02_RoS_Timing_Trends/Code/calculate_uniform_7day_ros_timing_trends.py
python 03_Warming_Sensitivity/Code/calculate_ros_warming_sensitivity.py
python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py
python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py --strict-original-groups
```

Run module 04 without the example-only limit. The strict module 05
option checks that the original eligible trend sample comprises
1,215 catchments (542 positive, 605 negative and 68 zero estimated
trends). It is a count check, not a guarantee of complete numerical
reproduction. Use separate repository copies or explicit output paths
for the example and full-study runs to avoid mixing or overwriting results.

## 01 — RoS flood identification

### Input data

The original full-study run uses 1,957 catchment files across the four source directories. The script also accepts the 40 example files and reports the difference from the original count. Each file is named using the source catchment identifier, e.g. `01234567.csv`. Preserve the original directory and file names, including leading zeros. The combination of the source folder and the file identifier identifies a catchment. The input does not require observations on every calendar day; missing dates are inserted as missing values.

Each daily CSV must contain these exact columns:

| Column | Input definition / unit |
|---|---|
| `date` | Daily date, preferably YYYY-MM-DD |
| `rainfall-13` | Daily rainfall, mm (used directly) |
| `snow_depth_water_equivalent` | Snow water equivalent (SWE), m (multiplied by 1,000 to mm) |
| `streamflow` | Daily streamflow, in the original catchment-specific unit (not converted) |

The original catchment area metadata CSV must contain:

| Column | Definition |
|---|---|
| `Catchment_ID` | Catchment identifier, read as text |
| `Area (km2)` | Catchment area, km² |

Metadata matching is by exact catchment ID; the USGS source additionally supports seven-digit metadata IDs corresponding to eight-digit zero-padded file names. Reused identifiers across sources, unresolved areas and conflicting area records are reported in the QC table. Catchments outside the specified area groups are still processed under the uniform seven-day configuration.

The script accepts UTF-8 (including BOM), GB18030 or CP1252 CSV encodings. Negative or non-finite observations are treated as missing. Identical/nonconflicting duplicate dates are combined; conflicting duplicate dates cause a catchment-level read failure recorded in the QC table.

### Algorithm implemented by the supplied script

1. Establish a daily calendar from 1979-01-01 to 2020-12-30, with the study period 1979-10-01 to 2020-09-30 (41 water years, labelled 1980–2020).
2. Identify candidate RoS days with rainfall ≥ 10 mm and SWE ≥ 10 mm. Consecutive qualifying dates form one RoS episode. This version uses those two thresholds only.
3. For catchments with at least 3,650 valid daily streamflow values in the full input calendar, calculate the 90th percentile (P90) of valid daily streamflow over that full calendar, using NumPy's default linear interpolation. This is not restricted to the study period.
4. Identify local discharge peaks strictly greater than P90, using adjacent daily discharge values. A flat-topped local maximum is represented by its first day. Peaks that cannot be confirmed because of missing adjacent discharge are tracked separately.
5. For each qualifying episode and response window W, search from the episode start plus one day through the episode end plus W days (inclusive). Choose the largest confirmed local peak within this search interval, with earlier dates preferred for equal peak magnitudes. Peaks can occur during a multi-day episode, but must occur after at least one RoS day. Associate the selected peak with the nearest qualifying RoS day strictly preceding it.
6. If multiple episodes select the same peak, assign it to the episode containing the nearest preceding RoS day. Do not count duplicate peaks or reassign a losing episode to another peak. Retain only peaks within the study period for event statistics. Explicitly flag uncertainty from missing discharge or meteorological data.
7. Assign resolved peaks to water years by the peak date. Extract each year's maximum identified RoS flood peak (earliest date for equal magnitudes). Map dates to a common 366-day reference water year, with October 1 as day 1, for annual and circular timing statistics.

The original identification script also retains the auxiliary area-dependent response-window outputs listed below. Only the uniform seven-day baseline is used by the subsequent public analysis modules:

| Configuration | Small (100–1,000 km²) | Medium (>1,000–10,000 km²) | Large (>10,000–100,000 km²) |
|---|---:|---:|---:|
| Uniform (baseline) | 7 | 7 | 7 |
| Short | 5 | 6 | 7 |
| Intermediate | 6 | 7 | 8 |
| Long | 7 | 8 | 9 |

All windows are in days. The expected original area-group counts are 840 small, 843 medium and 274 large catchments. Deviations from those counts or the total sample are reported, not silently corrected.

### Frequency and auxiliary trend analyses

The annual coverage filter used for coverage-screened flood frequency requires both annual discharge completeness and joint rainfall/SWE completeness (including the preceding W days) to reach 90% by default, and no relevant uncertain search windows. Years failing this filter may still contribute detected annual maximum flood dates. An unscreened detection frequency (number of detected events divided by 41 water years) and a separate coverage-screened frequency are reported.

The supplied identification script also calculates auxiliary ordinary least squares (OLS) trends of annual-maximum peak timing against water year, in days per decade, with a two-sided slope t-test and a default minimum of three water years with a detected annual maximum. The coverage screen is not a trend exclusion criterion. For comparisons across windows, the script also calculates the difference in OLS slopes on the available common water years.

These OLS outputs should not be confused with the manuscript's Theil–Sen/Mann–Kendall trend analysis or treated as the final manuscript trend sample unless the subsequent analysis explicitly establishes that equivalence. This module retains the supplied identification code and its original auxiliary analysis; no change to threshold values, peak-selection logic or trend estimators has been made.

### Run

From the repository root:

```bash
python 01_RoS_Flood_Identification/Code/identify_ros_floods.py
```

Specify different data and output directories if needed:

```bash
python 01_RoS_Flood_Identification/Code/identify_ros_floods.py --root Data --area-file "Data/Information on 1957 natural cold-catchments in the Northern Hemisphere.csv" --output 01_RoS_Flood_Identification/Output
```

Optional parameters:

| Argument | Default | Purpose |
|---|---|---|
| `--root` | Repository `Data/` | Parent of the four data-source directories |
| `--area-file` | Metadata CSV directly under the data root | Override the area table path |
| `--output` | Module `Output/` | Output directory |
| `--min-annual-coverage` | 90 | Completeness threshold (%) for coverage-screened frequency |
| `--min-trend-years` | 3 | Minimum available annual peak dates for auxiliary OLS trends (3–41) |

The defaults are relative to the script's location, irrespective of the current working directory. Explicit paths supplied at the command line are interpreted relative to the user's current working directory.

### Generated files and their meanings

The supplied script's original Chinese output filenames, headers, status values and folder names are retained so that later analysis scripts relying on them remain compatible. Each table is accompanied by a corresponding `_字段说明.csv` (field glossary). The following is an English guide to the output layout and key variables.

| Output filename | Meaning |
|---|---|
| `01_流域数据核查.csv` | Catchment data quality, area matching, P90 and counts of candidate days/episodes |
| `02_RoS过程洪峰匹配.csv` | Episode-level candidate, assigned peak, timing, lag, uncertainty, and duplicate resolution |
| `03_相对统一7天的窗口比较.csv` | Event-by-event comparison against baseline seven-day results (alternative configurations only) |
| `04_水文年RoS洪水特征.csv` | Annual coverage, detected peak counts and annual maximum flood date/discharge |
| `05_逐流域发生时间趋势.csv` | Auxiliary catchment-level OLS trend, p-value, sample size and paired window comparisons |
| `06_窗口敏感性分组汇总.csv` | Area-stratified aggregate window comparisons, event counts and auxiliary trends |
| `07_流域RoS洪水特征汇总.csv` | Catchment event frequency, event counts, mean peak discharge, circular mean flood timing and concentration |

File 01 is written directly in the module output directory. Other files are partitioned by response window and area group:

```text
01_RoS_Flood_Identification/Output/
├── 01_流域数据核查.csv
├── 01_流域数据核查_字段说明.csv
└── 按窗口输出/                      # results by window
    ├── 05天/小流域/                 # five days / small catchments
    ├── 06天/小流域/                 # six days / small catchments
    ├── 06天/中流域/                 # six days / medium catchments
    ├── 07天/统一7天/                # seven-day baseline (all catchments)
    ├── 07天/小流域/                 # seven days / small catchments
    ├── 07天/中流域/                 # seven days / medium catchments
    ├── 07天/大流域/                 # seven days / large catchments
    ├── 08天/中流域/                 # eight days / medium catchments
    ├── 08天/大流域/                 # eight days / large catchments
    └── 09天/大流域/                 # nine days / large catchments
```

Use the uniform baseline folder (`按窗口输出/07天/统一7天/`) for the baseline event and annual-maximum datasets. Note that seven-day settings also occur in area-specific configurations; they are not the all-catchment baseline.

Key fields in the event-level and annual output include:

| Original CSV header | English meaning |
|---|---|
| 数据来源 | Source directory |
| 流域ID | Source catchment ID (preserve as text) |
| 流域面积（km²） | Catchment area (km²) |
| 面积分组 | Area class: small, medium, or large |
| 窗口方案 | Response-window configuration |
| 匹配窗口长度（天） | Maximum eligible lag after a qualifying RoS day (days) |
| RoS过程ID | Episode ID (episode start date) |
| RoS过程首日 | First qualifying RoS day |
| RoS过程末日 | Last qualifying RoS day |
| 搜索首日 | First day in the peak search |
| 搜索末日 | Last day in the peak search |
| 去重前选中洪峰日期 | Selected peak date before deduplication |
| 去重前选中洪峰流量（原始单位） | Selected peak discharge before deduplication |
| 计入统计的洪峰日期 | Final unique, within-study peak date |
| 计入统计的洪峰流量（原始单位） | Final unique peak discharge |
| 最近合格前置RoS日 | Nearest qualifying RoS day before the selected peak |
| 洪峰距匹配RoS日的时滞（天） | Lag between selected peak and matched RoS day |
| 匹配状态 | Match status (including uncertainty and duplicate resolution) |
| 洪峰所属水文年 | Water year of the resolved peak |
| 水文年 | Water year, labelled by ending calendar year |
| 通过年度覆盖筛选 | Whether the year passes the coverage screen |
| 水文年已识别洪峰数（次） | Detected peak count, including events detected in some incomplete years |
| 水文年RoS洪水次数（次） | Count for coverage-screened years |
| 年度最大RoS洪峰日期 | Annual maximum identified RoS flood date |
| 年度最大RoS洪峰流量（原始单位） | Annual maximum identified RoS flood discharge |
| 年度最大RoS洪峰位置（水文年第几天） | Timing on a common 366-day reference water year |
| 洪峰日期圆形集中度（0至1） | Circular concentration index (0–1) |

In the episode matching table, a nonblank `计入统计的洪峰日期` is the event counted in the flood statistics. The candidate peak column is not a deduplicated event list. A blank value indicates an unavailable or inapplicable quantity; a numerical zero is not equivalent to missing information. In yes/no flags, 是 = yes and 否 = no. Match statuses include 匹配成功 (matched), 缺测下匹配成功 (matched under incomplete observations), 无合格洪峰 (no eligible peak), 缺测无法判定 (indeterminate due to missing data), 重复洪峰归给其他过程 (duplicate assigned to another episode), 所选洪峰在研究期外 (selected peak outside the study period), and 数据不足 (insufficient data).

The output tables and original field glossaries are written in UTF-8 with BOM. The same output path can be overwritten by another run; use a separate `--output` directory when comparing parameter settings.


## 02 — Catchment-level Theil–Sen trends and Mann–Kendall tests

### Uniform seven-day baseline (annual-maximum timing)

The script `calculate_uniform_7day_ros_timing_trends.py` performs the baseline analysis for all catchments in the uniform seven-day response-window configuration. It calculates the Theil–Sen slope (days per decade) and a two-sided continuity-corrected Mann–Kendall test, with at least ten water years containing an identified annual-maximum peak required for the default summary. The individual result table retains all catchments, even if the threshold is not met.

**Inputs from module 01:** both CSVs must be from the same run of flood identification, in `01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/`:

- `04_水文年RoS洪水特征.csv` — annual-maximum RoS flood timing in the common reference water year.
- `07_流域RoS洪水特征汇总.csv` — source IDs, area class, catchment area, total detected RoS flood events, and the number of water years containing at least one flood.

From the repository root:

```bash
python 02_RoS_Timing_Trends/Code/calculate_uniform_7day_ros_timing_trends.py
```

To specify input, output and summary threshold explicitly:

```bash
python 02_RoS_Timing_Trends/Code/calculate_uniform_7day_ros_timing_trends.py --annual "01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv" --features "01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/07_流域RoS洪水特征汇总.csv" --output "02_RoS_Timing_Trends/Output/TheilSen_MK趋势_Z校正/统一7天" --min-years 10
```

| Argument | Default | Purpose |
|---|---|---|
| `--annual` | Uniform seven-day annual characteristics CSV from module 01 | Annual-maximum timing input |
| `--features` | Catchment feature CSV in the annual CSV's directory | Catchment metadata and event counts |
| `--output` | Module 02 `Output/TheilSen_MK趋势_Z校正/统一7天/` | Baseline result directory |
| `--min-years` | 10 | Minimum annual peaks for summary inclusion (3–41); does not remove individual output rows |

Successful execution produces three CSVs in the baseline output directory:

| Filename | Meaning |
|---|---|
| `01_RoS逐流域TheilSen_MK趋势.csv` | Individual baseline trend results and flood counts |
| `02_TheilSen_MK趋势汇总.csv` | Four rows summarizing all, small, medium and large catchments |
| `03_趋势及洪水计数字段说明.csv` | Legacy field glossary |

The expected manuscript checks, following application of the ten-water-year criterion to the original baseline data, are 1,215 catchments with estimated trends: 542 positive, 605 negative, and 68 zero. The script uses nominal p ≤ 0.05 for significance counts; the manuscript reports 29 significant later and 38 significant earlier trends. Those are reference values to verify using the actual input files, not hard-coded results in the script.

## 03 — Sensitivity of annual-maximum RoS flood timing to warming

This module generates the catchment-level input for main-text Figure 2. It uses the uniform seven-day response-window configuration, and does not calculate alternative flood timing metrics or produce a figure.

### Input data

1. The uniform seven-day annual characteristics table from module 01:

   `01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv`

   The script checks the window configuration, validates water years 1980–2020 and reference water-year days 1–366, and normalizes source identifiers. It uses annual-maximum peak dates directly, rather than reading module 02's precomputed trend table.

2. The original daily time-series CSVs under the four source directories in the shared `Data/` directory. The required columns are:

| Column | Unit / definition |
|---|---|
| `date` | Daily date (YYYY-MM-DD, or slash-delimited equivalent) |
| `temperature_2m` | Daily mean temperature (K); converted to degrees Celsius by subtracting 273.15 |
| `snow_depth_water_equivalent` | SWE (m); converted to mm by multiplying by 1,000 |

3. Optional catchment coordinates, defaulting to `Data/Information on 1957 natural cold-catchments in the Northern Hemisphere.csv`. The coordinate reader recognizes case-insensitive column aliases including `Catchment_ID`, `Source`, `Lat` and `lon`. Explicit coordinates and column names may be supplied as arguments. If no valid coordinates can be recovered from the default metadata, these values remain missing; that does not prevent sensitivity estimation, but spatial plotting requires valid coordinates.

Catchment keys combine the source and catchment identifier. Coordinates without an explicit source are used only if they match an unambiguous catchment. Records with conflicting coordinate pairs are not used for mapping. The calculation loops over the union of the catchments in the annual-maximum table and daily files, so output rows can include catchments with insufficient data or missing sensitivities.

### Snow-season definitions

The original default is `targeted-percentile`, with `--target-baseline water-year` and a fifth-percentile SWE baseline. The built-in list comprises 92 explicitly named catchments and is retained unchanged in the script.

- For these 92 catchments, the algorithm identifies the maximum SWE date within each water year, calculates separate fifth-percentile SWE baselines for the observations before and after that peak, and identifies the accumulation and melt windows using crossings of the respective baseline. Accumulation begins after the last pre-peak date at or below the baseline and ends at peak SWE. The melt season begins at the first decrease after peak SWE and ends on the first post-peak date at or below its baseline.
- For all other catchments, the algorithm uses continuous segments above zero SWE on the full daily time series, assigns each segment to the water year of its first maximum SWE date, and selects the longest segment within that water year. Accumulation is defined from the start of the segment (requiring an observed preceding zero-SWE day) to peak SWE. The melt period begins at the first decrease following peak SWE and ends on the first observed date at or below zero SWE. Ties in segment length or peak value retain the earliest case.
- Temperature is averaged separately for the full water year, accumulation season and melt season using available daily values. The default minimum daily coverage is 90% within the corresponding period; SWE coverage and boundary checks are applied as encoded in the original rules. Missing or invalid windows cannot contribute valid seasonal mean temperatures.
- SWE absolute values ≤ 1e-9 mm are normalized to zero; negative values below the negative tolerance are treated as missing. This removes numerically negligible snow-free residuals without treating larger negative values as physically valid.

The code preserves the original targeted list and algorithm. The list is not generated automatically from a general catchment rule; the methodological justification for using different seasonal-window methods should be documented in the manuscript or supporting information. Other seasonal-window modes in the original script remain available, but the defaults above are those associated with the Figure 2 plotting data used here.

### Trend and sensitivity calculations

For each catchment, the script fits separate Theil–Sen slopes:

- annual-maximum flood timing against water year, in days per decade;
- annual, snow-accumulation-season and snowmelt-season mean temperature against water year, in °C per decade;
- annual-maximum flood timing against the corresponding mean temperature, in days per °C, for each of the three periods.

Sensitivity fits use only years with both flood timing and the corresponding temperature. The default minimum is ten valid paired years, with at least two distinct predictor values. The individual temperature and flood-timing trends use their own available years, while corresponding paired-year trends are additionally exported in the diagnostics. The code also reports nominal 95% Theil–Sen intervals for sensitivities. It does not compute MK significance or the cross-catchment OLS regressions used in the Figure 2 insets; the latter are fitted by the separate plotting script.

### Run

From the repository root:

```bash
python 03_Warming_Sensitivity/Code/calculate_ros_warming_sensitivity.py
```

The default settings can be made explicit as follows:

```bash
python 03_Warming_Sensitivity/Code/calculate_ros_warming_sensitivity.py --season-method targeted-percentile --target-baseline water-year --swe-baseline-percentile 5 --swe-zero-tolerance-mm 1e-9 --min-years 10 --min-coverage 0.90
```

Optional explicit data locations:

```bash
python 03_Warming_Sensitivity/Code/calculate_ros_warming_sensitivity.py --root Data --annual "01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv" --coordinates "Data/Information on 1957 natural cold-catchments in the Northern Hemisphere.csv" --output "03_Warming_Sensitivity/Output/baseline"
```

| Argument | Default | Purpose |
|---|---|---|
| `--root` | Repository `Data/` | Parent of source daily CSV directories; default coordinate file is also read from here |
| `--annual` | Module 01 baseline annual table | Annual-maximum flood timing input |
| `--coordinates` | Metadata under the data root | Coordinate metadata override |
| `--coord-id-col`, `--coord-source-col`, `--lat-col`, `--lon-col` | Auto-detect | Explicit coordinate column names |
| `--output` | Module 03 output folder with season-method suffix | Override result directory |
| `--min-years` | 10 | Minimum number of valid years (3–41) |
| `--min-coverage` | 0.90 | Daily valid-observation fraction |
| `--season-method` | targeted-percentile | Other original modes: continuous, percentile, water-year, threshold |
| `--target-baseline` | water-year | Separate annual pre/post-peak baselines (default); study option uses whole-study percentile |
| `--swe-baseline-percentile` | 5 | SWE percentile for percentile-based rules |
| `--swe-zero-tolerance-mm` | 1e-9 | Zero-SWE numerical tolerance (mm) |
| `--swe-threshold-mm` | 10 | SWE threshold for the alternative threshold rule (mm) |
| `--persistence-days` | 5 | Persistence duration for the alternative threshold rule (days) |

### Outputs

The default directory structure is:

```text
03_Warming_Sensitivity/Output/
└── RoS气温敏感度_Fig2数据_定向92流域_water-year_SWE_P5_零容差1e-09mm/
    ├── 01_Fig2_逐流域出图数据.csv
    ├── 02_逐流域估计核查.csv
    └── 03_逐水文年气温与SWE核查.csv
```

| CSV | Contents |
|---|---|
| `01_Fig2_逐流域出图数据.csv` | Catchment ID, coordinates, annual-maximum flood timing trend, and the three temperature sensitivities and trends (ten columns) |
| `02_逐流域估计核查.csv` | Three rows per catchment (annual, accumulation and melt): valid sample counts, paired-year ranges, sensitivity slope and nominal interval, status, paired trends and coordinate matching |
| `03_逐水文年气温与SWE核查.csv` | One row per catchment per water year (41 years): seasonal boundaries, SWE statistics, mean temperatures, missing-data diagnostics and annual-maximum flood timing |

If the input union contains 1,957 catchments, the three outputs will have 1,957, 5,871 and 80,237 rows, respectively. Valid-sensitivity counts depend on the observed data and screening.

The first file has the following exact fields, and can be copied unchanged (with the filename renamed to `Fig2_RoS_temperature_sensitivity_annual_maximum_7day.csv`) into the separate Figure 2 plotting repository's `Figure_2/Data/` directory:

| Column | Meaning |
|---|---|
| `catchment_id` | Source-prefixed catchment ID |
| `latitude` | Latitude, degrees |
| `longitude` | Longitude, degrees |
| `ros_flood_timing_trend_days_per_decade` | Annual-maximum flood timing Theil–Sen trend |
| `annual_sensitivity_days_per_C` | Sensitivity to annual mean temperature |
| `annual_temperature_trend_C_per_decade` | Trend in annual mean temperature |
| `accumulation_sensitivity_days_per_C` | Sensitivity to accumulation-season mean temperature |
| `accumulation_temperature_trend_C_per_decade` | Trend in accumulation-season mean temperature |
| `melt_sensitivity_days_per_C` | Sensitivity to melt-season mean temperature |
| `melt_temperature_trend_C_per_decade` | Trend in melt-season mean temperature |

The manuscript's reported mean sensitivities for annual, accumulation and melt temperatures (−6.9, −1.5 and +1.2 days per °C, respectively) are reference checks for the actual full-data analysis, not fixed values in the script.


## 04 — Calculation of annual hydroclimatic factors

This module calculates the five hydroclimatic factors used in the main-text
Figure 3 analysis and the fixed-window rainfall timing and temperature inputs
used in supplementary analyses. The original full run processes all 1,957 catchments for water
years 1980–2020; the example run processes up to 40. It does not identify floods, estimate correlations or compute
trends. Subsequent modules match its output to the uniform seven-day
annual-maximum flood data and the eligible catchment trend table.

### Input data

The same four source directories under the repository's shared `Data/` are
used. Each daily catchment CSV requires:

| Column | Definition |
|---|---|
| `date` | Daily calendar date |
| `temperature_2m` | Daily mean temperature, K (converted to °C) |
| `snow_depth_water_equivalent` | SWE, m (converted to mm) |
| `rainfall-13` | Daily rainfall, mm |

Invalid or duplicated dates trigger an input error. Non-finite observations,
nonpositive absolute temperatures, negative rainfall and SWE below the negative
tolerance are considered missing. SWE with absolute magnitude ≤ 1e-9 mm is
treated as zero. CSV encoding fallbacks are UTF-8 with BOM, GB18030 and CP1252.
Neither streamflow nor the annual flood tables are required by this module.

### Annual factor calculation

The snow-window algorithm uses the same targeted 92 catchments and annual
pre-/post-peak fifth-percentile SWE baselines as module 03. Other catchments use
the longest continuous positive-SWE segment whose first peak is assigned to the
water year. The melt season begins at the first SWE decline after the seasonal
peak; missing or invalid boundaries are flagged. The complete physical season
dates are retained even for cross-water-year seasons.

| Output field | Definition |
|---|---|
| `t_ow` | Water-year day of the first minimum of cumulative daily mean temperature in °C; requires complete water-year temperature observations |
| `t_swemax` | Water-year day of maximum SWE over the entire water year (first maximum if tied) |
| `SWE_max_mm` | Maximum SWE over the entire water year, mm |
| `trss_dynamic_centroid` | Rainfall-weighted day of the water year in the dynamic snow-accumulation window |
| `trms_dynamic_centroid` | Rainfall-weighted day of the water year in the dynamic snowmelt window |

Annual SWE metrics require at least 90% valid daily SWE by default. Annual and
seasonal peak dates are stored separately because they may differ. For rainfall
centroids, the calculation window is the intersection of the physical season
with the relevant water year (October 1–September 30). The centroid is the sum
of positive daily rainfall multiplied by its actual water-year day, divided by
total positive rainfall. A window with less than 90% valid rainfall or no
positive rainfall produces a missing centroid, not zero.

Fixed accumulation and melt windows are calculated separately for each catchment
from the median clipped start and end days over 1980–2020, requiring at least
ten valid reference years per season. Boundary days are mapped to a common
365-day calendar (February 29 is mapped to February 28 for boundary estimation);
half-integer median days are rounded upward. The fixed dates are mapped back by
month and day into each actual water year. Rainfall centroids themselves use
actual elapsed water-year days including leap days. The output retains fixed
rainfall centroids, fixed-window mean temperatures, coverage and clipping
diagnostics. Note that module 01 uses a common 366-day reference calendar for
flood ordinals; this module retains the original actual-water-year-day
convention for hydroclimatic factors, rather than silently harmonizing or
changing these definitions.

### Run

From the repository root, with the example data:

```bash
python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py --max-basins 40
```

For the original full dataset, omit `--max-basins 40`.

Optional explicit paths and the original settings:

```bash
python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py --root Data --output 04_Hydroclimatic_Factors/Output --min-fixed-years 10 --min-swe-coverage 0.90 --min-rain-coverage 0.90
```

| Argument | Default | Purpose |
|---|---|---|
| `--root` | Repository `Data/` | Parent directory of the four daily source folders |
| `--output` | Module 04 `Output/` | Output directory |
| `--min-fixed-years` | 10 | Minimum valid years for each reference season |
| `--min-swe-coverage` | 0.90 | Minimum annual SWE coverage and fixed-window temperature coverage |
| `--min-rain-coverage` | 0.90 | Minimum rainfall coverage within each window |
| `--self-test` | Off | Run built-in synthetic checks and exit |
| `--max-basins` | 0 (all) | Subset/development limit; use 40 for the examples and omit for the full study |

### Outputs

```text
04_Hydroclimatic_Factors/Output/
├── 01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv
├── 02_Basin_Fixed_Season_Windows_QC.csv
├── 03_Indicator_Completeness_Summary.csv
└── 04_File_Errors.csv
```

| File | Contents |
|---|---|
| `01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv` | 80,237 catchment-water-year rows (1,957 × 41) for a successful full run, with the five main factors, fixed-window variables, snow-season dates, source IDs and diagnostics; primary input to module 05 |
| `02_Basin_Fixed_Season_Windows_QC.csv` | 1,957 catchment-level rows for a successful full run; fixed reference boundaries, valid year counts and cross-water-year clipping diagnostics |
| `03_Indicator_Completeness_Summary.csv` | Valid observations and coverage by indicator |
| `04_File_Errors.csv` | Catchment-level processing errors, if any; a successful run produces only the header |

The full run requires exactly 1,957 distinct catchment CSVs. A successful
40-catchment example run produces 1,640 catchment-water-year rows in file 01
and 40 catchment rows in file 02. The script stops without writing new
analysis tables if any catchment fails processing. The source CSV
provenance is recorded relative to the daily data root.


## 05 — Within-catchment correlations with five hydroclimatic factors

This module reproduces the original Step 2A V3 Spearman correlation analysis
for annual-maximum RoS flood timing identified with the uniform seven-day
response window. It produces correlation data and diagnostic distribution plots,
not the final Figure 3 graphic. Dominant-correlate classification and preparation of the remaining Figure 3
inputs are not included in this analysis-code release.

### Input data and dependencies

Three CSVs are read directly from earlier modules:

| Module | Repository-relative input path |
|---|---|
| 01 | `01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv` |
| 02 | `02_RoS_Timing_Trends/Output/TheilSen_MK趋势_Z校正/统一7天/01_RoS逐流域TheilSen_MK趋势.csv` |
| 04 | `04_Hydroclimatic_Factors/Output/01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv` |

No further daily data or geographical coordinates are needed. Each catchment is
identified using its data source and original basin ID; supported numeric USGS
IDs are normalized to eight digits for matching. Water years are merged within
catchment. The original annual flood ordinal (reference water-year day 1–366)
is retained without replacement by calendar dates. The separate calendar-day
audit may identify discrepancies because the flood ordinal is defined on a
common 366-day reference calendar whereas actual water years differ in length.
Hydroclimatic factor timing follows the original actual-water-year convention
in module 04. The original conventions are retained for reproducibility.

### Analysis

- Select catchments using the module 02 authoritative trend table, with at
  least ten valid annual-maximum flood years by default. Check that the counts
  agree with the module 01 annual table. The study reference sample is 1,215
  catchments: 542 positive slopes, 605 negative slopes and 68 zero slopes.
- For each catchment and each of the five factors, retain pairwise-complete
  annual observations. Require at least ten pairs by default and nonconstant
  variables; otherwise retain a missing estimate and explicit status.
- Calculate Spearman's rho and its nominal two-sided p-value. Compute
  Benjamini–Hochberg adjusted q-values both globally across all estimable
  catchment-factor tests and separately within each of the five factors.
  These tests do not adjust for serial dependence or common temporal trends.
  The correlations are exploratory associations, not evidence of causality.
- Summarize the results by the sign of the authoritative RoS flood timing
  trend and overall. Recompute the Theil–Sen slope from the retained ordinal
  solely for quality control; the trend labels and primary slope values are
  taken from module 02. The diagnostic boxplot uses all estimable
  correlations, not only those with nominal p < 0.05.
- Fixed rainfall centroid columns are retained in the annual matching QC
  output; this script correlates the dynamic-window factors only and does
  not perform the fixed-window or temperature-adjusted partial correlations.

### Run

From the repository root, with the example data:

```bash
python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py
```

With the original full dataset, enforce the study sample counts:

```bash
python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py --strict-original-groups
```

The original optional count checks are retained. Without the strict flags,
other valid inputs can be explored, but the resulting sample may differ from
the manuscript. To supply explicit file paths:

```bash
python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py --annual-csv "01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv" --trend-csv "02_RoS_Timing_Trends/Output/TheilSen_MK趋势_Z校正/统一7天/01_RoS逐流域TheilSen_MK趋势.csv" --factors-csv "04_Hydroclimatic_Factors/Output/01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv" --out-dir "05_Hydroclimatic_Correlations/Output/Step2A_Five_Factors_Spearman_SevenDay" --min-years 10
```

| Argument | Default | Purpose |
|---|---|---|
| `--root` | Repository root resolved from the script | Parent of module directories |
| `--annual-csv` | Module 01 baseline file | Annual-maximum RoS flood timing |
| `--trend-csv` | Module 02 baseline file | Authoritative basin eligibility and trend groups |
| `--factors-csv` | Module 04 annual factor table | Dynamic-window hydroclimatic factors |
| `--out-dir` | Module 05 output subdirectory below | Override output location |
| `--min-years` | 10 | Minimum valid flood years and minimum paired observations for each correlation |
| `--strict-1215` | Off | Require exactly 1,215 eligible catchments |
| `--strict-original-groups` | Off | Require exactly 542 positive, 605 negative and 68 zero trends |
| `--test` | Off | Run built-in tests and exit |

### Outputs

```text
05_Hydroclimatic_Correlations/Output/
└── Step2A_Five_Factors_Spearman_SevenDay/
    ├── 01_Basin_Five_Factors_Spearman_Long.csv
    ├── 02_Basin_Five_Factors_Spearman_Wide.csv
    ├── 03_Spearman_By_Flood_Trend_Group.csv
    ├── 04_Spearman_Overall_Summary.csv
    ├── 05_Basin_WaterYear_Matching_QC.csv
    ├── 06_SevenDay_Basin_Trend_Group_QC.csv
    ├── 07_Five_Factors_Spearman_Distributions.png
    ├── 07_Five_Factors_Spearman_Distributions.pdf
    ├── 08_Original_vs_Recomputed_Slope_Audit.csv
    ├── 09_Calendar_vs_Original_Ordinal_Differences.csv
    └── 10_Ordinal_Outside_Actual_WaterYear.csv
```

| Output | Contents |
|---|---|
| 01 long-format CSV | One row per catchment-factor combination (6,075 rows for 1,215 catchments × five factors, including unestimable correlations); rho, p, global and within-factor q, paired sample size, status and trend group |
| 02 wide-format CSV | One row per catchment, with five sets of correlation fields (rho, p, global q, sample size and status) |
| 03 group-summary CSV | Counts, mean and median rho by factor and RoS flood timing trend direction; nominal p and global q counts |
| 04 overall-summary CSV | Overall counts by factor, including nominal p and global q counts |
| 05 annual matching QC | Joined flood and factor records, calendar and seasonal-window diagnostics |
| 06 basin trend QC | Original and recomputed slopes and trend signs |
| 07 PNG and PDF | Diagnostic boxplots of all estimable correlations |
| 08 slope audit CSV | Differences between original and recalculated Theil–Sen slopes and observation counts |
| 09 calendar audit CSV | Differences between actual calendar-date ordinals and original reference ordinals, including missing-value discrepancies |
| 10 ordinal audit CSV | Original ordinals exceeding the actual water-year length, retained for reference-calendar consistency |

The first two files contain the catchment-level correlation results. The
separate dominant-factor analysis is not included in this release. Manuscript reference checks include nominally significant
melt-season rainfall timing correlations in 560 catchments, with mean rho
0.55, and accumulation-season rainfall timing correlations in 100 catchments,
with mean rho 0.36. These are reference results to be verified with the full
study data, not hard-coded estimates in this module.
