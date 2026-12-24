"""Estimate the temperature sensitivity of annual-maximum RoS flood timing.

Use the uniform seven-day baseline, daily temperature and SWE, and the
original seasonal window definitions to generate the input for manuscript
Figure 2. No figure is drawn by this analysis script.
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import theilslopes

HERE = Path(__file__).resolve().parent
MODULE_DIR = HERE.parent
REPOSITORY_DIR = MODULE_DIR.parent
ROOT = REPOSITORY_DIR / "Data"
DEFAULT_ANNUAL = REPOSITORY_DIR / "01_RoS_Flood_Identification" / "Output" / "按窗口输出" / "07天" / "统一7天" / "04_水文年RoS洪水特征.csv"
OUTPUT_ROOT = MODULE_DIR / "Output"
SOURCES = ("Canada_ERA5MET_Q", "GRDC_ERA5MET_Q", "UNHRUS_ERA5MET_Q", "USGS_ERA5MET_Q")
AREA_FILE = "Information on 1957 natural cold-catchments in the Northern Hemisphere.csv"
ANNUAL_FILE = "04_水文年RoS洪水特征.csv"
YEARS = range(1980, 2021)
DATES = {y: pd.date_range(f"{y-1}-10-01", f"{y}-09-30", freq="D") for y in YEARS}
SOURCE, RAW_ID, YEAR, DAY = "数据来源", "流域ID", "水文年", "年度最大RoS洪峰位置（水文年第几天）"
TARGET_CATCHMENTS = frozenset("""
Canada_05DA009 Canada_07AA002 Canada_07AD002 Canada_07BE001 Canada_08AB001
Canada_08CF003 Canada_08CG001 Canada_08DB001 Canada_08DC006 Canada_08FA002
Canada_08GD004 Canada_08GE002 Canada_08MA001 Canada_08MA003 Canada_08MB005
Canada_08ME023 Canada_08MG005 Canada_08MG013 Canada_09AA006 Canada_09AB001
Canada_09AC001 Canada_09CA002 Canada_09CA004 Canada_09CB001 GRDC_4102100
GRDC_4103600 GRDC_4103602 GRDC_4105310 GRDC_4105450 GRDC_4105820
GRDC_4106500 GRDC_4203300 GRDC_4203330 GRDC_4203335 GRDC_4203850
GRDC_4203901 GRDC_4203910 GRDC_4204010 GRDC_4204900 GRDC_4205100
GRDC_4207300 GRDC_4207305 GRDC_4207750 GRDC_4208734 GRDC_4208870
GRDC_4208920 GRDC_4213030 GRDC_4245100 GRDC_4245550 GRDC_4245650
GRDC_6139840 GRDC_6139960 GRDC_6233710 GRDC_6242100 GRDC_6243110
GRDC_6243245 GRDC_6243400 GRDC_6243850 GRDC_6246160 GRDC_6246161
GRDC_6342900 GRDC_6343500 GRDC_6401130 GRDC_6401200 GRDC_6401440
GRDC_6401500 GRDC_6401610 GRDC_6401703 GRDC_6401800 GRDC_6646800
GRDC_6729125 GRDC_6729132 GRDC_6729450 GRDC_6729455 GRDC_6729595
GRDC_6730501 GRDC_6731020 GRDC_6731120 GRDC_6731196 GRDC_6731575
GRDC_6830511 GRDC_6935310 GRDC_6935530 GRDC_6935535 GRDC_6939510
GRDC_6943150 GRDC_6948110 USGS_15024800 USGS_15041200 USGS_15052500
USGS_15284000 USGS_15292000
""".split())
PERIODS = ("annual", "accumulation", "melt")
TRENDS = {p: f"{p}_temperature_trend_C_per_decade" for p in PERIODS}
SENSITIVITIES = {p: f"{p}_sensitivity_days_per_C" for p in PERIODS}
FLOOD_TREND = "ros_flood_timing_trend_days_per_decade"
PLOT_COLUMNS = ["catchment_id", "latitude", "longitude", FLOOD_TREND,
                *[field for p in PERIODS for field in (SENSITIVITIES[p], TRENDS[p])]]


def read_csv(path, columns=None):
    for encoding in ("utf-8-sig", "gb18030", "cp1252"):
        try:
            return pd.read_csv(path, encoding=encoding, usecols=columns, dtype=str)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"无法读取CSV编码：{path}")


def short_source(source):
    return source.partition("_ERA5MET_Q")[0]


def normalized_id(source, value):
    value = value.strip()
    match = re.fullmatch(r"([0-9]{7,8})(?:\.0+)?", value) if source == SOURCES[-1] else None
    return match[1].zfill(8) if match else value


def read_annual(path):
    fields = [SOURCE, RAW_ID, YEAR, DAY, "窗口方案", "匹配窗口长度（天）"]
    data = read_csv(path, fields)
    if not (data["窗口方案"].str.strip().eq("统一7天")
            & pd.to_numeric(data["匹配窗口长度（天）"], errors="coerce").eq(7)).all():
        raise ValueError("年度洪峰表必须来自统一7天窗口")
    data[SOURCE] = data[SOURCE].str.strip()
    valid_ids = data[RAW_ID].notna() & data[RAW_ID].str.strip().ne("")
    if data.empty or not (valid_ids & data[SOURCE].isin(SOURCES)).all():
        raise ValueError("年度洪峰表为空，或含未知来源或空白流域ID")
    data[RAW_ID] = [normalized_id(s, i) for s, i in zip(data[SOURCE], data[RAW_ID])]
    years = pd.to_numeric(data[YEAR], errors="coerce")
    days = pd.to_numeric(data[DAY], errors="coerce")
    has_day = data[DAY].fillna("").str.strip().ne("")
    if not years.isin(YEARS).all() or (has_day & ~days.isin(range(1, 367))).any():
        raise ValueError("年度洪峰表含无效水文年或洪峰日序")
    data[YEAR], data[DAY] = years.astype(int), days
    if data.duplicated([SOURCE, RAW_ID, YEAR]).any():
        raise ValueError("年度洪峰表在ID标准化后含重复的流域—水文年记录")
    return {key: g.set_index(YEAR)[DAY].reindex(YEARS) for key, g in data.groupby([SOURCE, RAW_ID])}


def list_daily(root):
    files = {}
    for source in SOURCES:
        folder = root / source
        if not folder.is_dir():
            raise FileNotFoundError(f"缺少逐日数据目录：{folder}")
        for path in sorted(folder.glob("*.csv")):
            key = (source, normalized_id(source, path.stem))
            if key in files:
                raise ValueError(f"流域文件ID重复：{files[key]}、{path}")
            files[key] = path
    if not files:
        raise ValueError("四个目录中没有CSV")
    return files


def load_daily(path, swe_zero_tolerance_mm):
    temp, swe = "temperature_2m", "snow_depth_water_equivalent"
    data = read_csv(path, ["date", temp, swe])
    dates = pd.to_datetime(data["date"].str.strip().str.replace("/", "-", regex=False),
                           format="%Y-%m-%d", errors="coerce")
    if dates.isna().any() or dates.duplicated().any():
        raise ValueError("存在无法解析或重复的逐日日期")
    data.index = pd.DatetimeIndex(dates)
    data = data.sort_index()
    k = pd.to_numeric(data[temp], errors="coerce")
    raw_swe_mm = pd.to_numeric(data[swe], errors="coerce") * 1000
    raw_swe_mm = raw_swe_mm.where(np.isfinite(raw_swe_mm))
    small_positive = raw_swe_mm.gt(0) & raw_swe_mm.le(swe_zero_tolerance_mm)
    small_negative = raw_swe_mm.lt(0) & raw_swe_mm.ge(-swe_zero_tolerance_mm)
    invalid_negative = raw_swe_mm.lt(-swe_zero_tolerance_mm)
    corrected_swe = raw_swe_mm.mask(small_positive | small_negative, 0).mask(invalid_negative)
    return pd.DataFrame({"temperature_C": k.where(np.isfinite(k) & k.gt(0)) - 273.15,
                         "SWE_mm": corrected_swe,
                         "swe_raw_positive_to_zero": small_positive,
                         "swe_raw_negative_to_zero": small_negative,
                         "swe_raw_negative_invalid": invalid_negative},
                        index=data.index)


def coordinate_column(table, requested, aliases):
    names = {str(c).strip().casefold(): c for c in table.columns}
    keys = [requested.casefold()] if requested else aliases
    return next((names[x] for x in keys if x in names), None)


def read_coordinates(path, keys, args):
    if not path.is_file():
        if args.coordinates:
            raise FileNotFoundError(f"找不到指定坐标表：{path}")
        print(f"坐标：找不到默认资料表 {path}，经纬度留空。")
        return {}
    table = read_csv(path)
    site = coordinate_column(table, args.coord_id_col, ["catchment_id", "流域id", "station_id", "gage_id"])
    lat = coordinate_column(table, args.lat_col, ["latitude", "lat", "纬度", "lat (deg)", "gauge_lat",
                                                  "gauge latitude", "latitude (°n)", "纬度（°n）"])
    lon = coordinate_column(table, args.lon_col, ["longitude", "lon", "lng", "经度", "lon (deg)",
                                                  "gauge_lon", "gauge longitude", "longitude (°e)", "经度（°e）"])
    source = coordinate_column(table, args.coord_source_col, ["数据来源", "data_source", "source"])
    if not all((site, lat, lon)) or (args.coord_source_col and not source):
        if args.coordinates or any((args.coord_id_col, args.lat_col, args.lon_col, args.coord_source_col)):
            raise ValueError(f"无法识别坐标表的指定字段：{list(table.columns)}")
        print("坐标：默认资料表未找到经纬度列，可用 --coordinates 和列名参数补充。")
        return {}
    # Support source-prefixed IDs; without a source, use only unambiguous cross-dataset matches.
    src_alias = {alias.casefold(): s for s in SOURCES for alias in (s, short_source(s))}
    raw_to_keys = {}
    for key in keys:
        raw_to_keys.setdefault(key[1], set()).add(key)
    records = {}
    for _, row in table.iterrows():
        if pd.isna(row[site]):
            continue
        raw = str(row[site]).strip()
        row_source = str(row[source]).strip().casefold() if source and pd.notna(row[source]) else ""
        src = src_alias.get(row_source)
        if row_source and src is None:
            continue
        if src is None:
            for candidate in SOURCES:
                prefix = short_source(candidate) + "_"
                if raw.casefold().startswith(prefix.casefold()):
                    src, raw = candidate, raw[len(prefix):]
                    break
        if src:
            matched = {(src, normalized_id(src, raw))} & keys
        else:
            matched = (raw_to_keys.get(raw, set())
                       | ({(SOURCES[-1], normalized_id(SOURCES[-1], raw))} & keys))
        if len(matched) != 1:
            continue
        xy = pd.to_numeric(pd.Series([row[lat], row[lon]]), errors="coerce").to_numpy(dtype=float)
        if not (np.isfinite(xy).all() and abs(xy[0]) <= 90 and abs(xy[1]) <= 180):
            continue
        records.setdefault(next(iter(matched)), set()).add(tuple(xy))
    return {key: next(iter(items)) for key, items in records.items() if len(items) == 1}


def complete_mean(values, coverage):
    valid = int(values.notna().sum())
    return (values.mean() if len(values) and valid / len(values) >= coverage else np.nan,
            valid, len(values))


def window_starts(mask, days):
    return np.flatnonzero(np.convolve(mask.astype(int), np.ones(days, dtype=int), mode="valid") == days)


def threshold_windows(swe, threshold, persistence, coverage):
    """返回起点、SWE峰值日、融雪终点的索引及两个窗口的判定状态。"""
    snow = swe.to_numpy(dtype=float)
    fail = (None, None, None)
    if np.isfinite(snow).sum() / len(snow) < coverage:
        return (*fail, "SWE完整度不足", "SWE完整度不足")
    if np.nanmax(snow) < threshold:
        return (*fail, "未达到SWE阈值", "未达到SWE阈值")
    peak = int(np.nanargmax(snow))
    above = window_starts(snow >= threshold, persistence)
    below = window_starts(snow < threshold, persistence)
    last_low = below[below + persistence - 1 < peak]
    first_low_after = below[below > peak]
    after = int(first_low_after[0]) if len(first_low_after) else None
    candidates = above[(above > last_low[-1] + persistence - 1) & (above <= peak)
                       & (above + persistence - 1 < (after if after is not None else len(snow)))] if len(last_low) else []
    start = int(candidates[0]) if len(candidates) else None
    end = after - 1 if after is not None and after - 1 > peak else None
    acc_status = "有效" if start is not None else "未确认累积期起点"
    melt_status = "有效" if end is not None else "未确认非空融雪期"
    if start is not None and not np.isfinite(snow[last_low[-1]:peak+1]).all():
        start, acc_status = None, "累积期或其前置边界SWE缺测"
    if end is not None and not np.isfinite(snow[peak:after+persistence]).all():
        end, melt_status = None, "融雪期或其后置边界SWE缺测"
    return start, peak, end, acc_status, melt_status


def continuous_snow_windows(swe, coverage, baseline=0.0):
    """识别高于SWE基线的最长连续段，终点包含首个回落到基线或以下的日期。"""
    snow = swe.to_numpy(dtype=float)
    if np.isfinite(snow).mean() < coverage:
        return None, None, None, None, "SWE完整度不足", "SWE完整度不足"
    snow_covered = np.isfinite(snow) & (snow > baseline)
    edges = np.diff(np.r_[False, snow_covered, False].astype(int))
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    if not len(starts):
        return None, None, None, None, "无连续积雪期", "无连续积雪期"

    # For ties, use the earliest longest snow segment and earliest maximum SWE date.
    i = int(np.argmax(stops - starts))
    start, stop = int(starts[i]), int(stops[i])
    peak = start + int(np.argmax(snow[start:stop]))
    accumulation_start = start if start > 0 and snow[start-1] <= baseline else None
    melt_end = stop if stop < len(snow) and snow[stop] <= baseline else None
    melt_start = None
    if melt_end is not None:
        declines = np.flatnonzero(np.diff(snow[peak:melt_end+1]) < 0)
        if len(declines):
            melt_start = peak + int(declines[0]) + 1
    acc_missing = "未观测到积雪开始前的零SWE日" if baseline == 0 else "段前未观测到SWE达到或低于基线"
    melt_missing = "未观测到峰值后消融至零SWE" if baseline == 0 else "峰后未观测到SWE回落至基线"
    acc_status = "有效" if accumulation_start is not None else acc_missing
    melt_status = "有效" if melt_start is not None else melt_missing
    return accumulation_start, peak, melt_start, melt_end, acc_status, melt_status


def seasons_by_peak_year(daily, baseline=0.0):
    """在连续日序列上划分积雪段，并以段内首个SWE峰值的水文年归年。"""
    if daily.empty:
        return {}
    full_dates = pd.date_range(daily.index.min(), daily.index.max(), freq="D")
    swe = daily["SWE_mm"].reindex(full_dates)
    snow = swe.to_numpy(dtype=float)
    edges = np.diff(np.r_[False, snow > baseline, False].astype(int))
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    selected = {}
    for start, stop in zip(starts, stops):
        peak_date = full_dates[start + np.argmax(snow[start:stop])]
        year = peak_date.year + int(peak_date.month >= 10)
        length = stop - start
        if year not in YEARS or (year in selected and length <= selected[year][0]):
            continue
        selected[year] = (length, start, stop)

    seasons = {}
    for year, (length, start, stop) in selected.items():
        # Keep adjacent days to distinguish missing observations from observed baseline boundaries.
        segment = swe.iloc[max(0, start-1):min(len(swe), stop+1)]
        *indices, acc_status, melt_status = continuous_snow_windows(segment, coverage=0, baseline=baseline)
        boundaries = [segment.index[idx] if idx is not None else None for idx in indices]
        seasons[year] = (*boundaries, acc_status, melt_status, int(length))
    return seasons


def annual_side_percentile_windows(swe, quantile, coverage):
    """用峰前、峰后两个低分位基线识别本水文年的季节性SWE变化。"""
    snow = swe.to_numpy(dtype=float)
    if np.isfinite(snow).mean() < coverage:
        return None, None, None, None, "SWE完整度不足", "SWE完整度不足", np.nan, np.nan

    peak = int(np.nanargmax(snow))
    before, after = snow[:peak], snow[peak+1:]
    finite_before, finite_after = np.isfinite(before), np.isfinite(after)
    low_before = np.quantile(before[finite_before], quantile) if finite_before.any() else np.nan
    low_after = np.quantile(after[finite_after], quantile) if finite_after.any() else np.nan
    prior_crossings = np.flatnonzero(before <= low_before)
    later_crossings = np.flatnonzero(after <= low_after)
    start = end = melt_start = None
    acc_status = "峰前无可确认的基线交点"
    melt_status = "峰后无可确认的基线交点"
    if len(prior_crossings) and snow[peak] > low_before:
        candidate = int(prior_crossings[-1]) + 1
        if np.isfinite(snow[candidate:peak+1]).all():
            start, acc_status = candidate, "有效"
        else:
            acc_status = "累积期SWE缺测"
    if len(later_crossings) and snow[peak] > low_after:
        candidate = peak + int(later_crossings[0]) + 1
        if np.isfinite(snow[peak:candidate+1]).all():
            decline = np.flatnonzero(np.diff(snow[peak:candidate+1]) < 0)[0]
            melt_start, end, melt_status = peak + int(decline) + 1, candidate, "有效"
        else:
            melt_status = "融雪期SWE缺测"
    return start, peak, melt_start, end, acc_status, melt_status, low_before, low_after


def annual_record(daily, year, args, seasons, baseline, method):
    dates = DATES[year]
    frame = daily.reindex(dates)
    temp, swe = frame["temperature_C"], frame["SWE_mm"]
    snow_segment_days = None
    baseline_before = baseline_after = baseline
    if method == "annual-side-percentile":
        *indices, acc_status, melt_status, baseline_before, baseline_after = annual_side_percentile_windows(
            swe, args.swe_baseline_percentile / 100, args.min_coverage
        )
        start, peak, melt_start, end = [dates[idx] if idx is not None else None for idx in indices]
    elif method in ("continuous", "percentile"):
        if swe.notna().mean() < args.min_coverage:
            default = (None, None, None, None, "SWE完整度不足", "SWE完整度不足", None)
            start, peak, melt_start, end, acc_status, melt_status, snow_segment_days = default
        else:
            default = (None, None, None, None, "无峰值归入本水文年的积雪段", "无峰值归入本水文年的积雪段", None)
            start, peak, melt_start, end, acc_status, melt_status, snow_segment_days = seasons.get(year, default)
    else:
        if method == "water-year":
            *indices, acc_status, melt_status = continuous_snow_windows(swe, args.min_coverage)
        else:
            start, peak, end, acc_status, melt_status = threshold_windows(
                swe, args.swe_threshold_mm, args.persistence_days, args.min_coverage
            )
            indices = (start, peak, peak + 1 if end is not None else None, end)
        start, peak, melt_start, end = [dates[idx] if idx is not None else None for idx in indices]
    result = {"water_year": year, "swe_valid_days": int(swe.notna().sum()),
              "season_method": method,
              "season_baseline_mm": baseline,
              "season_baseline_pre_peak_mm": baseline_before,
              "season_baseline_post_peak_mm": baseline_after,
              "season_baseline_percentile": args.swe_baseline_percentile if method in ("percentile", "annual-side-percentile") else None,
              "swe_days_at_or_below_baseline": int(swe.le(baseline).sum()) if pd.notna(baseline) else None,
              "swe_zero_tolerance_mm": args.swe_zero_tolerance_mm,
              "swe_positive_to_zero_days": int(frame["swe_raw_positive_to_zero"].sum()),
              "swe_negative_to_zero_days": int(frame["swe_raw_negative_to_zero"].sum()),
              "swe_negative_invalid_days": int(frame["swe_raw_negative_invalid"].sum()),
              "snow_segment_days": snow_segment_days,
              "swe_peak_date": peak.strftime("%Y-%m-%d") if peak is not None else "",
              "swe_peak_mm": daily.at[peak, "SWE_mm"] if peak is not None else np.nan}
    periods = {
        "annual": (dates[0], dates[-1], "有效"),
        "accumulation": (start, peak, acc_status),
        "melt": (melt_start, end, melt_status),
    }
    for label, (lo, hi, status) in periods.items():
        valid_window = lo is not None and hi is not None
        if label == "annual":
            values = temp
        else:
            values = (daily["temperature_C"].reindex(pd.date_range(lo, hi, freq="D"))
                      if valid_window else temp.iloc[:0])
        value, n_valid, n_expected = complete_mean(values, args.min_coverage)
        result.update({f"{label}_temperature_C": value,
                       f"{label}_valid_days": n_valid, f"{label}_expected_days": n_expected,
                       f"{label}_start": lo.strftime("%Y-%m-%d") if valid_window else "",
                       f"{label}_end": hi.strftime("%Y-%m-%d") if valid_window else "",
                       f"{label}_status": "气温完整度不足" if valid_window and pd.isna(value) else status})
    return result


def estimate(x, y, minimum):
    pairs = pd.concat([x, y], axis=1).dropna()
    if len(pairs) < minimum:
        return (np.nan, np.nan, np.nan, len(pairs), "有效年份不足")
    x_values, y_values = pairs.iloc[:, 0], pairs.iloc[:, 1]
    if x_values.nunique() < 2:
        return (np.nan, np.nan, np.nan, len(pairs), "自变量恒定")
    fit = theilslopes(y_values, x_values, alpha=0.95)
    return (fit[0], fit[2], fit[3], len(pairs), "有效")


def result_rows(key, raw_id, annual, coords, minimum, met_status):
    source, identifier = key
    catchment = f"{short_source(source)}_{identifier}"
    lat, lon = coords.get(key, (np.nan, np.nan))
    identity = {"catchment_id": catchment, "source": source, "original_id": raw_id}
    main = {"catchment_id": catchment, "latitude": lat, "longitude": lon}
    years, flood_days = annual["water_year"], annual["flood_day_of_water_year"]
    flood_fit = estimate(years, flood_days, minimum)
    main[FLOOD_TREND] = 10 * flood_fit[0]
    checks = []
    for period in PERIODS:
        temperatures = annual[f"{period}_temperature_C"]
        sensitivity, lower, upper, n, status = estimate(temperatures, flood_days, minimum)
        temp_fit = estimate(years, temperatures, minimum)
        main[SENSITIVITIES[period]] = sensitivity
        main[TRENDS[period]] = 10 * temp_fit[0]
        paired = temperatures.notna() & flood_days.notna()
        checks.append({
            **identity, "period": period, "meteorology_file_status": met_status,
            "season_method": annual["season_method"].iat[0],
            "coordinate_matched": key in coords, "n_temperature_years": temp_fit[3],
            "n_flood_years": flood_fit[3], "n_paired_years": n,
            "first_paired_year": years[paired].min(), "last_paired_year": years[paired].max(),
            "n_distinct_paired_temperatures": temperatures[paired].nunique(),
            "sensitivity_days_per_C": sensitivity, "sensitivity_ci95_low": lower,
            "sensitivity_ci95_high": upper, "sensitivity_status": status,
            "temperature_trend_status": temp_fit[4], "flood_trend_status": flood_fit[4],
            "paired_temperature_trend_C_per_decade": 10 * estimate(years[paired], temperatures[paired], minimum)[0],
            "paired_flood_trend_days_per_decade": 10 * estimate(years[paired], flood_days[paired], minimum)[0],
        })
    return main, checks, annual.assign(**identity)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="Root directory containing the four daily-data source folders")
    parser.add_argument("--annual", type=Path, help="Module 01 uniform seven-day annual-maximum peak table")
    parser.add_argument("--coordinates", type=Path, help="Catchment coordinates CSV")
    parser.add_argument("--coord-id-col", help="Catchment ID column in the coordinate table")
    parser.add_argument("--coord-source-col", help="Source column in the coordinate table")
    parser.add_argument("--lat-col", help="Latitude column in the coordinate table")
    parser.add_argument("--lon-col", help="Longitude column in the coordinate table")
    parser.add_argument("--output", type=Path, help="Override the module output directory")
    parser.add_argument("--min-years", type=int, default=10, help="Minimum available years for a fit (default: 10)")
    parser.add_argument("--min-coverage", type=float, default=0.90, help="Minimum daily coverage fraction within each period (default: 0.90)")
    parser.add_argument("--season-method", choices=("continuous", "percentile", "targeted-percentile", "water-year", "threshold"),
                        default="targeted-percentile",
                        help="Default: percentile rule for the 92 listed catchments; continuous zero-SWE rule for the others")
    parser.add_argument("--target-baseline", choices=("study", "water-year"), default="water-year",
                        help="Targeted mode: separate pre/post-peak percentiles by water year (default), or full-study percentile")
    parser.add_argument("--swe-baseline-percentile", type=float, default=5.0,
                        help="SWE percentile used by percentile-based modes (default: 5)")
    # Original files use very small negative SWE values (around 1e-25 m) for snow-free conditions.
    parser.add_argument("--swe-zero-tolerance-mm", type=float, default=1e-9,
                        help="Treat SWE absolute values at or below this tolerance as zero (default: 1e-9 mm)")
    parser.add_argument("--swe-threshold-mm", type=float, default=10.0,
                        help="SWE threshold for threshold method (default: 10 mm)")
    parser.add_argument("--persistence-days", type=int, default=5,
                        help="Persistence days for threshold method (default: 5)")
    args = parser.parse_args()
    if not (3 <= args.min_years <= len(YEARS) and 0 < args.min_coverage <= 1
            and 0 <= args.swe_baseline_percentile < 100
            and np.isfinite(args.swe_zero_tolerance_mm) and args.swe_zero_tolerance_mm >= 0
            and np.isfinite(args.swe_threshold_mm) and args.swe_threshold_mm > 0
            and 1 <= args.persistence_days <= 30):
        parser.error("Check the allowed ranges for minimum years, coverage, SWE percentile, zero tolerance, threshold and persistence.")
    annual_path = args.annual or DEFAULT_ANNUAL
    season_label = {"continuous": "跨水文年连续积雪期", "water-year": "连续积雪期", "threshold": "SWE阈值",
                    "percentile": f"跨水文年SWE_P{args.swe_baseline_percentile:g}",
                    "targeted-percentile": f"定向92流域_{args.target_baseline}_SWE_P{args.swe_baseline_percentile:g}"}
    default_output = f"RoS气温敏感度_Fig2数据_{season_label[args.season_method]}"
    default_output += f"_零容差{args.swe_zero_tolerance_mm:g}mm"
    output = args.output or OUTPUT_ROOT / default_output
    try:
        events = read_annual(annual_path)
        files = list_daily(args.root)
        keys = set(events) | set(files)
        coords = read_coordinates(args.coordinates or args.root / AREA_FILE, keys, args)
        print(f"输入：逐日文件 {len(files)}；年度洪峰表流域 {len(events)}；"
              f"两者匹配 {len(set(files) & set(events))}；可配坐标 {len(coords)}。", flush=True)
        empty_days = pd.Series(np.nan, index=YEARS)
        empty_met = pd.DataFrame(columns=["temperature_C", "SWE_mm", "swe_raw_positive_to_zero",
                                          "swe_raw_negative_to_zero", "swe_raw_negative_invalid"],
                                 dtype=float)
        main_rows, checks, annual_tables = [], [], []
        matched_targets = 0
        for i, key in enumerate(sorted(keys), 1):
            path = files.get(key)
            met = load_daily(path, args.swe_zero_tolerance_mm) if path else empty_met
            study = met.loc[DATES[1980][0]:DATES[2020][-1]] if not met.empty else met
            status = "无逐日文件" if path is None else ("无研究期逐日记录" if study.empty else "已读取")
            method = args.season_method
            if method == "targeted-percentile":
                catchment = f"{short_source(key[0])}_{key[1]}"
                if catchment in TARGET_CATCHMENTS:
                    matched_targets += 1
                    method = "percentile" if args.target_baseline == "study" else "annual-side-percentile"
                else:
                    method = "continuous"
            if method == "percentile":
                baseline = study["SWE_mm"].quantile(args.swe_baseline_percentile / 100)
            else:
                baseline = 0.0 if method in ("continuous", "water-year") else np.nan
            seasons = (seasons_by_peak_year(met, baseline)
                       if method in ("continuous", "percentile") and pd.notna(baseline) else {})
            annual = pd.DataFrame(annual_record(met, year, args, seasons, baseline, method) for year in YEARS)
            annual["flood_day_of_water_year"] = events.get(key, empty_days).to_numpy()
            annual["annual_flood_table_matched"] = key in events
            summary, diagnostics, details = result_rows(key, path.stem if path else key[1], annual,
                                                        coords, args.min_years, status)
            main_rows.append(summary)
            checks.extend(diagnostics)
            annual_tables.append(details)
            if i % 100 == 0 or i == len(keys):
                print(f"已处理 {i}/{len(keys)} 个流域。", flush=True)
        main_table = pd.DataFrame(main_rows, columns=PLOT_COLUMNS)
        output.mkdir(parents=True, exist_ok=True)
        for name, table in {
            "01_Fig2_逐流域出图数据.csv": main_table,
            "02_逐流域估计核查.csv": pd.DataFrame(checks),
            "03_逐水文年气温与SWE核查.csv": pd.concat(annual_tables, ignore_index=True),
        }.items():
            table.to_csv(output / name, index=False, encoding="utf-8-sig", float_format="%.12g")
        print("可估计逐流域气温敏感度：", main_table[list(SENSITIVITIES.values())].notna().sum().to_dict())
        if args.season_method == "targeted-percentile":
            target = main_table.loc[main_table["catchment_id"].isin(TARGET_CATCHMENTS)]
            valid = target[[SENSITIVITIES["accumulation"], SENSITIVITIES["melt"]]].notna()
            print(f"定向名单匹配：{matched_targets}/{len(TARGET_CATCHMENTS)}。"
                  f"其中积雪累积期可估计：{valid.iloc[:,0].sum()}，"
                  f"融雪期可估计：{valid.iloc[:,1].sum()}，两项均可估计：{valid.all(axis=1).sum()}。")
        print(f"结果目录：{output}")
    except (OSError, ValueError) as error:
        parser.exit(2, f"分析失败：{error}\n")


if __name__ == "__main__":
    main()

