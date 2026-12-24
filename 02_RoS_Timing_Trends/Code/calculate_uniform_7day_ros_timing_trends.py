"""Uniform seven-day annual-maximum RoS flood timing trends.

Compute catchment-level Theil–Sen slopes and continuity-corrected,
two-sided Mann–Kendall tests using the baseline output of module 01.
Legacy input and output field names are retained for downstream analyses.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, norm, theilslopes

HERE = Path(__file__).resolve().parent
MODULE_DIR = HERE.parent
REPOSITORY_DIR = MODULE_DIR.parent
DEFAULT_FOLDER = REPOSITORY_DIR / "01_RoS_Flood_Identification" / "Output" / "按窗口输出" / "07天" / "统一7天"
DEFAULT_OUTPUT = MODULE_DIR / "Output" / "TheilSen_MK趋势_Z校正" / "统一7天"
ANNUAL_FILE = "04_水文年RoS洪水特征.csv"
FEATURE_FILE = "07_流域RoS洪水特征汇总.csv"
OUT_FILE = "01_RoS逐流域TheilSen_MK趋势.csv"
KEYS = ["数据来源", "流域ID"]
MATCH = ["数据来源", "_匹配ID"]
AREA = "流域面积（km²）"
GROUP = "面积分组"
SCHEME, WINDOW = "窗口方案", "匹配窗口长度（天）"
YEAR, DAY = "水文年", "年度最大RoS洪峰位置（水文年第几天）"
COUNT = "RoS洪水总次数（次）"
FLOOD_YEARS = "至少发生一次RoS洪水的水文年数（年）"
N = "用于趋势分析的水文年数"
SEN = "Theil–Sen趋势斜率（天/十年）"
LO, HI = "Sen斜率95%区间下限（天/十年）", "Sen斜率95%区间上限（天/十年）"
TAU = "MK Kendall tau-b"
S, VAR_S = "MK统计量S", "MK统计量方差Var(S)"
Z, ABS_Z = "MK标准化Z值（连续性校正）", "MK标准化Z绝对值"
P, P_PREVIOUS = "MK双侧p值（连续性校正）", "MK双侧p值（上一版Kendall tau口径）"
LEVEL = "MK显著性水平（按校正双侧p值）"
DIRECTION, MK_DIRECTION = "Sen斜率方向", "MK趋势方向"
SIG = "MK名义显著性（校正双侧p≤0.05）"
STATUS = "计算状态"

TREND_FIELDS = {
    N: "04年度表内有已识别年度最大RoS洪峰日期的水文年数，未检出或缺测的年份不插补",
    SEN: "全部两两年份的日期差除以实际年份差，取斜率中位数后乘以10。正数推迟，负数提前",
    LO: "Theil–Sen斜率的名义95%置信区间下限",
    HI: "Theil–Sen斜率的名义95%置信区间上限",
    DIRECTION: "按Sen斜率的符号标记提前或推迟，斜率恰为0则标记零斜率",
    TAU: "洪峰日序与水文年的Kendall tau-b，年份互不重复",
    S: "水文年按时间升序排列，对所有成对年份累加洪峰日期差的符号。至少3年才计算",
    VAR_S: "独立观测假设下S的方差，对相同洪峰日期的并列进行修正",
    Z: "连续性校正后的标准化统计量。S为正时用(S−1)/sqrt(Var(S))，S为负时用(S+1)/sqrt(Var(S))，S为零时记0。n<8时留空",
    ABS_Z: "标准化Z值的绝对值，用于双侧显著性判断。n<8时留空",
    P: "用连续性校正后的Z计算双侧p=2×标准正态分布的上尾概率(|Z|)。n<8时留空。未校正年际自相关和多重比较",
    P_PREVIOUS: "上一版SciPy Kendall tau双侧p值，无并列值时在适用样本量下用精确检验，有并列值时用并列修正的正态近似。仅供对照",
    LEVEL: "按校正后的精确p值分为99%（p≤0.01）、95%（0.01<p≤0.05）、90%（0.05<p≤0.10）和未达90%（p>0.10）",
    MK_DIRECTION: "按Kendall tau-b的符号判断单调趋势方向，可与Sen斜率符号分别查看",
    SIG: "校正双侧p≤0.05记为是，大于0.05记为否，n<8时留空",
    STATUS: "逐流域计算状态。日期完全相同时按惯例记斜率0和p=1，tau和退化区间留空",
}


def read_input(path, fields, numeric):
    table = pd.read_csv(path, usecols=fields, dtype=str, encoding="utf-8-sig", keep_default_na=False)
    for field in fields:
        table[field] = table[field].str.strip()
    if table.empty or table[KEYS].eq("").any().any():
        raise ValueError(f"{path} 为空或含空白数据来源/流域ID")

    # Preserve original IDs in output; zero-pad USGS numeric IDs for matching only.
    raw = table["流域ID"]
    digits = raw.str.extract(r"^([0-9]{1,8})(?:\.0+)?$", expand=False)
    usgs = table["数据来源"].eq("USGS_ERA5MET_Q") & digits.notna()
    table["_匹配ID"] = raw.where(~usgs, digits.str.zfill(8))

    for field in numeric:
        values = pd.to_numeric(table[field], errors="coerce")
        if (table[field].ne("") & ~np.isfinite(values)).any():
            raise ValueError(f"{path} 的“{field}”有无效数值")
        table[field] = values
    if not (table[SCHEME].eq("统一7天") & table[WINDOW].eq(7)).all():
        raise ValueError(f"{path} 不是统一7天方案的结果")
    return table


def direction(value):
    if value > 0:
        return "推迟"
    if value < 0:
        return "提前"
    return "零趋势"


def mk_statistics(days):
    n = len(days)
    i, j = np.triu_indices(n, k=1)
    score = int(np.sign(days[j] - days[i]).sum())
    _, counts = np.unique(days, return_counts=True)
    tie_term = np.sum(counts * (counts - 1) * (2 * counts + 5))
    variance = (n * (n - 1) * (2 * n + 5) - tie_term) / 18
    record = {S: score, VAR_S: variance}
    if n < 8:
        return record

    z = 0.0 if score == 0 else (score - np.sign(score)) / np.sqrt(variance)
    pvalue = 2 * norm.sf(abs(z))
    if pvalue <= 0.01:
        level = "99%"
    elif pvalue <= 0.05:
        level = "95%"
    elif pvalue <= 0.10:
        level = "90%"
    else:
        level = "未达90%"
    return {**record, Z: z, ABS_Z: abs(z), P: pvalue, LEVEL: level, SIG: "是" if pvalue <= 0.05 else "否"}


def fit_trend(years, days):
    result = {N: len(years), STATUS: "有洪峰日期的水文年不足3年"}
    if len(years) < 3:
        return result

    mk = mk_statistics(days)
    if np.ptp(days) == 0:
        return {N: len(years), SEN: 0.0, DIRECTION: "零斜率", P_PREVIOUS: 1.0,
                MK_DIRECTION: "零趋势", STATUS: "洪峰日期完全相同", **mk}
    slope, _, lower, upper = theilslopes(days, years, alpha=0.95)
    tau, previous_p = kendalltau(years, days, method="auto")  # Default two-sided test for compatibility with older SciPy.
    return {
        N: len(years), SEN: 10 * slope, LO: 10 * lower, HI: 10 * upper,
        DIRECTION: direction(slope) if slope != 0 else "零斜率", TAU: tau,
        P_PREVIOUS: previous_p, MK_DIRECTION: direction(mk[S]), STATUS: "已计算", **mk,
    }


def analyze(annual_path, feature_path):
    base = [*KEYS, GROUP, SCHEME, WINDOW]
    annual = read_input(annual_path, [*base, YEAR, DAY], [WINDOW, YEAR, DAY])
    features = read_input(feature_path, [*base, AREA, COUNT, FLOOD_YEARS], [WINDOW, AREA, COUNT, FLOOD_YEARS])
    if not annual[YEAR].isin(range(1980, 2021)).all() or not annual[DAY].dropna().isin(range(1, 367)).all():
        raise ValueError("04年度表包含无效的水文年或洪峰日序")
    if annual.duplicated([*MATCH, YEAR]).any() or features.duplicated(MATCH).any():
        raise ValueError("04年度表或07特征表在统一匹配ID后含重复记录，请检查流域ID")
    for field, lower, upper in ((COUNT, 0, float("inf")), (FLOOD_YEARS, 0, 41)):
        counts = features[field].dropna()
        if not (counts.between(lower, upper) & counts.mod(1).eq(0)).all():
            raise ValueError(f"07特征表的“{field}”超出范围或为非整数")

    observed_keys = pd.MultiIndex.from_frame(annual[MATCH].drop_duplicates())
    features = features.set_index(MATCH)
    missing = features.index.difference(observed_keys)
    extra = observed_keys.difference(features.index)
    if len(missing) or len(extra):
        raise ValueError(f"04与07的流域名单不一致：仅07表{len(missing)}个，仅04表{len(extra)}个。"
                         f"示例：{list(missing[:3])} / {list(extra[:3])}。请检查两表是否来自同一次01运行")

    records = []
    for key, basin in annual.groupby(MATCH, sort=False):
        feature = features.loc[key]
        if not basin[GROUP].eq(feature[GROUP]).all():
            raise ValueError(f"{key} 在两表中的面积分组不一致")
        available = basin.dropna(subset=[DAY]).sort_values(YEAR)
        n = len(available)
        if pd.notna(feature[FLOOD_YEARS]) and feature[FLOOD_YEARS] != n:
            raise ValueError(f"{key} 的年度表有{n}个洪峰年，07表记录为{feature[FLOOD_YEARS]}年")
        if (n > 0 and pd.isna(feature[COUNT])) or (pd.notna(feature[COUNT]) and feature[COUNT] < n):
            raise ValueError(f"{key} 的07表事件总次数缺失或小于洪峰年数，请核对输入")
        record = {KEYS[0]: key[0], **feature.to_dict()}
        record.update(fit_trend(available[YEAR].to_numpy(dtype=float), available[DAY].to_numpy(dtype=float)))
        records.append(record)

    columns = [*KEYS, AREA, GROUP, SCHEME, WINDOW, COUNT, FLOOD_YEARS, *TREND_FIELDS]
    results = pd.DataFrame(records).reindex(columns=columns)
    for field in (COUNT, FLOOD_YEARS, N, S):
        results[field] = results[field].astype("Int64")
    return results


def summarize(results, minimum):
    rows = []
    for label, sample in (("全部流域", results), ("小流域", results.loc[results[GROUP].eq("小流域")]),
                          ("中流域", results.loc[results[GROUP].eq("中流域")]),
                          ("大流域", results.loc[results[GROUP].eq("大流域")])):
        cohort = sample.loc[sample[N].ge(minimum) & sample[SEN].notna()]
        sig = cohort[P].le(0.05)
        rows.append({
            "范围": label, "趋势汇总最低水文年数": minimum, "全部流域数": len(sample), "纳入趋势汇总流域数": len(cohort),
            "有校正MK检验的流域数": int(cohort[P].notna().sum()),
            "Sen正斜率流域数": int(cohort[SEN].gt(0).sum()), "Sen负斜率流域数": int(cohort[SEN].lt(0).sum()),
            "Sen零斜率流域数": int(cohort[SEN].eq(0).sum()),
            "MK显著推迟流域数": int((sig & cohort[MK_DIRECTION].eq("推迟")).sum()),
            "MK显著提前流域数": int((sig & cohort[MK_DIRECTION].eq("提前")).sum()),
            "Sen斜率中位数（天/十年）": cohort[SEN].median() if len(cohort) else np.nan,
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annual", type=Path, default=DEFAULT_FOLDER / ANNUAL_FILE,
                        help="Annual characteristics CSV from module 01 (uniform seven days)")
    parser.add_argument("--features", type=Path,
                        help="Catchment characteristics CSV; defaults to the annual CSV directory")
    parser.add_argument("--output", type=Path,
                        help="Output directory; defaults to the trend module's baseline output folder")
    parser.add_argument("--min-years", type=int, default=10,
                        help="Minimum water years with a detected flood for summary inclusion (default: 10)")
    args = parser.parse_args()
    if not 3 <= args.min_years <= 41:
        parser.error("--min-years must be between 3 and 41")

    try:
        features = args.features or args.annual.parent / FEATURE_FILE
        results = analyze(args.annual, features)
        output = args.output or DEFAULT_OUTPUT
        output.mkdir(parents=True, exist_ok=True)
        summary = summarize(results, args.min_years)
        definitions = {
            COUNT: "07流域特征汇总表的全研究期去重RoS洪水事件数，同一年可以有多场。空白表示缺少有效统计",
            FLOOD_YEARS: "07表中至少有一次RoS洪水的不同水文年数，每年最多计一次。空白表示缺少有效统计",
            **TREND_FIELDS,
        }
        tables = {
            OUT_FILE: results, "02_TheilSen_MK趋势汇总.csv": summary,
            "03_趋势及洪水计数字段说明.csv": pd.DataFrame(definitions.items(), columns=["字段", "含义"]),
        }
        for name, table in tables.items():
            table.to_csv(output / name, encoding="utf-8-sig", index=False, float_format="%.12g")
        print(summary.to_string(index=False, na_rep="—"))
        print(f"Saved {len(results)} catchments to {output}")
    except (OSError, ValueError) as error:
        parser.exit(2, f"分析失败：{error}\n")


if __name__ == "__main__":
    main()
