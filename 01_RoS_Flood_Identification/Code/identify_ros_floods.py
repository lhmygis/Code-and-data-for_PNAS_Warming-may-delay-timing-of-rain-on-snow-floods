"""Identify rain-on-snow floods and assess response-window sensitivity.

Python 3.9+; requires numpy, pandas and scipy.
Default inputs are in the repository Data directory; outputs are written
to this module's Output directory. See the repository README.
The original scientific calculations and legacy Chinese output schemas
are retained to preserve compatibility with subsequent analyses.
"""
import argparse
import csv
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress

HERE = Path(__file__).resolve().parent
MODULE_DIR = HERE.parent
REPOSITORY_DIR = MODULE_DIR.parent
ROOT = REPOSITORY_DIR / "Data"
OUTPUT = MODULE_DIR / "Output"
SOURCES = ("Canada_ERA5MET_Q", "GRDC_ERA5MET_Q", "UNHRUS_ERA5MET_Q", "USGS_ERA5MET_Q")
AREA_NAME = "Information on 1957 natural cold-catchments in the Northern Hemisphere.csv"
STUDY_START, STUDY_END = pd.Timestamp("1979-10-01"), pd.Timestamp("2020-09-30")
DATES = pd.date_range("1979-01-01", "2020-12-30", freq="D")
FIRST, LAST = DATES.get_loc(STUDY_START), DATES.get_loc(STUDY_END)
YEAR = DATES.year.to_numpy() + (DATES.month.to_numpy() >= 10)
YEARS = range(1980, 2021)
YEAR_SLICES = {y: slice(np.searchsorted(YEAR, y), np.searchsorted(YEAR, y, side="right")) for y in YEARS}
SCHEMES = ("统一7天", "分组短窗口", "分组中窗口", "分组长窗口")
WINDOWS = ((7, 5, 6, 7), (7, 6, 7, 8), (7, 7, 8, 9))
GROUPS = ("小流域", "中流域", "大流域")
FLOW_MIN_DAYS = 10 * 365
RAIN_MIN_MM, SWE_MIN_MM = 10.0, 10.0

# Retain legacy Chinese headers and field descriptions for downstream compatibility.
# Blank values indicate unavailable or inapplicable estimates.
BASE = {
    "source": ("数据来源", "逐日流量文件所在的来源目录"),
    "id": ("流域ID", "CSV 文件名去掉扩展名。与数据来源一起标识流域"),
    "area": ("流域面积（km²）", "来自面积表的 Area (km2)"),
    "group": ("面积分组", "小流域100–1000，中流域>1000–10000，大流域>10000–100000 km²"),
}
SCEN = {
    "scheme": ("窗口方案", "统一7天、分组短窗口、分组中窗口或分组长窗口"),
    "window": ("匹配窗口长度（天）", "每个候选RoS日后允许匹配的最大时滞；整个过程的搜索范围可更长"),
}
EP = {
    "episode": ("RoS过程ID", "流域内以连续RoS过程首日标识"),
    "start": ("RoS过程首日", "首个连续达标日"),
    "end": ("RoS过程末日", "最后一个连续达标日"),
}
ANNUAL = {
    "year": ("水文年", "用结束年份标记。1980表示1979-10-01至1980-09-30"),
    "year_q_pct": ("水文年流量完整度（%）", "该水文年有效流量天数除以日历天数再乘100"),
    "year_met_pct": ("水文年气象完整度（%）", "该水文年降雨与SWE均有效的天数百分比"),
    "ante_met_pct": ("含前置搜索期气象完整度（%）", "该水文年与年初前W日合计的降雨与SWE共同有效天数百分比"),
    "uncertain_windows": ("受缺测影响的相关搜索窗口数", "与该水文年相交且可能改变选峰的RoS过程窗口数"),
    "observed_count": ("水文年已识别洪峰数（次）", "按洪峰日期归年并去重。可能在资料不足的年份仍观察到个别事件"),
    "annual_count": ("水文年RoS洪水次数（次）", "仅对通过年度覆盖筛选的年份填值。0表示该可判定年份无匹配洪峰"),
    "frequency_ok": ("通过年度覆盖筛选", "是表示流量与含前置期气象覆盖达标，且相关搜索窗口未受缺测影响。用于覆盖筛选频率，不作为趋势回归的排除条件"),
    "annual_peak_date": ("年度最大RoS洪峰日期", "该年已识别RoS洪峰中流量最大者的日期。同值取最早日期"),
    "annual_q": ("年度最大RoS洪峰流量（原始单位）", "对应日期的streamflow，未转换单位"),
    "annual_doy": ("年度最大RoS洪峰位置（水文年第几天）", "10月1日为1，统一用含2月29日的参考水文年对齐同月同日"),
}
COMPARISON = {
    "ref_date": ("统一7天洪峰日期", "参照方案实际计入的洪峰日期"),
    "ref_q": ("统一7天洪峰流量（原始单位）", "参照方案实际计入的洪峰流量"),
    "ref_status": ("统一7天匹配状态", "可追溯至逐场匹配表中的参照方案状态"),
    "date": ("分组方案洪峰日期", "当前分组方案实际计入的洪峰日期"),
    "q": ("分组方案洪峰流量（原始单位）", "当前分组方案实际计入的洪峰流量"),
    "status": ("分组方案匹配状态", "可追溯至逐场匹配表中的分组方案状态"),
    "category": ("相对统一7天的变化类别", "同一峰、换峰、新增、移除、均未匹配或无法比较。窗口有缺测时列为无法比较"),
    "delta": ("相对统一7天的洪峰日期变化（天）", "分组方案日期减参照日期。正值较晚，负值较早，0表示同一日期"),
}
SCHEMAS = {
    "01_流域数据核查": {**BASE,
        "p90": ("全期日流量P90（原始单位）", "原始记录期全部有效日流量的第90百分位，线性插值。少于3650个有效日留空"),
        "raw_q_days": ("原始记录期有效流量天数", "1979-01-01至2020-12-30有限且非负的流量天数"),
        "study_q_days": ("研究期有效流量天数", "1979-10-01至2020-09-30有效流量天数"),
        "study_q_pct": ("研究期流量观测完整度（%）", "研究期有效流量天数除以研究期日历天数再乘100"),
        "study_met_days": ("研究期有效气象天数", "研究期降雨与SWE均有效的天数"),
        "ros_days": ("研究期候选RoS日数", "研究期日降雨≥10 mm且SWE≥10 mm的日数"),
        "ros_episodes": ("与研究期相交的RoS过程数", "与研究期至少有一个候选日重合的连续RoS过程数"),
        "raw_area_table_id": ("面积表原始ID", "面积表中实际使用的原始Catchment_ID，空白表示未找到对应ID"),
        "area_table_id": ("面积表匹配ID", "用于与流域文件名匹配的面积表ID。USGS补零匹配时显示补零后的八位ID"),
        "area_match_method": ("面积匹配方式", "先按原始ID匹配。USGS八位纯数字ID以0开头且未精确匹配时，查找面积表中补零后与之相同的七位ID"),
        "area_status": ("面积核查状态", "匹配成功、未匹配面积、面积缺失或无效、同一ID有冲突面积、面积超出分组范围"),
        "id_reused": ("流域ID是否在多个来源重复", "是表示需联合使用来源和ID辨识。面积表按ID关联"),
        "input_status": ("数据处理状态", "可处理、有效流量天数不足、气象数据全缺或读取失败"),
        "detail": ("数据核查说明", "读取失败或日期问题等细节。空值表示无附加说明"),
    },
    "02_RoS过程洪峰匹配": {**BASE, **SCEN, **EP,
        "duration": ("RoS过程持续天数", "包含首日和末日的连续候选日天数"),
        "met_edge_gap": ("RoS过程邻日气象缺测", "是表示首日前一日或末日后一日无法判定RoS，过程边界可能被缺测截断"),
        "search_start": ("搜索首日", "过程首日加1天"),
        "search_end": ("搜索末日", "过程末日加方案窗口天数"),
        "search_q_days": ("搜索窗口有效流量天数", "搜索首日至末日中有效流量天数"),
        "search_q_pct": ("搜索窗口流量完整度（%）", "有效流量天数占搜索日历天数的比例"),
        "uncertain": ("搜索存在可能影响选峰的缺测", "是表示窗口内流量缺测、候选峰因邻日缺测不能确认，或候选RoS过程可能被气象缺测截断"),
        "candidate_date": ("去重前选中洪峰日期", "窗口内高于P90且流量最大的局部峰日期，同值取最早"),
        "candidate_q": ("去重前选中洪峰流量（原始单位）", "去重前所选日期的流量"),
        "peak_date": ("计入统计的洪峰日期", "解决重复归属后且在研究期内的峰值日期"),
        "peak_q": ("计入统计的洪峰流量（原始单位）", "计入日期对应的streamflow"),
        "ros_date": ("最近合格前置RoS日", "同一过程中距所选峰最近且严格早于峰日的合格RoS日。冲突记录也保留"),
        "lag": ("洪峰距匹配RoS日的时滞（天）", "去重前所选峰日期减最近合格RoS日。取1至窗口上限"),
        "onset_lag": ("洪峰距RoS过程首日的时滞（天）", "去重前所选峰日期减过程首日。可大于设定窗口"),
        "peak_year": ("洪峰所属水文年", "用最终计入统计的洪峰日期归年。未计入时留空"),
        "winner": ("重复洪峰归属的RoS过程ID", "多个过程选中同一峰时，记录最近前置RoS日所在过程ID"),
        "status": ("匹配状态", "匹配成功、缺测下匹配成功、无合格洪峰、缺测无法判定、重复洪峰归给其他过程、所选洪峰在研究期外或数据不足"),
    },
    "03_相对统一7天的窗口比较": {**BASE, **SCEN, **EP, **COMPARISON},
    "04_水文年RoS洪水特征": {**BASE, **SCEN, **ANNUAL},
    "05_逐流域发生时间趋势": {**BASE, **SCEN,
        "n": ("纳入趋势分析的水文年数", "有已识别的年度最大RoS洪峰日期的水文年数，即至少检出一次RoS洪水的水文年数。达到最小年数时用于回归"),
        "low_coverage_n": ("趋势样本中未通过年度覆盖筛选的水文年数", "有已识别的年度最大RoS洪峰日期但未通过年度覆盖筛选的水文年数，可用于判断缺测对趋势解读的影响"),
        "slope": ("发生时间趋势（天/十年）", "直接以原始年度最大RoS洪峰的水文年内位置为因变量、水文年为自变量做OLS。负值提前，正值推迟"),
        "p": ("斜率t检验p值（双侧）", "普通OLS双侧斜率t检验，自由度为有效年份数减2。未做多重检验校正；日期恒定时记1"),
        "significance": ("显著性水平（双侧t检验）", "***为p≤0.001，**为0.001<p≤0.01，*为0.01<p≤0.05，不显著为p>0.05。无有效p值时为无法检验"),
        "direction": ("趋势方向", "提前、推迟、不变或无法估计"),
        "paired_n": ("与统一7天共有的可用水文年数", "两方案均有已识别的年度最大RoS洪峰日期的水文年数"),
        "paired_delta": ("共有年份中相对统一7天的斜率变化（天/十年）", "用共有年份分别拟合两方案，分组方案斜率减参照斜率"),
        "reversal": ("共有年份中趋势方向是否反转", "仅在两方案均可拟合时判断。提前转推迟或推迟转提前记为是"),
        "status": ("趋势计算状态", "已估计或有效水文年不足。最小有效年数由运行参数指定"),
    },
    "06_窗口敏感性分组汇总": {
        "group": BASE["group"], **SCEN,
        "basins": ("流域数", "该面积组参加该方案汇总的流域数"),
        "floods": ("已识别洪峰总数（次）", "所有流域研究期匹配洪峰次数之和"),
        "added": ("新增匹配过程数", "与统一7天方案可比较且本方案有峰、参照无峰的过程数"),
        "removed": ("移除匹配过程数", "与统一7天方案可比较且本方案无峰、参照有峰的过程数"),
        "changed": ("换峰过程数", "与统一7天方案可比较但两者洪峰日期不同的过程数"),
        "uncomparable": ("无法比较过程数", "至少一个方案存在可能影响选峰的缺测或数据不足的过程数"),
        "median_date_delta": ("换峰日期变化中位数（天）", "仅对换峰过程计算。正值偏晚，负值偏早"),
        "trend_n": ("可估计趋势的流域数", "有年度最大RoS洪峰发生时间回归结果"),
        "early": ("趋势提前的流域数", "回归斜率小于0"),
        "late": ("趋势推迟的流域数", "回归斜率大于0"),
        "early_sig": ("趋势提前且t检验p值≤0.05的流域数", "按未经多重检验校正的逐流域双侧t检验p值计数"),
        "late_sig": ("趋势推迟且t检验p值≤0.05的流域数", "按未经多重检验校正的逐流域双侧t检验p值计数"),
        "paired_n": ("可与统一7天配对估计趋势的流域数", "两方案均能用共有年份拟合趋势"),
        "median_slope_delta": ("共有年份斜率变化中位数（天/十年）", "分组方案减参照。仅统计可配对流域"),
        "reversals": ("共有年份趋势方向反转的流域数", "共有年份中两方案斜率方向相反的流域数"),
    },
    "07_流域RoS洪水特征汇总": {**BASE, **SCEN,
        "count": ("RoS洪水总次数（次）", "研究期内已识别并按洪峰日期去重的次数，含覆盖不足年份中仍能识别的洪峰"),
        "years_with_flood": ("至少发生一次RoS洪水的水文年数（年）", "去重洪峰所在的不同水文年数，0至41。每年最多计一次"),
        "study_years": ("全研究期水文年数", "研究期包含41个水文年，作为全研究期检出频率的分母"),
        "frequency": ("RoS洪水平均发生频率（次/水文年）", "研究期内已识别的RoS洪水总次数除以全研究期水文年数。资料缺测可能降低检出频率，不能据此认为缺测年无洪水"),
        "frequency_years": ("通过年度覆盖筛选的水文年数", "达到年度观测覆盖要求且相关搜索窗口未受缺测影响的年份数，含零事件年"),
        "frequency_count": ("通过年度覆盖筛选的RoS洪水次数", "只统计通过年度覆盖筛选的水文年内识别到的洪峰"),
        "eligible_frequency": ("覆盖筛选年份RoS洪水平均发生频率（次/水文年）", "覆盖筛选的洪水次数除以通过筛选的水文年数。没有达标年份时留空"),
        "mean_q": ("RoS洪水平均峰值流量（原始单位）", "对研究期内所有计入的洪峰流量取算术平均"),
        "mean_doy": ("RoS洪水平均发生时间（水文年第几天）", "事件等权圆形平均，参考含闰日的366日水文年。10月1日为1"),
        "mean_md": ("RoS洪水平均发生日期（月-日）", "圆形平均位置四舍五入到最近一天后对应的月日"),
        "concentration": ("洪峰日期圆形集中度（0至1）", "平均单位向量长度。越接近1日期越集中；接近0时单一均值日期需谨慎解释"),
        "status": ("流域识别状态", "已完成、部分观测下识别或数据不足。0为已观测到零事件，空值为无法计算"),
    },
}


def read_csv(path, **kwargs):
    for encoding in ("utf-8-sig", "gb18030", "cp1252"):
        try:
            return pd.read_csv(path, encoding=encoding, **kwargs)
        except UnicodeDecodeError:
            continue
    raise ValueError("无法读取CSV编码")


def group_for(area):
    if area is None or not 100 <= area <= 100000:
        return None
    return int(area > 1000) + int(area > 10000)


def read_areas(path):
    data = read_csv(path, usecols=["Catchment_ID", "Area (km2)"], dtype=str, keep_default_na=False)
    groups = defaultdict(list)
    area_text = data["Area (km2)"].str.replace(",", "", regex=False)
    for key, value in zip(data["Catchment_ID"].str.strip(), pd.to_numeric(area_text, errors="coerce")):
        if key:
            groups[key].append(value)
    areas = {}
    for key, values in groups.items():
        valid = {float(x) for x in values if np.isfinite(x)}
        if len(valid) > 1:
            areas[key] = (None, "同一ID有冲突面积")
        elif not valid or not all(np.isfinite(values)):
            areas[key] = (None, "面积缺失或无效")
        else:
            value = valid.pop()
            status = "匹配成功" if group_for(value) is not None else "面积超出分组范围"
            areas[key] = (value, status)
    return areas


def match_area(source, identifier, areas):
    if identifier in areas:
        return (*areas[identifier], identifier, identifier, "原始ID匹配")

    # Only for USGS, allow seven-digit metadata IDs to match eight-digit zero-padded file IDs.
    if source == "USGS_ERA5MET_Q" and len(identifier) == 8 and identifier.startswith("0"):
        original = identifier[1:]
        if original.isascii() and original.isdigit() and original in areas:
            return (*areas[original], original, identifier, "USGS面积表ID补零匹配")

    return None, "未匹配面积", None, None, "未匹配"


def load_daily(path):
    columns = ["date", "rainfall-13", "snow_depth_water_equivalent", "streamflow"]
    frame = read_csv(path, usecols=columns, dtype={"date": str})
    raw_dates = frame.pop("date").str.strip().str.replace("/", "-", regex=False)
    dates = pd.to_datetime(raw_dates, format="%Y-%m-%d", errors="coerce")
    other = dates.isna()
    if other.any():
        dates.loc[other] = raw_dates.loc[other].map(lambda value: pd.to_datetime(value, errors="coerce"))
    if dates.isna().any():
        raise ValueError(f"无法解析日期 {dates.isna().sum()} 行")
    frame.index = pd.DatetimeIndex(dates).normalize()
    frame = frame.loc[frame.index.isin(DATES)]
    frame = frame.apply(pd.to_numeric, errors="coerce")
    frame = frame.where(np.isfinite(frame) & (frame >= 0))
    duplicate = frame.index.duplicated(keep=False)
    details = ""
    if duplicate.any():
        duplicates = frame.loc[duplicate]
        if (duplicates.groupby(level=0).nunique(dropna=True) > 1).any().any():
            raise ValueError("同一日期存在冲突日值，无法判定应使用哪一行")
        frame = frame.groupby(level=0).first()
        details = f"合并重复日期{duplicates.index.nunique()}天"
    frame = frame.reindex(DATES)
    rain = frame["rainfall-13"].to_numpy()
    snow = frame["snow_depth_water_equivalent"].to_numpy() * 1000
    return rain, snow, frame["streamflow"].to_numpy(), details


def ros_runs(mask):
    changed = np.flatnonzero(np.diff(np.r_[False, mask, False]))
    return list(zip(changed[::2], changed[1::2] - 1))


def local_peaks(flow, threshold):
    """Identify local maxima from adjacent daily flows; use the first day of a flat peak."""
    starts = np.r_[0, np.flatnonzero(flow[1:] != flow[:-1]) + 1]
    ends = np.r_[starts[1:] - 1, len(flow) - 1]
    selected = flow[starts] > threshold
    starts, ends = starts[selected], ends[selected]
    padded = np.r_[np.nan, flow, np.nan]
    previous, following = padded[starts], padded[ends + 2]
    values = flow[starts]
    known = (values > previous) & (values > following)
    possible = ((values > previous) | np.isnan(previous)) & ((values > following) | np.isnan(following))
    return starts[known], starts[possible & ~known]


def date_text(index):
    if index is None:
        return None
    return (DATES[0] + pd.Timedelta(days=int(index))).strftime("%Y-%m-%d")


def peak_matches(base, episodes, scheme, window, flow, met_ok, peaks, uncertain_peaks, ready):
    records = {}
    contenders = defaultdict(list)
    for start, end in episodes:
        first, last = start + 1, end + window
        dates = flow[first:last + 1]
        observed = int(np.isfinite(dates).sum())
        edge_lo = max(0, start - 1)
        edge_hi = min(len(met_ok) - 1, end + 1)
        met_gap = not (met_ok[edge_lo] and met_ok[edge_hi])
        uncertain = met_gap or observed < last - first + 1
        uncertain |= bool(np.searchsorted(uncertain_peaks, first) < np.searchsorted(uncertain_peaks, last, side="right"))
        record = dict(base, scheme=scheme, window=window, episode=date_text(start),
                      start=date_text(start), end=date_text(end), duration=end-start+1,
                      met_edge_gap="是" if met_gap else "否", search_start=date_text(first),
                      search_end=date_text(last), search_q_days=observed,
                      search_q_pct=100*observed/(last-first+1), uncertain="是" if uncertain else "否")
        records[start] = record
        if not ready:
            record["status"] = "数据不足"
            continue
        eligible = peaks[np.searchsorted(peaks, first):np.searchsorted(peaks, last, side="right")]
        if len(eligible) == 0:
            record["status"] = "缺测无法判定" if uncertain else "无合格洪峰"
            continue
        peak = int(eligible[np.argmax(flow[eligible])])
        ros = min(end, peak - 1)
        record.update(candidate_date=date_text(peak), candidate_q=flow[peak], ros_date=date_text(ros),
                      lag=peak-ros, onset_lag=peak-start)
        contenders[peak].append((ros, start))
    for peak, candidates in contenders.items():
        winner = max(candidates)[1]
        for _, start in candidates:
            record = records[start]
            if len(candidates) > 1:
                record["winner"] = date_text(winner)
            if start != winner:
                record["status"] = "重复洪峰归给其他过程"
            elif not FIRST <= peak <= LAST:
                record["status"] = "所选洪峰在研究期外"
            else:
                record.update(peak_date=date_text(peak), peak_q=flow[peak], peak_year=int(YEAR[peak]),
                              status="缺测下匹配成功" if record["uncertain"] == "是" else "匹配成功")
    return records


def compare(alt, ref):
    date, reference = alt.get("peak_date"), ref.get("peak_date")
    if any(r["uncertain"] == "是" or r["status"] == "数据不足" for r in (alt, ref)):
        category = "无法比较"
    elif date and reference:
        category = "同一峰" if date == reference else "换峰"
    elif date or reference:
        category = "新增" if date else "移除"
    else:
        category = "均未匹配"
    delta = (pd.Timestamp(date) - pd.Timestamp(reference)).days if date and reference and category != "无法比较" else None
    return dict(ref_date=reference, ref_q=ref.get("peak_q"), ref_status=ref["status"],
                date=date, q=alt.get("peak_q"), status=alt["status"], category=category, delta=delta)


PHASE_START = pd.Timestamp("1999-10-01")


def phase(date):
    month, day = map(int, date[5:].split("-"))
    return (pd.Timestamp(1999 if month >= 10 else 2000, month, day) - PHASE_START).days


def mean_phase(phases):
    vector = np.exp(2j * np.pi * np.asarray(phases) / 366).mean()
    if abs(vector) < 1e-12:
        return None, abs(vector)
    return (np.angle(vector) * 366 / (2 * np.pi)) % 366, abs(vector)


def annual_and_characteristics(base, scenario, window, records, flow_ok, met_ok, ready, coverage):
    resolved = [r for r in records.values() if r.get("peak_date")]
    by_year = defaultdict(list)
    for r in resolved:
        by_year[r["peak_year"]].append(r)
    uncertain_by_year = Counter()
    for r in records.values():
        if r["uncertain"] == "是":
            lo = max(STUDY_START, pd.Timestamp(r["search_start"]))
            hi = min(STUDY_END, pd.Timestamp(r["search_end"]))
            if lo <= hi:
                for year in range(lo.year + (lo.month >= 10), hi.year + (hi.month >= 10) + 1):
                    uncertain_by_year[year] += 1
    annual = {}
    coverage_years = []
    for year, dates in YEAR_SLICES.items():
        q_pct = 100 * flow_ok[dates].mean()
        met_pct = 100 * met_ok[dates].mean()
        ante_pct = 100 * met_ok[dates.start-window:dates.stop].mean()
        hits = by_year[year]
        eligible = ready and min(q_pct, ante_pct) >= coverage and uncertain_by_year[year] == 0
        if eligible:
            coverage_years.append(year)
        strongest = min(hits, key=lambda row: (-row["peak_q"], row["peak_date"])) if hits else {}
        date = strongest.get("peak_date")
        annual[year] = dict(base, scheme=scenario, window=window, year=year, year_q_pct=q_pct,
                            year_met_pct=met_pct, ante_met_pct=ante_pct, uncertain_windows=uncertain_by_year[year],
                            observed_count=len(hits) if ready and (eligible or hits) else None,
                            annual_count=len(hits) if eligible else None, frequency_ok="是" if eligible else "否",
                            annual_peak_date=date, annual_q=strongest.get("peak_q"),
                            annual_doy=phase(date)+1 if date else None)
    n_years = len(coverage_years)
    count = len(resolved)
    inspectable = ready and (bool(n_years) or bool(count) or any(r["status"] == "无合格洪峰" for r in records.values()))
    freq_count = sum(len(by_year[y]) for y in coverage_years) if n_years else None
    char = dict(base, scheme=scenario, window=window, count=count if inspectable else None,
                years_with_flood=sum(bool(v) for v in by_year.values()) if inspectable else None,
                frequency_years=n_years if ready else None, frequency_count=freq_count,
                study_years=len(YEARS),
                frequency=count/len(YEARS) if inspectable else None,
                eligible_frequency=freq_count/n_years if n_years else None)
    if resolved:
        center, concentration = mean_phase([phase(r["peak_date"]) for r in resolved])
        char.update(mean_q=np.mean([r["peak_q"] for r in resolved]), concentration=concentration)
        if center is not None:
            char.update(mean_doy=(round(center, 5) % 366)+1,
                        mean_md=(PHASE_START + pd.Timedelta(days=round(center) % 366)).strftime("%m-%d"))
    char["status"] = "数据不足" if not inspectable else ("已完成" if n_years == len(YEARS) else "部分观测下识别")
    return annual, char


def annual_points(rows):
    return {year: row["annual_doy"] - 1 for year, row in rows.items()
            if row["annual_doy"] is not None}


def fit(points, years, minimum):
    if len(years) < minimum:
        return None, None
    days = np.array([points[year] for year in years])
    if np.ptp(days) == 0:
        return 0.0, 1.0
    result = linregress(years, days)
    return 10 * result.slope, result.pvalue


def significance_label(pvalue):
    if pvalue is None:
        return "无法检验"
    for threshold, label in ((0.001, "***"), (0.01, "**"), (0.05, "*")):
        if pvalue <= threshold:
            return label
    return "不显著"


def trend_row(base, scheme, window, points, low_coverage_n, ref, minimum):
    slope, pvalue = fit(points, sorted(points), minimum)
    direction = "无法估计"
    if slope is not None:
        direction = "提前" if slope < 0 else "推迟" if slope > 0 else "不变"
    row = dict(base, scheme=scheme, window=window, n=len(points), low_coverage_n=low_coverage_n, slope=slope,
               p=pvalue, significance=significance_label(pvalue), direction=direction,
               status="已估计" if slope is not None else "有效水文年不足")
    if scheme != SCHEMES[0]:
        common = sorted(set(points) & set(ref))
        a, _ = fit(points, common, minimum)
        b, _ = fit(ref, common, minimum)
        row["paired_n"] = len(common)
        if a is not None and b is not None:
            row.update(paired_delta=a-b, reversal="是" if a*b < 0 else "否")
    return row


def process_basin(path, base, group, area_check, id_reused, coverage, min_years, write):
    try:
        rain, snow, flow, details = load_daily(path)
        load_error = False
    except (OSError, ValueError) as error:
        load_error = True
        rain = snow = flow = np.full(len(DATES), np.nan)
        details = str(error)

    study = slice(FIRST, LAST + 1)
    flow_ok = np.isfinite(flow)
    met_ok = np.isfinite(rain) & np.isfinite(snow)
    ros = met_ok & (rain >= RAIN_MIN_MM) & (snow >= SWE_MIN_MM)
    runs = ros_runs(ros)
    # Retain pre-study episodes that may affect in-study peaks within the maximum nine-day window.
    episodes = [(start, end) for start, end in runs if start <= LAST and end + 9 >= FIRST]
    n_raw = int(flow_ok.sum())
    n_study = int(flow_ok[study].sum())
    n_met = int(met_ok[study].sum())
    p90 = np.percentile(flow[flow_ok], 90) if n_raw >= FLOW_MIN_DAYS else None
    if load_error:
        status = "读取失败"
    elif p90 is None or n_study == 0:
        status = "有效流量天数不足"
    elif not n_met:
        status = "气象数据全缺"
    else:
        status = "可处理"
    write(0, dict(base, p90=p90, raw_q_days=None if load_error else n_raw,
                  study_q_days=None if load_error else n_study, study_q_pct=None if load_error else 100*n_study/(LAST-FIRST+1),
                  study_met_days=None if load_error else n_met, ros_days=int(ros[study].sum()) if n_met else None,
                  ros_episodes=sum(end >= FIRST and start <= LAST for start, end in runs) if n_met else None,
                  id_reused="是" if id_reused else "否", input_status=status, detail=details or None, **area_check))
    ready = status == "可处理"
    peaks, uncertain_peaks = local_peaks(flow, p90) if ready else (np.array([], dtype=int), np.array([], dtype=int))
    windows = WINDOWS[group] if group is not None else (7,)
    match_cache = {}
    all_points = {}
    summary_rows = []
    for scenario, window in zip(SCHEMES, windows):
        if window not in match_cache:
            match_cache[window] = peak_matches(base, episodes, scenario, window, flow, met_ok, peaks, uncertain_peaks, ready)
        records = match_cache[window]
        for row in records.values():
            write(1, dict(row, scheme=scenario))
        categories = Counter()
        changed_days = []
        if scenario != SCHEMES[0]:
            for start, record in records.items():
                comparison = compare(record, match_cache[7][start])
                write(2, dict(base, scheme=scenario, window=window, episode=record["episode"],
                              start=record["start"], end=record["end"], **comparison))
                categories[comparison["category"]] += 1
                if comparison["category"] == "换峰":
                    changed_days.append(comparison["delta"])
        annual, features = annual_and_characteristics(base, scenario, window, records, flow_ok, met_ok, ready, coverage)
        for row in annual.values():
            if load_error:
                row.update(year_q_pct=None, year_met_pct=None, ante_met_pct=None)
            write(3, row)
        write(6, features)
        all_points[scenario] = annual_points(annual)
        low_coverage_n = sum(annual[year]["frequency_ok"] == "否" for year in all_points[scenario])
        summary_rows.append((scenario, window, features["count"], categories, changed_days, low_coverage_n))
    reference = all_points[SCHEMES[0]]
    for scenario, window, count, categories, changed_days, low_coverage_n in summary_rows:
        result = trend_row(base, scenario, window, all_points[scenario], low_coverage_n, reference, min_years)
        write(4, result)
        yield scenario, window, count, categories, changed_days, result


def group_rows(group_results):
    for (group, scenario, window), data in group_results.items():
        counts = Counter()
        trends = Counter()
        date_changes, slope_changes = [], []
        for count, categories, changed_days, row in data:
            if count is not None:
                counts["floods"] += count
                counts["has_flood_value"] += 1
            counts.update(categories)
            date_changes.extend(changed_days)
            if row["slope"] is not None:
                trends["n"] += 1
                direction = row["direction"]
                trends[direction] += 1
                if row["p"] is not None and row["p"] <= 0.05:
                    trends[direction + "显著"] += 1
            if row.get("paired_delta") is not None:
                slope_changes.append(row["paired_delta"])
                trends["reversals"] += row["reversal"] == "是"
        baseline = scenario == SCHEMES[0]
        yield dict(group=group, scheme=scenario, window=window, basins=len(data),
                   floods=counts["floods"] if counts["has_flood_value"] else None,
                   added=None if baseline else counts["新增"], removed=None if baseline else counts["移除"],
                   changed=None if baseline else counts["换峰"], uncomparable=None if baseline else counts["无法比较"],
                   median_date_delta=np.median(date_changes) if date_changes else None,
                   trend_n=trends["n"], early=trends["提前"], late=trends["推迟"],
                   early_sig=trends["提前显著"], late_sig=trends["推迟显著"],
                   paired_n=None if baseline else len(slope_changes),
                   median_slope_delta=np.median(slope_changes) if slope_changes else None,
                   reversals=None if baseline else trends["reversals"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="Root directory containing the four daily-data source folders")
    parser.add_argument("--area-file", type=Path, help="Override the catchment area metadata CSV")
    parser.add_argument("--output", type=Path, help="Override the module output directory")
    parser.add_argument("--min-annual-coverage", type=float, default=90,
                        help="Minimum annual observation completeness for coverage-screened frequency (percent; default: 90)")
    parser.add_argument("--min-trend-years", type=int, default=3,
                        help="Minimum water years with an identified annual maximum for the auxiliary OLS trends (default: 3)")
    args = parser.parse_args()
    if not 0 < args.min_annual_coverage <= 100 or not 3 <= args.min_trend_years <= len(YEARS):
        parser.error("Coverage must be >0 and <=100; minimum trend years must be between 3 and 41.")
    area_file = args.area_file or args.root / AREA_NAME
    output = args.output or OUTPUT
    if not args.root.is_dir():
        parser.error(f"Data root does not exist: {args.root}")
    files = []
    for source in SOURCES:
        directory = args.root / source
        if not directory.is_dir():
            parser.error(f"Missing data source directory: {directory}")
        files.extend(sorted(p for p in directory.iterdir() if p.is_file() and p.suffix.lower() == ".csv"))
    if not files:
        parser.error("No CSV files found in the four data source directories.")
    try:
        areas = read_areas(area_file)
    except (OSError, ValueError) as error:
        parser.error(f"Cannot read area metadata {area_file}: {error}")
    map_counts = Counter()
    id_counts = Counter(p.stem.strip() for p in files)
    group_results = defaultdict(list)
    output.mkdir(parents=True, exist_ok=True)
    names = list(SCHEMAS)
    with tempfile.TemporaryDirectory(prefix=".ros_", dir=output) as staging:
        temp = Path(staging)
        with ExitStack() as stack:
            writers = {}

            def open_table(index, folder):
                name = names[index]
                schema = SCHEMAS[name]
                destination = temp / folder
                destination.mkdir(parents=True, exist_ok=True)
                stream = stack.enter_context((destination / (name + ".csv")).open("w", encoding="utf-8-sig", newline=""))
                writer = csv.DictWriter(stream, fieldnames=[label for label, _ in schema.values()])
                writer.writeheader()
                writers[index, folder] = writer
                with (destination / (name + "_字段说明.csv")).open("w", encoding="utf-8-sig", newline="") as guide:
                    glossary = csv.writer(guide)
                    glossary.writerow(("中文表头", "定义及数值解读"))
                    for key, (label, note) in schema.items():
                        if key in {"frequency_ok", "frequency_years"}:
                            note += f"。本次年度覆盖要求为{args.min_annual_coverage:g}%"
                        if index == 4 and key == "status":
                            note += f"。本次要求至少{args.min_trend_years}个有效水文年"
                        glossary.writerow((label, note + "。空白表示该字段不可用或不适用。"))

            def window_folder(window, group_name):
                return Path("按窗口输出") / f"{window:02d}天" / group_name

            open_table(0, Path())
            partitions = [(7, SCHEMES[0])]
            partitions.extend((window, group_name) for group_name, windows in zip(GROUPS, WINDOWS)
                              for window in windows[1:])
            for window, group_name in sorted(partitions):
                folder = window_folder(window, group_name)
                for index in range(1, len(names)):
                    if index != 2 or group_name != SCHEMES[0]:
                        open_table(index, folder)

            def write(index, row):
                schema = SCHEMAS[names[index]]
                folder = Path()
                if index != 0:
                    group_name = SCHEMES[0] if row["scheme"] == SCHEMES[0] else row["group"]
                    folder = window_folder(row["window"], group_name)
                writers[index, folder].writerow({label: row.get(key) for key, (label, _) in schema.items()})

            for number, path in enumerate(files, 1):
                identifier = path.stem.strip()
                area, area_status, raw_area_id, area_id, method = match_area(path.parent.name, identifier, areas)
                area_check = dict(area_status=area_status, raw_area_table_id=raw_area_id,
                                  area_table_id=area_id, area_match_method=method)
                group = group_for(area)
                group_name = GROUPS[group] if group is not None else "面积未分组"
                map_counts[group_name] += 1
                base = dict(source=path.parent.name, id=identifier, area=area, group=group_name)
                rows = process_basin(path, base, group, area_check, id_counts[identifier] > 1,
                                     args.min_annual_coverage, args.min_trend_years, write)
                for scenario, window, count, categories, changed_days, trend in rows:
                    group_results[group_name, scenario, window].append((count, categories, changed_days, trend))
                if number % 100 == 0 or number == len(files):
                    print(f"Processed {number}/{len(files)} catchments")
            for row in group_rows(group_results):
                write(5, row)
        artifacts = sorted(temp.rglob("*.csv"))
        for artifact in artifacts:
            destination = output / artifact.relative_to(temp)
            destination.parent.mkdir(parents=True, exist_ok=True)
            artifact.replace(destination)
    print(f"Input files: {len(files)}; area-group counts: {dict(map_counts)}")
    if len(files) != 1957 or tuple(map_counts[group] for group in GROUPS) != (840, 843, 274):
        print("Input file count or area-group counts differ from expectations; see 01_流域数据核查.csv.")
    print(f"Saved {len(artifacts)} CSV files to {output}")


if __name__ == "__main__":
    main()

