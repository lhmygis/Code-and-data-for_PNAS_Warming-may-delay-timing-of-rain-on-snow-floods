#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""R2C8 Step 1: original five hydroclimatic metrics + fixed-window rainfall centroids.

Reads all 1957 daily gauge CSVs from the four source folders in the
repository Data directory. Outputs to this module's Output directory.

Replicates Figure 2's DEFAULT snow-season logic exactly:
- 92 named target catchments: within-water-year separate pre/post SWE P5;
- all others: cross-water-year continuous positive SWE segments, choose longest
  segment whose first SWE peak lies in a given water year, then detect first
  SWE decline after peak and subsequent snow-free day.
- temperature: temperature_2m in Kelvin -> Celsius, valid K > 0;
- SWE: snow_depth_water_equivalent in metres -> mm, tiny +/- 1e-9 mm -> zero.
- rain: rainfall-13 >= 0 in mm/day, as in the RoS identification scripts.

NOTE: annual t_swemax and SWE_max use the maximum over the ENTIRE water year.
Seasonal peak dates are separately saved; differences are explicitly flagged.

Fixed windows are computed as the median of within-WY clipped season boundaries
on a common 365-day water-year calendar, based on valid WY1980-2020 seasons,
then applied unchanged to each water year. Minimum valid boundary years = 10.
For leap years, fixed boundaries are mapped by calendar month/day; rainfall
weights use true within-year day-of-water-year (leap dates count normally).
For cross-water-year snow seasons, Figure 2's full physical snow-season
boundaries are retained in the raw output. Annual rainfall centroids use the
INTERSECTION of the physical season with the relevant water year, rather
than dropping the entire season. Boundary clipping is marked in QC fields.
Fixed-window medians are derived from these explicitly clipped within-year
boundaries, so all compared centroids retain interpretable WY day numbers.
The clipped annual window is a deliberate analysis convention; it is NOT the
full cross-year physical snow-accumulation interval.

No annual RoS flood dates are used in this module. Module 05 joins the
resulting annual factors to the uniform seven-day annual-maximum flood
timing and trend tables from modules 01 and 02.

Dependencies: numpy, pandas.
Example:
  python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py
  python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py --root Data
  python 04_Hydroclimatic_Factors/Code/calculate_hydroclimatic_factors.py --self-test
"""
import argparse
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MODULE_DIR = HERE.parent
REPOSITORY_DIR = MODULE_DIR.parent
ROOT = REPOSITORY_DIR / "Data"
OUTPUT_ROOT = MODULE_DIR / "Output"
SOURCES=('Canada_ERA5MET_Q','GRDC_ERA5MET_Q','UNHRUS_ERA5MET_Q','USGS_ERA5MET_Q')
YEARS=range(1980,2021)
DATES={y:pd.date_range(f'{y-1}-10-01',f'{y}-09-30',freq='D') for y in YEARS}
SWE_TOLERANCE_MM=1e-9
MIN_SWE_COVERAGE=.90
P5=.05
REFERENCE_YEARS=range(1980,2021)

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

    # 并列最长的雪段取最早者。np.argmax 在并列峰值中也取首次出现日。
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
        # 保留前后相邻日，区分真正缺测与已观测的基线边界。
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




def source_short(source):
    return source.split('_ERA5MET_Q')[0]

def normalized_id(source, value):
    s=str(value).strip()
    if source=='USGS_ERA5MET_Q' and re.fullmatch(r'[0-9]{7,8}',s):
        s=s.zfill(8)
    return s

def list_files(root):
    entries={}
    for src in SOURCES:
        folder=root/src
        if not folder.is_dir():
            raise FileNotFoundError(f'Missing input directory: {folder}')
        for file in sorted(folder.glob('*.csv')):
            key=(src,normalized_id(src,file.stem))
            if key in entries:
                raise ValueError(f'Duplicate basin identity {key}: {file}, {entries[key]}')
            entries[key]=file
        print(f'{src}: {sum(k[0]==src for k in entries)} files',flush=True)
    if not entries:
        raise ValueError('No gauge CSV files found')
    return entries

def load_daily(path):
    needed=['date','temperature_2m','snow_depth_water_equivalent','rainfall-13']
    df=None
    for encoding in ('utf-8-sig','gb18030','cp1252'):
        try:
            df=pd.read_csv(path,encoding=encoding,usecols=lambda c: str(c).strip() in needed,dtype=str)
            break
        except UnicodeDecodeError:
            continue
    if df is None:
        raise ValueError(f'Cannot decode {path}')
    df.columns=df.columns.str.strip()
    if set(needed)-set(df):
        raise ValueError(f'Missing daily columns: {set(needed)-set(df)}')
    ds=pd.to_datetime(df['date'].str.strip().str.replace('/','-',regex=False),errors='coerce')
    if ds.isna().any() or ds.dt.normalize().duplicated().any():
        raise ValueError('Missing/invalid or duplicated daily dates')
    df.index=pd.DatetimeIndex(ds.dt.normalize())
    df=df.sort_index()
    swe_raw=pd.to_numeric(df['snow_depth_water_equivalent'],errors='coerce')*1000
    swe_raw=swe_raw.where(np.isfinite(swe_raw))
    swe=swe_raw.mask(swe_raw.abs()<=SWE_TOLERANCE_MM,0).mask(swe_raw < -SWE_TOLERANCE_MM)
    temp_raw=pd.to_numeric(df['temperature_2m'],errors='coerce')
    temp=(temp_raw.where(np.isfinite(temp_raw)&temp_raw.gt(0))-273.15)
    rain=pd.to_numeric(df['rainfall-13'],errors='coerce')
    rain=rain.where(np.isfinite(rain)&rain.ge(0))
    return pd.DataFrame({'SWE_mm':swe,'temperature_C':temp,'rainfall_mm':rain},index=df.index)

def doy_in_wy(ts,year):
    return int((pd.Timestamp(ts)-pd.Timestamp(f'{year-1}-10-01')).days+1)

def within_wy(ts,year):
    return (ts is not None and pd.Timestamp(f'{year-1}-10-01')<=pd.Timestamp(ts)<=pd.Timestamp(f'{year}-09-30'))

def clip_season_to_water_year(lo, hi, year):
    """Return valid intersection of a Figure-2 physical season with a WY.

    Do not wrap dates or reassign them to their nominal WY: doing so would
    produce misleading day-of-WY dates and artificially drop cross-WY seasons.
    Original boundaries must be retained for audit.
    """
    if lo is None or hi is None:
        return None, None, 'missing_boundary', False, False
    lo, hi = pd.Timestamp(lo), pd.Timestamp(hi)
    if lo > hi:
        return None, None, 'reversed_boundary', False, False
    wy_start, wy_end = DATES[year][0], DATES[year][-1]
    clipped_lo = max(lo, wy_start)
    clipped_hi = min(hi, wy_end)
    if clipped_lo > clipped_hi:
        return None, None, 'no_overlap_with_water_year', False, False
    left_clipped = lo < wy_start
    right_clipped = hi > wy_end
    status = 'clipped_both' if left_clipped and right_clipped else (
        'clipped_start' if left_clipped else ('clipped_end' if right_clipped else 'unaltered'))
    return clipped_lo, clipped_hi, status, left_clipped, right_clipped


def noleap_wy_day(ts):
    # 365-day Oct-Sep reference calendar; Feb 29 mapped to Feb 28.
    d=pd.Timestamp(ts)
    month,day=d.month,d.day
    if month==2 and day==29: day=28
    year=2001 if month>=10 else 2002
    return int((pd.Timestamp(year,month,day)-pd.Timestamp('2001-10-01')).days+1)

def date_for_noleap_day(year,ordinal):
    ref=pd.Timestamp('2001-10-01')+pd.Timedelta(days=int(ordinal)-1)
    year_of_day=year-1 if ref.month>=10 else year
    return pd.Timestamp(year_of_day,ref.month,ref.day)

def median_day(values):
    # Half-integer medians use half-up rounding (not bankers' round).
    if not len(values): return None
    return int(np.floor(np.median(values)+.5))

def centroid(daily,lo,hi,year,min_rain_coverage):
    if lo is None or hi is None:
        return {'centroid':np.nan,'rain_total_mm':np.nan,'rain_days':0,'valid_days':0,'expected_days':0,'rain_coverage':np.nan,'status':'missing_season_boundary'}
    lo,hi=pd.Timestamp(lo),pd.Timestamp(hi)
    if lo>hi or not within_wy(lo,year) or not within_wy(hi,year):
        return {'centroid':np.nan,'rain_total_mm':np.nan,'rain_days':0,'valid_days':0,'expected_days':0,'rain_coverage':np.nan,'status':'outside_water_year_or_invalid_window'}
    seq=pd.date_range(lo,hi,freq='D')
    r=daily['rainfall_mm'].reindex(seq)
    valid=int(r.notna().sum()); coverage=valid/len(seq)
    rainy=r[r>0]
    total=float(rainy.sum())
    output={'centroid':np.nan,'rain_total_mm':total,'rain_days':len(rainy),'valid_days':valid,'expected_days':len(seq),'rain_coverage':coverage,'status':'ok'}
    if coverage < min_rain_coverage:
        output['status']='insufficient_rain_coverage';return output
    if not len(rainy) or total<=0:
        output['status']='no_rain';return output
    d=(rainy.index-pd.Timestamp(f'{year-1}-10-01')).days.to_numpy(dtype=float)+1
    output['centroid']=float(np.dot(d,rainy.to_numpy(dtype=float))/total)
    return output

def season_record(daily,year,method,seasons,min_coverage):
    dates=DATES[year]
    frame=daily.reindex(dates)
    swe=frame['SWE_mm']
    annual_peak=swe.idxmax() if swe.notna().mean()>=min_coverage and swe.notna().any() else None
    annual_max=float(swe.max()) if annual_peak is not None else np.nan
    if method=='annual-side-percentile':
        if swe.notna().mean() < min_coverage or not swe.notna().any():
            result=(None,None,None,None,'SWE完整度不足','SWE完整度不足',np.nan,np.nan)
        else:
            result=annual_side_percentile_windows(swe,P5,min_coverage)
        a,p,m,e,acc_status,melt_status,p5_before,p5_after=result
        start,peak,melt_start,end=[dates[idx] if idx is not None else None for idx in (a,p,m,e)]
    else:
        start,peak,melt_start,end,acc_status,melt_status,_=seasons.get(year,(None,None,None,None,'无峰值归入本水文年的积雪段','无峰值归入本水文年的积雪段',None))
        p5_before=p5_after=np.nan
    # Figure 2 snow season may span beyond WY; retain raw dates and QA status.
    def fmt(v): return pd.Timestamp(v).strftime('%Y-%m-%d') if v is not None else ''
    result=dict(water_year=year,season_method=method,swe_valid_days=int(swe.notna().sum()),swe_coverage=float(swe.notna().mean()),
      t_ow=np.nan,t_swemax=doy_in_wy(annual_peak,year) if annual_peak is not None else np.nan,
      SWE_max_mm=annual_max,season_swe_peak_date=fmt(peak),annual_swe_peak_date=fmt(annual_peak),
      season_vs_annual_peak_different=(peak is not None and annual_peak is not None and pd.Timestamp(peak)!=pd.Timestamp(annual_peak)),
      accumulation_start=fmt(start),accumulation_end=fmt(peak),melt_start=fmt(melt_start),melt_end=fmt(end),
      accumulation_status=acc_status,melt_status=melt_status,p5_before_mm=p5_before,p5_after_mm=p5_after)
    temp=frame['temperature_C']
    if temp.notna().mean()>=min_coverage and temp.notna().all():
        # Exact cumulative-temperature minimum as in NC; first tie.
        result['t_ow']=int(np.argmin(np.cumsum(temp.to_numpy(dtype=float)))+1)
    else:
        result['t_ow_status']='insufficient_or_missing_annual_temperature'
    for name,lo,hi in (('accumulation',start,peak),('melt',melt_start,end)):
        # RAW season boundaries preserve the exact Figure 2 algorithm.
        # Analysis window = physical season intersected with THIS water year.
        clipped_lo,clipped_hi,clip_status,clipped_left,clipped_right=clip_season_to_water_year(lo,hi,year)
        valid_window=(clipped_lo is not None and clipped_hi is not None
                      and (acc_status if name=='accumulation' else melt_status)=='有效')
        result[name+'_window_valid_in_WY']=bool(valid_window)
        result[name+'_window_clip_status']=clip_status
        result[name+'_start_clipped_from_other_WY']=bool(clipped_left)
        result[name+'_end_clipped_from_other_WY']=bool(clipped_right)
        result[name+'_analysis_start']=fmt(clipped_lo) if valid_window else ''
        result[name+'_analysis_end']=fmt(clipped_hi) if valid_window else ''
        result[name+'_raw_duration_days']=(int((pd.Timestamp(hi)-pd.Timestamp(lo)).days+1)
                                         if lo is not None and hi is not None and pd.Timestamp(lo)<=pd.Timestamp(hi) else np.nan)
        if valid_window:
            result[name+'_start_noleap']=noleap_wy_day(clipped_lo)
            result[name+'_end_noleap']=noleap_wy_day(clipped_hi)
            result[name+'_duration_days']=int((clipped_hi-clipped_lo).days+1)
        else:
            result[name+'_start_noleap']=np.nan
            result[name+'_end_noleap']=np.nan
            result[name+'_duration_days']=np.nan
    return result

def assemble_key(source,raw_id):
    return f'{source_short(source)}_{raw_id}'

def with_prefix(name,obj,out):
    out.update({name+'_'+k:v for k,v in obj.items()})

def calculate_one(source,identifier,file,args):
    daily=load_daily(file)
    full=daily.loc[DATES[1980][0]:DATES[2020][-1]]
    key=assemble_key(source,identifier)
    targeted=key in TARGET_CATCHMENTS
    method='annual-side-percentile' if targeted else 'continuous'
    seasons=seasons_by_peak_year(daily,0.0) if not targeted else {}
    rows=[season_record(daily,y,method,seasons,args.min_swe_coverage) for y in YEARS]
    # Fixed reference seasons use WY-INTERSECTED windows. A cross-WY physical
    # snow season is retained for audit and its WY portion supplies a valid
    # daily rainfall centroid. No dates are wrapped across WY boundaries.
    fixed={}
    for s in ('accumulation','melt'):
        valid=[r for r in rows if r[s+'_window_valid_in_WY'] and r['water_year'] in REFERENCE_YEARS]
        fixed[s]={'n':len(valid),'start':None,'end':None}
        if len(valid)>=args.min_fixed_years:
            start=median_day([r[s+'_start_noleap'] for r in valid])
            end=median_day([r[s+'_end_noleap'] for r in valid])
            if start<end:
                fixed[s].update(start=start,end=end)
    for r in rows:
        year=r['water_year']
        for s,short in (('accumulation','trss'),('melt','trms')):
            if r[s+'_window_valid_in_WY']:
                dyn=centroid(daily,r[s+'_analysis_start'],r[s+'_analysis_end'],year,args.min_rain_coverage)
            else:
                dyn=centroid(daily,None,None,year,args.min_rain_coverage)
            with_prefix(short+'_dynamic',dyn,r)
            fw=fixed[s]
            r[s+'_fixed_n_reference_years']=fw['n']
            r[s+'_fixed_start_noleap']=fw['start'] if fw['start'] is not None else np.nan
            r[s+'_fixed_end_noleap']=fw['end'] if fw['end'] is not None else np.nan
            if fw['start'] is not None:
                lo=date_for_noleap_day(year,fw['start'])
                hi=date_for_noleap_day(year,fw['end'])
                r[s+'_fixed_start_date']=lo.strftime('%Y-%m-%d')
                r[s+'_fixed_end_date']=hi.strftime('%Y-%m-%d')
                fixed_rain=centroid(daily,lo,hi,year,args.min_rain_coverage)
                period_temp=daily['temperature_C'].reindex(pd.date_range(lo,hi,freq='D'))
                cov=period_temp.notna().mean()
                r[s+'_fixed_temperature_C']=float(period_temp.mean()) if cov>=args.min_swe_coverage else np.nan
                r[s+'_fixed_temperature_coverage']=float(cov)
            else:
                r[s+'_fixed_start_date']='';r[s+'_fixed_end_date']=''
                fixed_rain=centroid(daily,None,None,year,args.min_rain_coverage)
                r[s+'_fixed_temperature_C']=np.nan
                r[s+'_fixed_temperature_coverage']=np.nan
            with_prefix(short+'_fixed',fixed_rain,r)
            r[short+'_fixed_minus_dynamic']=fixed_rain['centroid']-dyn['centroid'] if np.isfinite(fixed_rain['centroid']) and np.isfinite(dyn['centroid']) else np.nan
        r.update(source=source,basin_id=identifier,catchment_id=key,source_csv=file.relative_to(args.root).as_posix())
    fwrow=dict(source=source,basin_id=identifier,catchment_id=key,season_method=method)
    for s in ('accumulation','melt'):
        fwrow[f'{s}_n_reference_years']=fixed[s]['n']
        fwrow[f'{s}_fixed_start_noleap']=fixed[s]['start']
        fwrow[f'{s}_fixed_end_noleap']=fixed[s]['end']
    for s in ('accumulation','melt'):
        fwrow[f'{s}_n_cross_WY_clipped_start']=sum(bool(r[s+'_start_clipped_from_other_WY']) for r in rows)
        fwrow[f'{s}_n_cross_WY_clipped_end']=sum(bool(r[s+'_end_clipped_from_other_WY']) for r in rows)
        fwrow[f'{s}_n_valid_clipped_windows']=sum(bool(r[s+'_window_valid_in_WY']) for r in rows)
    fwrow['different_season_and_annual_peak_years']=sum(bool(r['season_vs_annual_peak_different']) for r in rows)
    fwrow['valid_dynamic_trss_years']=sum(r['trss_dynamic_status']=='ok' for r in rows)
    fwrow['valid_dynamic_trms_years']=sum(r['trms_dynamic_status']=='ok' for r in rows)
    fwrow['valid_fixed_trss_years']=sum(r['trss_fixed_status']=='ok' for r in rows)
    fwrow['valid_fixed_trms_years']=sum(r['trms_fixed_status']=='ok' for r in rows)
    return rows,fwrow

def self_test():
    assert noleap_wy_day(pd.Timestamp('2000-03-01'))==noleap_wy_day(pd.Timestamp('2001-03-01'))
    assert date_for_noleap_day(2000,noleap_wy_day(pd.Timestamp('2000-03-01')))==pd.Timestamp('2000-03-01')
    year=2000
    start=pd.Timestamp('2000-04-01')
    days=pd.date_range(start,periods=3)
    d=pd.DataFrame({'rainfall_mm':[5.,10.,20.]},index=days)
    r=centroid(d,days[0],days[-1],year,.9)
    expected=sum(doy_in_wy(ds,year)*w for ds,w in zip(days,[5,10,20]))/35
    assert abs(r['centroid']-expected)<1e-10
    assert centroid(pd.DataFrame({'rainfall_mm':[0.,0.]},index=days[:2]),days[0],days[1],year,.9)['status']=='no_rain'
    assert median_day([1,2])==2
    # A snow accumulation season beginning in the PREVIOUS WY is not dropped:
    # use the physical-season / WY intersection and retain the clipping flag.
    a,b,status,left,right=clip_season_to_water_year('1999-09-12','2000-02-15',2000)
    assert a==pd.Timestamp('1999-10-01') and b==pd.Timestamp('2000-02-15')
    assert status=='clipped_start' and left and not right
    a,b,status,left,right=clip_season_to_water_year('2000-08-30','2000-10-12',2000)
    assert a==pd.Timestamp('2000-08-30') and b==pd.Timestamp('2000-09-30')
    assert status=='clipped_end' and right and not left
    assert clip_season_to_water_year('2001-10-01','2001-10-15',2000)[2]=='no_overlap_with_water_year'
    print('SELF-TEST OK: date mapping, centroid, no-rain, median rounding, cross-WY clipping')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT)
    p.add_argument('--output',type=Path,default=None)
    p.add_argument('--min-fixed-years',type=int,default=10)
    p.add_argument('--min-swe-coverage',type=float,default=MIN_SWE_COVERAGE)
    p.add_argument('--min-rain-coverage',type=float,default=.90)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--max-basins',type=int,default=0,help='Development only; 0=ALL')
    args=p.parse_args()
    if args.self_test:
        self_test();return
    if not (1<=args.min_fixed_years<=41 and 0<args.min_swe_coverage<=1 and 0<args.min_rain_coverage<=1):
        p.error('Invalid thresholds')
    output=args.output or OUTPUT_ROOT
    entries=list_files(args.root)
    if args.max_basins: entries=dict(list(sorted(entries.items()))[:args.max_basins])
    elif len(entries)!=1957:
        raise RuntimeError(f'Expected 1957 gauge CSVs, found {len(entries)}; refusing to silently omit basins')
    annual=[];windows=[];errors=[]
    for idx,((source,id_),file) in enumerate(sorted(entries.items()),1):
        try:
            detail,fixed=calculate_one(source,id_,file,args)
            annual.extend(detail);windows.append(fixed)
        except Exception as exc:
            errors.append(dict(source=source,basin_id=id_,file=file.relative_to(args.root).as_posix(),error=str(exc)))
        if idx%100==0 or idx==len(entries):
            print(f'Processed {idx}/{len(entries)}, errors={len(errors)}',flush=True)
    output.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(errors,columns=['source','basin_id','file','error']).to_csv(output/'04_File_Errors.csv',index=False,encoding='utf-8-sig')
    if errors:
        print(f'ERRORS: {len(errors)} basins; inspect 04_File_Errors.csv. No publication-ready outputs written.',file=sys.stderr)
        sys.exit(2)
    detail=pd.DataFrame(annual)
    reference=pd.DataFrame(windows)
    if not args.max_basins and (len(detail)!=1957*41 or len(reference)!=1957):
        raise RuntimeError('Annual table dimensions mismatch')
    detail.to_csv(output/'01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv',index=False,encoding='utf-8-sig',float_format='%.12g')
    reference.to_csv(output/'02_Basin_Fixed_Season_Windows_QC.csv',index=False,encoding='utf-8-sig',float_format='%.12g')
    fields=('t_ow','t_swemax','SWE_max_mm','trss_dynamic_centroid','trms_dynamic_centroid','trss_fixed_centroid','trms_fixed_centroid','accumulation_fixed_temperature_C','melt_fixed_temperature_C')
    stats=[]
    for f in fields:
        stats.append({'metric':f,'valid_basin_water_years':int(detail[f].notna().sum()),
                      'basins_with_any_valid_year':int(detail.loc[detail[f].notna(),'catchment_id'].nunique()),
                      'total_basin_water_years':len(detail)})
    pd.DataFrame(stats).to_csv(output/'03_Indicator_Completeness_Summary.csv',index=False,encoding='utf-8-sig')
    print('DONE. Output:',output)
    print(reference[['accumulation_n_reference_years','melt_n_reference_years']].describe().to_string())
    print(pd.DataFrame(stats).to_string(index=False))
    for name in ('accumulation','melt'):
        print(f'{name}: clipped starts={int(reference[f"{name}_n_cross_WY_clipped_start"].sum())}, '
              f'clipped ends={int(reference[f"{name}_n_cross_WY_clipped_end"].sum())}; '
              f'fixed windows={int(reference[f"{name}_fixed_start_noleap"].notna().sum())} basins')
    print('NOTE: Cross-WY windows are clipped to WY for annual centroids; raw season dates and clipping status retained for QC.')
    print('NOTE: Step1 does not estimate associations. Use final RoS flood matching outputs in Step2.')

if __name__=='__main__':
    main()
