#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""R2C8 Step 2A: within-basin Spearman associations with annual maximum RoS flood date.

Inputs (repository-relative defaults):
  01_RoS_Flood_Identification/Output/按窗口输出/07天/统一7天/04_水文年RoS洪水特征.csv
  02_RoS_Timing_Trends/Output/TheilSen_MK趋势_Z校正/统一7天/01_RoS逐流域TheilSen_MK趋势.csv
  04_Hydroclimatic_Factors/Output/01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv

Run from the repository root:
  python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py
  python 05_Hydroclimatic_Correlations/Code/calculate_hydroclimatic_correlations.py --test

Notes:
* This is the UNIFORM 7-DAY analysis and must not be mislabeled as area-dependent windows.
* Basin eligibility and trend groups come from the authoritative original 7-day trend table.
  All >=10-year eligible basins are matched strictly; the study has 1,215.
  Use --strict-1215 or --strict-original-groups to enforce the study counts.
* The primary annual flood time is the ORIGINAL ordinal column (Oct 1 = 1).
  Preserve source ordinals 1..366, even in 365-day water years, to
  reproduce the original trend pipeline. Source ordinals exceeding the actual water-year length are
  explicitly flagged for the calendar comparison; never silently clamp or discard them.
  Calendar dates, when supplied, are separately converted to ordinal for QC only.
  Calendar dates are independently audited against the original ordinal (including leap years).
* Each basin/metric uses pairwise complete annual observations, n>=10.
* Two-sided scipy.stats.spearmanr p-values and BH FDR adjusted q-values
  across all estimable basin x metric tests (global family of five factors).
* Raw p-values can be anti-conservative under serial dependence/trends;
  associations are exploratory and cannot establish causality.
"""
import argparse
import math
import re
from datetime import datetime, date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
MODULE_DIR = HERE.parent
ROOT = MODULE_DIR.parent
SOURCES = ('Canada_ERA5MET_Q','GRDC_ERA5MET_Q','UNHRUS_ERA5MET_Q','USGS_ERA5MET_Q')
FACTORS = {
    't_ow': ('t_ow', 'Onset of seasonal warming'),
    't_swemax': ('t_swemax', 'Timing of maximum SWE'),
    'SWE_max': ('SWE_max_mm', 'Annual maximum SWE (mm)'),
    't_rss': ('trss_dynamic_centroid', 'Accumulation-season rainfall centroid'),
    't_rms': ('trms_dynamic_centroid', 'Melt-season rainfall centroid'),
}
YEARS = range(1980, 2021)
MIN_PAIRS = 10
FLOOD_ORDINAL_COL = "年度最大RoS洪峰位置（水文年第几天）"
FLOOD_CALENDAR_COL = "年度最大RoS洪峰日期"
TREND_SLOPE_COL = "Theil–Sen趋势斜率（天/十年）"
TREND_YEARS_COL = "用于趋势分析的水文年数"


def read_csv(path):
    for enc in ('utf-8-sig','gb18030','cp1252'):
        try:
            return pd.read_csv(path,encoding=enc,dtype=str,low_memory=False)
        except UnicodeDecodeError:
            pass
    raise ValueError(f'Cannot decode CSV: {path}')


def clean_text(x):
    return str(x).strip() if pd.notna(x) else ''


def norm_id(src, basin):
    s=clean_text(src)
    b=clean_text(basin)
    if s == 'USGS_ERA5MET_Q':
        m=re.fullmatch(r'(\d{7,8})(?:\.0+)?',b)
        if m:b=m.group(1).zfill(8)
    return b


def make_key(source,ident):
    return clean_text(source)+'|'+norm_id(source,ident)


def annual_columns(df):
    def get(opts):
        return next((c for c in opts if c in df.columns),None)
    source=get(('数据来源','source','data_source'))
    basin=get(('流域ID','basin_id','original_id'))
    year=get(('水文年','water_year','WY'))
    if not all((source,basin,year)):
        raise ValueError(f'Annual flood CSV lacks source/basin/year fields. Columns: {df.columns.tolist()}')
    return source,basin,year


def parse_date_one(x):
    s=clean_text(x)
    if not s or s.lower() in ('nan','nat','none','null','na','--','-'):
        return pd.NaT
    s=s.replace('年','-').replace('月','-').replace('日','').replace('.','-')
    # Prefer year-first dates; no ambiguous mm/dd parsing.
    m=re.match(r'^(\d{4})[-/](\d{1,2})[-/](\d{1,2})(?:\s|T|$)',s)
    if m:
        try:return pd.Timestamp(year=int(m[1]),month=int(m[2]),day=int(m[3]))
        except ValueError:raise ValueError(f'Invalid flood date: {s}')
    if re.fullmatch(r'\d{8}',s):
        try:return pd.Timestamp(datetime.strptime(s,'%Y%m%d'))
        except ValueError:raise ValueError(f'Invalid flood date: {s}')
    raise ValueError(f'Unrecognized flood date: {s!r}')


def has_calendar_sample(series):
    sample=[clean_text(v) for v in series if clean_text(v)][:30]
    return bool(sample) and sum(bool(re.match(r'^\d{4}[-/]\d{1,2}[-/]\d{1,2}',s) or re.fullmatch(r'\d{8}',s)) for s in sample)>=max(1,len(sample)*.8)


def choose_flood_column(df, user_selected):
    if user_selected:
        if user_selected not in df.columns:
            raise ValueError(f'Provided --flood-date-column not found: {user_selected}. Columns: {df.columns.tolist()}')
        c=user_selected
        return c, 'calendar' if has_calendar_sample(df[c].dropna()) else 'ordinal'
    skip_terms=('最小','开始','结束','均值','等权','洪峰加权','次数','阈值','斜率','p值','趋势')
    date_candidates=[]
    ordinal_candidates=[]
    for c in df.columns:
        low=str(c).lower()
        is_peak=('年度最大' in c or ('annual' in low and 'max' in low)) and ('ros' in low or '洪' in c)
        if not is_peak or any(word in low for word in skip_terms):continue
        if ('日期' in c or 'date' in low) and has_calendar_sample(df[c].dropna()):
            date_candidates.append(c)
        elif ('位置' in c or '第几天' in c or '日序' in c or 'day' in low):
            ordinal_candidates.append(c)
    if len(date_candidates)==1:return date_candidates[0],'calendar'
    if len(date_candidates)>1:
        raise ValueError(f'Multiple possible annual maximum flood date columns: {date_candidates}; specify --flood-date-column')
    if len(ordinal_candidates)==1:return ordinal_candidates[0],'ordinal'
    raise ValueError('Cannot uniquely detect annual maximum RoS flood date/day column. '
                     f'Candidates dates={date_candidates}, ordinals={ordinal_candidates}. '
                     'Use --flood-date-column "exact column name". '
                     f'Available columns: {df.columns.tolist()}')


def date_to_wy_day(ts,wy):
    if pd.isna(ts):return np.nan
    actual_wy=ts.year + int(ts.month>=10)
    if actual_wy!=wy:
        raise ValueError(f'Flood date {ts.date()} falls in WY{actual_wy}, row claims WY{wy}')
    start=pd.Timestamp(year=wy-1,month=10,day=1)
    return float((ts-start).days+1)


def calculate_flood_days(annual,year_col,flood_col,mode):
    strings=annual[flood_col].map(clean_text)
    missing=strings.eq('')|strings.str.lower().isin(('nan','nat','none','null','na','--','-'))
    out=np.full(len(annual),np.nan)
    for k, (txt,miss,wy) in enumerate(zip(strings,missing,annual['water_year'])):
        if miss:continue
        if mode=='calendar':
            out[k]=date_to_wy_day(parse_date_one(txt),int(wy))
        else:
            try:v=float(txt)
            except ValueError:raise ValueError(f'Invalid flood day ordinal at row {k+2}: {txt!r}')
            if not (math.isfinite(v) and v.is_integer()):
                raise ValueError(f'Non-integer flood day at row {k+2}: {txt}')
            days=(pd.Timestamp(year=int(wy),month=10,day=1)-pd.Timestamp(year=int(wy)-1,month=10,day=1)).days
            # Preserve source 366 in 365-day water years for reproducibility;
            # these values are flagged as calendar-impossible downstream.
            if not 1<=v<=366:
                raise ValueError(f'Flood day {v} outside 1..366 at row {k+2}, WY{wy}')
            out[k]=v
    return out


def bh_adjust(p):
    x=np.asarray(p,dtype=float)
    out=np.full(len(x),np.nan)
    good=np.flatnonzero(np.isfinite(x))
    if len(good)==0:return out
    ordered=good[np.argsort(x[good])]
    ranks=np.arange(1,len(ordered)+1)
    raw=x[ordered]*len(ordered)/ranks
    q=np.minimum.accumulate(raw[::-1])[::-1]
    out[ordered]=np.clip(q,0,1)
    return out


def prepare_data(args):
    annual=read_csv(args.annual_csv)
    src,basin,year=annual_columns(annual)
    if FLOOD_ORDINAL_COL not in annual.columns:
        raise ValueError(f"Missing authoritative flood ordinal column: {FLOOD_ORDINAL_COL}")
    if '窗口方案' in annual.columns:
        schemes=set(annual['窗口方案'].dropna().str.strip())-{''}
        if schemes and schemes!={'统一7天'}:
            raise ValueError(f'Annual flood CSV contains mixed window schemes: {schemes}')
    if '匹配窗口长度（天）' in annual.columns:
        widths=pd.to_numeric(annual['匹配窗口长度（天）'],errors='coerce').dropna().unique()
        if len(widths) and not np.all(widths==7):
            raise ValueError(f'Annual table includes non-7-day windows: {widths}')
    annual['water_year']=pd.to_numeric(annual[year],errors='raise').astype(int)
    if not annual['water_year'].isin(YEARS).all():raise ValueError('Water years outside 1980..2020')
    annual['key']=[make_key(s,b) for s,b in zip(annual[src],annual[basin])]
    if annual.duplicated(['key','water_year']).any():
        raise ValueError('Duplicate source + basin + WY in annual table')
    # Main outcome must be precisely the original source column used for Theil-Sen.
    annual['flood_dowy']=calculate_flood_days(annual,year,FLOOD_ORDINAL_COL,'ordinal')
    annual['actual_wy_days']=annual['water_year'].map(
        lambda wy: (pd.Timestamp(year=int(wy),month=10,day=1)-
                    pd.Timestamp(year=int(wy)-1,month=10,day=1)).days)
    annual['ordinal_exceeds_real_wy']=annual['flood_dowy'].notna() & (
        annual['flood_dowy']>annual['actual_wy_days'])
    annual['ordinal_invalid_reason']=np.where(annual['ordinal_exceeds_real_wy'],
        'Original ordinal exceeds real water-year length; retained for source consistency', '')
    n_calendar_invalid=int(annual['ordinal_exceeds_real_wy'].sum())
    if n_calendar_invalid:
        print(f'WARNING: {n_calendar_invalid} rows have source ordinal 366 in 365-day WY. '
              'Retaining source values, outputting dedicated QC file.', flush=True)
    # Independently audit calendar dates; never overwrite main outcome.
    annual['calendar_flood_dowy']=np.nan
    if FLOOD_CALENDAR_COL in annual.columns:
        annual['calendar_flood_dowy']=calculate_flood_days(annual,year,FLOOD_CALENDAR_COL,'calendar')
    annual['date_minus_ordinal']=annual['calendar_flood_dowy']-annual['flood_dowy']
    both=annual['flood_dowy'].notna()&annual['calendar_flood_dowy'].notna()
    annual['date_ordinal_disagree']=both&(~np.isclose(annual['flood_dowy'],annual['calendar_flood_dowy'],atol=1e-9))
    annual['only_ordinal']=annual['flood_dowy'].notna()&annual['calendar_flood_dowy'].isna()
    annual['only_calendar']=annual['flood_dowy'].isna()&annual['calendar_flood_dowy'].notna()

    # Original THEIL-SEN results are authoritative for basin selection + trend labels.
    trends=read_csv(args.trend_csv)
    required=['数据来源','流域ID',TREND_YEARS_COL,TREND_SLOPE_COL]
    missing=[c for c in required if c not in trends.columns]
    if missing:raise ValueError(f'Original trend CSV lacks columns: {missing}')
    if '窗口方案' in trends.columns:
        schemes=set(trends['窗口方案'].dropna().str.strip())-{''}
        if schemes and schemes!={'统一7天'}:
            raise ValueError(f'Trend CSV is not uniform 7 day: {schemes}')
    if '匹配窗口长度（天）' in trends.columns:
        t_widths=pd.to_numeric(trends['匹配窗口长度（天）'],errors='coerce').dropna().unique()
        if len(t_widths) and not np.all(t_widths==7):
            raise ValueError(f'Trend CSV includes non-7-day windows: {t_widths}')
    trends['key']=[make_key(s,b) for s,b in zip(trends['数据来源'],trends['流域ID'])]
    if trends.key.duplicated().any():raise ValueError('Duplicate source + basin in original trend file')
    trends['original_n_years']=pd.to_numeric(trends[TREND_YEARS_COL],errors='coerce')
    trends['flood_slope_days_per_decade']=pd.to_numeric(trends[TREND_SLOPE_COL],errors='coerce')
    candidates=trends.loc[trends.original_n_years>=args.min_years].copy()
    bad=candidates.loc[~np.isfinite(candidates['flood_slope_days_per_decade'])]
    if len(bad):raise ValueError(f'{len(bad)} original eligible trends have missing slopes')
    candidates['flood_trend_group']=np.select([candidates.flood_slope_days_per_decade>0,
        candidates.flood_slope_days_per_decade<0],['positive','negative'],default='zero')
    expected_counts=candidates.flood_trend_group.value_counts().to_dict()
    print('Authoritative original trend groups:',expected_counts,flush=True)
    if args.strict_1215 and len(candidates)!=1215:
        raise ValueError(f'Expected 1215 basins in original trend file; got {len(candidates)}')
    if args.strict_original_groups and (len(candidates)!=1215 or expected_counts.get('positive',0)!=542 or
             expected_counts.get('negative',0)!=605 or expected_counts.get('zero',0)!=68):
        raise ValueError('Original trend groups differ from expected 542 / 605 / 68')
    original=candidates[[
        'key','original_n_years','flood_slope_days_per_decade','flood_trend_group']].copy()
    annual_counts=annual.groupby('key').flood_dowy.count().rename('n_flood_years_annual')
    original=original.merge(annual_counts,left_on='key',right_index=True,how='left',validate='one_to_one')
    missing_keys=original.loc[original.n_flood_years_annual.isna(),'key']
    if len(missing_keys):
        raise ValueError(f'{len(missing_keys)} original trend basins missing in annual CSV; first: {missing_keys.head(10).tolist()}')
    count_bad=original.loc[original.original_n_years!=original.n_flood_years_annual]
    if len(count_bad):
        raise ValueError(f'{len(count_bad)} basins differ in annual event-year counts vs original trends. First:\n'
                         +count_bad.head(12).to_string(index=False))
    annual=annual.loc[annual.key.isin(set(original.key))].copy()
    annual=annual[['key','water_year','flood_dowy','calendar_flood_dowy','date_minus_ordinal',
                   'date_ordinal_disagree','only_ordinal','only_calendar',
                   'actual_wy_days','ordinal_exceeds_real_wy','ordinal_invalid_reason',src,basin]].rename(columns={
                   src:'source_annual',basin:'basin_id_annual'})
    factors=read_csv(args.factors_csv)
    needed=['source','basin_id','water_year',*[c for c,_ in FACTORS.values()],
            'trss_fixed_centroid','trms_fixed_centroid','accumulation_window_clip_status',
            'season_vs_annual_peak_different']
    missing=[c for c in needed if c not in factors]
    if missing:raise ValueError(f'Step1 V2 columns missing: {missing}')
    factors['key']=[make_key(s,b) for s,b in zip(factors.source,factors.basin_id)]
    factors['water_year']=pd.to_numeric(factors.water_year,errors='raise').astype(int)
    if factors.duplicated(['key','water_year']).any():raise ValueError('Duplicate basin/year Step1')
    keep=['key','water_year','catchment_id','season_method',*[c for c,_ in FACTORS.values()],
          'trss_fixed_centroid','trms_fixed_centroid','accumulation_window_clip_status',
          'season_vs_annual_peak_different']
    factors=factors[[c for c in keep if c in factors.columns]]
    for c,_ in FACTORS.values():factors[c]=pd.to_numeric(factors[c],errors='coerce')
    joined=annual.merge(factors,on=['key','water_year'],how='left',indicator=True,validate='one_to_one')
    absent=joined.loc[joined['_merge']!='both',['key','water_year']]
    if len(absent):raise ValueError(f'{len(absent)} annual flood rows unmatched to Step1, first:\n{absent.head(10)}')
    joined=joined.drop(columns='_merge').sort_values(['key','water_year']).reset_index(drop=True)
    joined=joined.merge(original,on='key',how='left',validate='many_to_one')
    return joined,original


def spearman_one(x,y,min_pairs):
    pairs=np.isfinite(x)&np.isfinite(y)
    n=int(pairs.sum())
    if n<min_pairs:return dict(n_pairs=n,rho=np.nan,p=np.nan,status='insufficient_pairs')
    a=x[pairs];b=y[pairs]
    if len(np.unique(a))<2 or len(np.unique(b))<2:
        return dict(n_pairs=n,rho=np.nan,p=np.nan,status='constant_variable')
    rho,p=spearmanr(a,b,alternative='two-sided')
    if not np.isfinite(rho) or not np.isfinite(p):
        return dict(n_pairs=n,rho=np.nan,p=np.nan,status='undefined')
    return dict(n_pairs=n,rho=float(rho),p=float(p),status='estimated')


def summarize_table(detail):
    res=[]
    for (factor,group),g in detail.groupby(['factor','flood_trend_group'],sort=False):
        v=g.loc[g.status.eq('estimated')]
        res.append(dict(factor=factor,trend_group=group,n_basins=len(g),n_estimable=len(v),
                        n_positive=int((v.rho>0).sum()),n_negative=int((v.rho<0).sum()),
                        n_zero=int((v.rho==0).sum()),n_p_le_005=int((v.p<=.05).sum()),
                        n_positive_p_le_005=int(((v.p<=.05)&(v.rho>0)).sum()),
                        n_negative_p_le_005=int(((v.p<=.05)&(v.rho<0)).sum()),
                        n_q_le_005=int((v.q_bh_global<=.05).sum()),
                        median_rho=float(v.rho.median()) if len(v) else np.nan,
                        mean_rho=float(v.rho.mean()) if len(v) else np.nan))
    return pd.DataFrame(res)


def write_csv(frame,path):
    frame.to_csv(path,index=False,encoding='utf-8-sig',float_format='%.12g')
    print('Saved:',path,flush=True)


def run_analysis(args):
    joined,original=prepare_data(args)
    out=args.out_dir;out.mkdir(parents=True,exist_ok=True)
    basin_rows=[];corr_rows=[];slope_diagnostics=[]
    from scipy.stats import theilslopes
    for key,g in joined.groupby('key',sort=True):
        original_row=original.loc[original.key==key].iloc[0]
        flood=g.dropna(subset=['flood_dowy'])
        x=flood.water_year.to_numpy(dtype=float)
        y=flood.flood_dowy.to_numpy(dtype=float)
        recalculated_slope=10*float(theilslopes(y,x)[0]) if len(flood)>=args.min_years else np.nan
        original_slope=float(original_row.flood_slope_days_per_decade)
        drift=recalculated_slope-original_slope
        slope_match=bool(np.isclose(recalculated_slope,original_slope,rtol=1e-8,atol=1e-8))
        recalculated_sign=('positive' if recalculated_slope>0 else 'negative' if recalculated_slope<0 else 'zero')
        original_sign=str(original_row.flood_trend_group)
        basin_rows.append(dict(key=key,source=clean_text(g.source_annual.iloc[0]),
                   basin_id=clean_text(g.basin_id_annual.iloc[0]),
                   catchment_id=clean_text(g.catchment_id.iloc[0]),
                   n_flood_years=len(flood),
                   flood_slope_days_per_decade=original_slope,
                   flood_trend_group=original_sign,
                   recomputed_from_ordinal_slope=recalculated_slope,
                   slope_difference_recomputed_minus_original=drift,
                   slope_match_original=slope_match,
                   recomputed_sign=recalculated_sign,
                   sign_match_original=(recalculated_sign==original_sign)))
        slope_diagnostics.append(dict(key=key,original_slope=original_slope,
                   recomputed_slope=recalculated_slope,difference=drift,
                   numerical_match=slope_match,original_group=original_sign,
                   recomputed_group=recalculated_sign,
                   original_n_years=int(original_row.original_n_years),
                   annual_n_years=len(flood),
                   n_calendar_ordinal_disagree=int(g.date_ordinal_disagree.sum()),
                   n_only_ordinal=int(g.only_ordinal.sum()),n_only_calendar=int(g.only_calendar.sum()),
                   n_ordinal_exceeds_real_wy=int(g.ordinal_exceeds_real_wy.sum())))
        yf=g.flood_dowy.to_numpy(dtype=float)
        for label,(col,description) in FACTORS.items():
            xf=g[col].to_numpy(dtype=float)
            stat=spearman_one(xf,yf,args.min_years)
            corr_rows.append(dict(key=key,factor=label,description=description,
                                  indicator_column=col,**stat))
    basins=pd.DataFrame(basin_rows)
    detail=pd.DataFrame(corr_rows).merge(basins,on='key',how='left',validate='many_to_one')
    detail['q_bh_global']=bh_adjust(detail.p)
    detail['q_bh_within_factor']=np.nan
    for factor,idx in detail.groupby('factor').groups.items():
        detail.loc[idx,'q_bh_within_factor']=bh_adjust(detail.loc[idx,'p'])
    cols=['source','basin_id','catchment_id','factor','description','indicator_column',
          'n_flood_years','n_pairs','rho','p','q_bh_global','q_bh_within_factor','status',
          'flood_slope_days_per_decade','flood_trend_group',
          'recomputed_from_ordinal_slope','slope_match_original','sign_match_original']
    write_csv(detail[cols],out/'01_Basin_Five_Factors_Spearman_Long.csv')
    wide=basins[['source','basin_id','catchment_id','key','n_flood_years',
                 'flood_slope_days_per_decade','flood_trend_group']].copy()
    for name in FACTORS:
        d=detail.loc[detail.factor.eq(name),['key','n_pairs','rho','p','q_bh_global','status']].copy()
        d=d.rename(columns={c:f'{name}_{c}' for c in ('n_pairs','rho','p','q_bh_global','status')})
        wide=wide.merge(d,on='key',how='left',validate='one_to_one')
    write_csv(wide.drop(columns='key'),out/'02_Basin_Five_Factors_Spearman_Wide.csv')
    summary=summarize_table(detail)
    write_csv(summary,out/'03_Spearman_By_Flood_Trend_Group.csv')
    write_csv(summary.groupby('factor',as_index=False).agg(n_basins=('n_basins','sum'),
            n_estimable=('n_estimable','sum'),n_positive=('n_positive','sum'),
            n_negative=('n_negative','sum'),n_zero=('n_zero','sum'),
            n_p_le_005=('n_p_le_005','sum'),n_positive_p_le_005=('n_positive_p_le_005','sum'),
            n_negative_p_le_005=('n_negative_p_le_005','sum'),n_q_le_005=('n_q_le_005','sum')),
              out/'04_Spearman_Overall_Summary.csv')
    write_csv(joined,out/'05_Basin_WaterYear_Matching_QC.csv')
    write_csv(basins.drop(columns='key'),out/'06_SevenDay_Basin_Trend_Group_QC.csv')
    write_csv(pd.DataFrame(slope_diagnostics),out/'08_Original_vs_Recomputed_Slope_Audit.csv')
    write_csv(joined.loc[(joined.date_ordinal_disagree)|(joined.only_ordinal)|(joined.only_calendar),
               ['key','water_year','flood_dowy','calendar_flood_dowy','date_minus_ordinal',
                'date_ordinal_disagree','only_ordinal','only_calendar']],
              out/'09_Calendar_vs_Original_Ordinal_Differences.csv')
    write_csv(joined.loc[joined.ordinal_exceeds_real_wy,
               ['key','source_annual','basin_id_annual','water_year',
                'flood_dowy','actual_wy_days','calendar_flood_dowy',
                'date_minus_ordinal','ordinal_invalid_reason']],
              out/'10_Ordinal_Outside_Actual_WaterYear.csv')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
    labs=list(FACTORS)
    vals=[detail.loc[(detail.factor==f)&detail.rho.notna(),'rho'].to_numpy() for f in labs]
    fig,ax=plt.subplots(figsize=(9.2,5.6))
    bp=ax.boxplot(vals,patch_artist=True,showfliers=False,widths=.55,
                  medianprops={'color':'#273642','linewidth':1.5},
                  boxprops={'edgecolor':'#51616D'},whiskerprops={'color':'#51616D'},
                  capprops={'color':'#51616D'})
    for b in bp['boxes']:b.set_facecolor('#A6CEE6')
    ax.axhline(0,ls='--',color='#888888',lw=.8)
    ax.set_xticks(range(1,6),[f'{f}\n(n={len(a):,})' for f,a in zip(labs,vals)])
    ax.set_ylim(-1.05,1.05)
    ax.set_ylabel("Within-catchment Spearman's rho")
    ax.set_title('Annual maximum RoS flood timing vs. five hydrometeorological factors')
    ax.spines[['top','right']].set_visible(False)
    ax.yaxis.grid(True,alpha=.17)
    fig.tight_layout()
    for ext in ('png','pdf'):
        dest=out/f'07_Five_Factors_Spearman_Distributions.{ext}'
        fig.savefig(dest,dpi=300,facecolor='white')
        print('Saved:',dest,flush=True)
    plt.close(fig)
    print('Original-source basin groups:',basins.flood_trend_group.value_counts().to_dict())
    mismatch=basins.loc[~basins.slope_match_original]
    signmismatch=basins.loc[~basins.sign_match_original]
    print('Original ordinal vs original Theil-Sen slope mismatch:',len(mismatch),'out of',len(basins))
    print('Original ordinal vs original trend SIGN mismatch:',len(signmismatch),'out of',len(basins))
    print('Calendar/ordinal mismatched rows:',int(joined.date_ordinal_disagree.sum()))
    print('Calendar-impossible source ordinal rows retained for consistency:',
          int(joined.ordinal_exceeds_real_wy.sum()))
    print('Only ordinal / only calendar:',int(joined.only_ordinal.sum()),int(joined.only_calendar.sum()))
    if len(mismatch):
        print('WARNING: Some recomputed Theil-Sen slopes do not match original despite use of the original ordinal field. '
              'Please inspect 08 and 09 QC tables and compare with the original trend-generating code.',flush=True)
    print('Total estimable tests:',int(detail.p.notna().sum()))
    print('OUTPUT:',out)


def selftest():
    # Year boundary, leap, and double-sided Spearman.
    assert date_to_wy_day(pd.Timestamp('1979-10-01'),1980)==1
    assert date_to_wy_day(pd.Timestamp('1980-02-29'),1980)==152
    assert date_to_wy_day(pd.Timestamp('1980-09-30'),1980)==366
    try:date_to_wy_day(pd.Timestamp('1981-01-10'),1980)
    except ValueError:pass
    else:raise AssertionError('Wrong WY should fail')
    n=20
    a=np.arange(n,dtype=float);b=a[::-1]
    s=spearman_one(a,b,10)
    assert s['rho']==-1 and s['n_pairs']==n
    q=bh_adjust([.01,.03,.2,np.nan])
    assert np.allclose(q[:3],[.03,.045,.2]) and np.isnan(q[3])
    test=pd.DataFrame({'数据来源':['Canada_ERA5MET_Q']*2,'流域ID':['01AD002']*2,
                       '水文年':['1980','1981'],
                       '年度最大RoS洪峰日期':['1980/04/12','1981/05/01']})
    c,m=choose_flood_column(test,None)
    assert c=='年度最大RoS洪峰日期' and m=='calendar'
    nonleap=pd.DataFrame({'water_year':[2010]})
    nonleap[FLOOD_ORDINAL_COL]=['366']
    assert calculate_flood_days(nonleap,'water_year',FLOOD_ORDINAL_COL,'ordinal')[0]==366
    assert (pd.Timestamp('2010-10-01')-pd.Timestamp('2009-10-01')).days==365
    print('Self-test passed: WY day conversion, leap year, source 366 in nonleap WY, Spearman, BH, date detection')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=ROOT,help='Repository root for default input and output paths')
    p.add_argument('--annual-csv',type=Path,default=None)
    p.add_argument('--factors-csv',type=Path,default=None)
    p.add_argument('--out-dir',type=Path,default=None)
    p.add_argument('--trend-csv',type=Path,default=None,
                   help='Authoritative 7-day original Theil-Sen basin trends CSV')
    p.add_argument('--min-years',type=int,default=MIN_PAIRS)
    p.add_argument('--strict-1215',action='store_true',help='Fail if original trends include other than 1215 eligible basins')
    p.add_argument('--strict-original-groups',action='store_true',
                   help='Fail unless eligible original trend groups are 542/605/68')
    p.add_argument('--test',action='store_true')
    args=p.parse_args()
    if args.test:selftest();return
    if args.min_years<3:p.error('min-years must be >=3')
    base=args.root
    args.annual_csv=args.annual_csv or base/'01_RoS_Flood_Identification'/'Output'/'按窗口输出'/'07天'/'统一7天'/'04_水文年RoS洪水特征.csv'
    args.trend_csv=args.trend_csv or base/'02_RoS_Timing_Trends'/'Output'/'TheilSen_MK趋势_Z校正'/'统一7天'/'01_RoS逐流域TheilSen_MK趋势.csv'
    args.factors_csv=args.factors_csv or base/'04_Hydroclimatic_Factors'/'Output'/'01_Basin_WaterYear_Five_Factors_Dynamic_Fixed.csv'
    args.out_dir=args.out_dir or base/'05_Hydroclimatic_Correlations'/'Output'/'Step2A_Five_Factors_Spearman_SevenDay'
    for f in (args.annual_csv,args.factors_csv,args.trend_csv):
        if not f.is_file():p.error(f'Input not found: {f}')
    run_analysis(args)


if __name__=='__main__':main()
