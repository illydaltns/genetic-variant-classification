"""Exact full-column distribution summaries and comparable scalar correlations."""
import re

import numpy as np
import pandas as pd

from .clinvar_io import ident, sql_string
from .dbnsfp_io import TABLES

CORR_PRIORITY=['GERP++_RS','GERP++_NR','phyloP100way_vertebrate','phyloP30way_mammalian',
'phyloP17way_primate','phastCons100way_vertebrate','phastCons30way_mammalian',
'phastCons17way_primate','SiPhy_29way_logOdds','CADD_raw','CADD_raw_rankscore','CADD_phred',
'REVEL_score','REVEL_rankscore','MetaSVM_score','MetaSVM_rankscore','MetaLR_score','M-CAP_score',
'PrimateAI_score','ClinPred_score','BayesDel_addAF_score','BayesDel_noAF_score','DANN_score',
'SIFT_converted_rankscore','Polyphen2_HDIV_rankscore','FATHMM_converted_rankscore','LRT_converted_rankscore']
EXPECTED={
    'SIFT_score':(0,1),'SIFT4G_score':(0,1),'Polyphen2_HDIV_score':(0,1),'Polyphen2_HVAR_score':(0,1),
    'REVEL_score':(0,1),'MetaLR_score':(0,1),'M-CAP_score':(0,1),'PrimateAI_score':(0,1),
    'ClinPred_score':(0,1),'MutPred_score':(0,1),'SiPhy_29way_pi':(0,1),'DANN_score':(0,1),'CADD_phred':(0,None),
}


def number_sql(column):
    return f'try_cast(trim({ident(column)}) AS DOUBLE)'


def bounds(name):
    if name in EXPECTED:
        return EXPECTED[name]
    if name.startswith('phastCons') or name.endswith('rankscore') or re.search(r'(?:^|_)AF(?:$|_)',name):
        return 0,1
    return None,None


def describe(values,name,n,missing,partly,kind):
    lo,hi=bounds(name)
    p=np.quantile(values,[.01,.05,.25,.5,.75,.95,.99])
    iqr=p[4]-p[2]
    result=dict(column=name,unit=kind,valid=len(values),missing_rows=missing,partly_missing_rows=partly,
      source_rows=n,minimum=float(values.min()),maximum=float(values.max()),mean=float(values.mean()),
      median=float(p[3]),std=float(values.std(ddof=1)) if len(values)>1 else None,
      variance=float(values.var(ddof=1)) if len(values)>1 else None,
      p01=p[0],p05=p[1],p25=p[2],p50=p[3],p75=p[4],p95=p[5],p99=p[6],iqr=iqr,
      below_iqr=int(np.count_nonzero(values<p[2]-1.5*iqr)),
      above_iqr=int(np.count_nonzero(values>p[4]+1.5*iqr)),
      below_p01=int(np.count_nonzero(values<p[0])),above_p99=int(np.count_nonzero(values>p[6])),
      expected_min=lo,expected_max=hi,
      outside_expected=int(np.count_nonzero(values<lo))+(int(np.count_nonzero(values>hi)) if hi is not None else 0)
          if lo is not None else None)
    series=pd.Series(values,copy=False)
    if len(values)>3 and values.min()!=values.max():
        result.update(skew=float(series.skew()),kurtosis=float(series.kurt()))
    return result


def common(frame):
    ok=frame.notna().to_numpy(dtype=np.float64)
    return pd.DataFrame((ok.T@ok).astype(np.int64),index=frame.columns,columns=frame.columns)


def statistics(db,fields):
    eligible=fields.loc[fields.group.isin(['A','B','C']) & (fields.inferred_dtype.isin(['Sayısal skaler','Sayısal liste']) |
        (fields.expected_numeric & (fields.non_numeric_components<fields.components-fields.missing_components)))]
    output=[]
    for row in eligible.itertuples():
        if row.multi_rows:
            projection=f"""SELECT try_cast(trim(x) AS DOUBLE) v FROM raw,
                unnest(regexp_split_to_array({ident(row.column)},{sql_string(row.separator)})) t(x)"""
        else:
            projection=f'SELECT {number_sql(row.column)} v FROM raw'
        values=db.execute(f'SELECT v FROM ({projection}) WHERE isfinite(v)').fetchnumpy()['v']
        if len(values):
            output.append(describe(values,row.column,row.total,row.fully_missing,row.partly_missing,
                                   'Ayrılmış bileşen' if row.multi_rows else 'Ham satır / skaler'))
    pd.DataFrame(output).to_csv(TABLES/'numeric_statistics.csv',index=False)
    names=[c for c in CORR_PRIORITY if c in set(eligible.loc[eligible.multi_rows==0].column)]
    fields_sql=', '.join(f'try_cast(trim(n.{ident(c)}) AS DOUBLE) {ident(c)}' for c in names)
    frame=db.execute(f"""SELECT {fields_sql} FROM normalized n JOIN variants v USING(variant_key)
        WHERE v.source_rows=1 ORDER BY n.row_id""").df()
    frame=frame.replace([np.inf,-np.inf],np.nan)
    constant=[c for c in frame if frame[c].nunique(dropna=True)<2]
    frame=frame.drop(columns=constant)
    sample=frame.sample(n=min(50000,len(frame)),random_state=2026)
    display_sample=sample.sample(n=min(10000,len(sample)),random_state=22)
    display_sample.to_csv(TABLES/'score_display_sample.csv',index=False)
    associations=[]
    for method,data in [('pearson',frame),('spearman',sample)]:
        pair_count=common(data)
        matrix=data.corr(method=method,min_periods=10)
        matrix.to_csv(TABLES/f'{method}.csv')
        pair_count.to_csv(TABLES/f'{method}_pair_counts.csv')
        for i,x in enumerate(matrix.columns):
            for y in matrix.columns[i+1:]:
                coefficient=matrix.at[x,y]
                if abs(coefficient)>.80:
                    associations.append(dict(method=method,x=x,y=y,coefficient=coefficient,
                        n=pair_count.at[x,y],above_090=abs(coefficient)>.90))
    pd.DataFrame(associations,columns=['method','x','y','coefficient','n','above_090']).sort_values(
        ['method','coefficient'],ascending=[True,False]).to_csv(TABLES/'strong_correlations.csv',index=False)
    return dict(profiled_fields=len(output),pearson_rows=len(frame),spearman_rows=len(sample),
                graph_sample_rows=len(display_sample),constant_fields=constant,correlated_fields=list(frame.columns),
                spearman_seed=2026,strong_pairs_080=len(associations),
                strong_pairs_090=sum(bool(row['above_090']) for row in associations))

