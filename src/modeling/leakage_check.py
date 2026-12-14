"""Follow-up checks on the leakage audit (sets c and d, temporal subset, indirect leakage via CADD).

1. Exact column lists of sets c and d (and the tuned main set) mapped to risk classes; code-level
   check that c holds no high-risk / uncertain tool column (raw, rankscore, converted, _pred) and
   no missing indicator of such a column.
2. Temporal subset: prevalence, ROC-AUC, MCC, PR-AUC / prevalence and prevalence-adjusted PR-AUC
   (benign variants re-weighted to the prevalence of the full test part).
3. Rough non-ClinVar evidence check: ClinVar OtherIDs cross-references to UniProtKB (humsavar VAR_
   identifiers) and OMIM allelic variants among post-2020 test variants.
4. c− = c without CADD/DANN/Eigen (scores that take SIFT/PolyPhen-2-like inputs).

    python -X utf8 -m src.modeling.leakage_check
"""
import json
import re

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, matthews_corrcoef, roc_auc_score

from ..data_processing.clinvar_io import ROOT
from ..utils.resource_monitor import atomic_json
from . import core, leakage, tuning
from .experiments import CONFIG, load_data, run_one

TABLES = ROOT/'reports/tables/modeling'
CANDIDATES = ROOT/'data/interim/clinvar/clinvar_grch38_snv_candidates.parquet'
MANIFEST = ROOT/'reports/manifests/leakage_check_manifest.json'
RISKY = re.compile(r'polyphen|fathmm|deogen|bayesdel|mutationtaster|revel|clinpred|metasvm|metalr|m-cap|mpc|vest|mvp|mutpred|_pred$', re.I)
INDIRECT = ['CADD_raw', 'CADD_phred', 'DANN_score', 'Eigen-raw_coding_rankscore', 'Eigen-PC-raw_coding_rankscore']
MODELS = ['logistic_regression', 'lightgbm', 'xgboost']


def adjusted_ap(y, s, target):
    """PR-AUC after re-weighting benign variants so that the weighted prevalence equals target."""
    y = np.asarray(y)
    p = y.mean()
    w = np.where(y == 1, 1.0, (p / (1 - p)) * ((1 - target) / target))
    return float(average_precision_score(y, s, sample_weight=w))


def main(n_boot=1000):
    config = json.loads(CONFIG.read_text(encoding='utf-8'))
    df, splits = load_data(config)
    sets = leakage.feature_sets(config)
    sets['c−: c − CADD/DANN/Eigen'] = [c for c in sets['c: a + Düşük + Orta'] if c not in INDIRECT]
    risk_of = {col: t[2] for t in leakage.TOOLS for col in t[1]}
    group_of = {col: g for g, cols in core.group_features(config, include_high_risk=True).items() for col in cols}
    rows = []
    for name in ('c: a + Düşük + Orta', 'd: mevcut tam set', 'c−: c − CADD/DANN/Eigen'):
        for col in sets[name]:
            rows.append(dict(feature_set=name, column=col, group=group_of.get(col, '?'),
                             risk=risk_of.get(col, 'G4 dışı (düşük)'), flagged=bool(RISKY.search(col))))
    cols = pd.DataFrame(rows)
    cols.to_csv(TABLES/'leakage_check_columns.csv', index=False)
    main_set = tuning.feature_sets(json.loads(tuning.CONFIG2.read_text(encoding='utf-8')))['temel+G4+G5'][0]
    c = sets['c: a + Düşük + Orta']
    # transformed column names of a fitted pipeline (missing indicators, one-hot) for set c
    pipe, *_ = run_one('xgboost', c, True, df, splits['gene'], True, with_cv=False)
    transformed = core.transformed_names(pipe)
    checks = dict(
        c_flagged_columns=cols[(cols.feature_set.str.startswith('c:')) & cols.flagged].column.tolist(),
        c_high_or_uncertain=cols[(cols.feature_set.str.startswith('c:')) & cols.risk.isin(['Yüksek', 'Belirsiz'])].column.tolist(),
        c_transformed_flagged=[n for n in transformed if RISKY.search(n.split('__', 1)[1])],
        c_n_columns=len(c), c_n_transformed=len(transformed),
        d_high_or_uncertain=cols[(cols.feature_set.str.startswith('d:')) & cols.risk.isin(['Yüksek', 'Belirsiz'])].column.tolist(),
        main_tuned_set_equals_c=sorted(main_set) == sorted(c),
        main_minus_c=sorted(set(main_set) - set(c)), c_minus_main=sorted(set(c) - set(main_set)))
    if checks['c_flagged_columns'] or checks['c_high_or_uncertain'] or checks['c_transformed_flagged']:
        raise ValueError(f'c setinde riskli sütun bulundu: {checks}')

    # temporal subset + c− --------------------------------------------------------------
    in2020 = leakage.temporal_flags(df.variant_key)
    cv = pd.read_parquet(CANDIDATES, columns=['variant_key', 'OtherIDs']).drop_duplicates('variant_key').set_index('variant_key').OtherIDs
    other = df.variant_key.map(cv).fillna('')
    uniprot, omim = other.str.contains('UniProtKB').to_numpy(), other.str.contains('OMIM').to_numpy()
    split = splits['gene']
    te = split == 'test'
    y_all = df.label.to_numpy()
    prev_full = y_all[te].mean()
    subsets = {'tüm test': np.ones(te.sum(), bool), '2020 öncesi (ClinVar 2020-06-09\'da var)': in2020[te],
               '2020 sonrası': ~in2020[te], '2020 sonrası ve UniProt/OMIM bağlantısı yok': ~in2020[te] & ~uniprot[te] & ~omim[te]}
    res = []
    for name in ('a: temel+G5 (G4 yok)', 'b: a + Düşük', 'c−: c − CADD/DANN/Eigen', 'c: a + Düşük + Orta', 'c+: c + Belirsiz', 'd: mevcut tam set'):
        for model in MODELS:
            _, s, y, t, _ = run_one(model, sets[name], True, df, split, True)
            for sub, m in subsets.items():
                yy, ss = y[m], s[m]
                r = dict(feature_set=name, model=model, subset=sub, n=int(m.sum()), pathogenic=int(yy.sum()), prevalence=float(yy.mean()),
                         pr_auc=average_precision_score(yy, ss), pr_auc_over_prevalence=average_precision_score(yy, ss) / yy.mean(),
                         pr_auc_adjusted=adjusted_ap(yy, ss, prev_full), roc_auc=roc_auc_score(yy, ss),
                         mcc=matthews_corrcoef(yy, ss >= t))
                if sub == 'tüm test' or sub == '2020 sonrası':
                    ci = core.bootstrap_ci(yy, ss, t, n=n_boot)
                    r.update(pr_auc_lo=ci['pr_auc_lo'], pr_auc_hi=ci['pr_auc_hi'], mcc_lo=ci['mcc_lo'], mcc_hi=ci['mcc_hi'])
                res.append(r)
            print(f'{name:28s} {model:20s} PR-AUC {res[-4]["pr_auc"]:.3f} | 2020 sonrası {res[-2]["pr_auc"]:.3f}', flush=True)
    res = pd.DataFrame(res)
    res.to_csv(TABLES/'leakage_check_results.csv', index=False)

    # tuned final XGBoost on the main protocol (70/15/15) with and without CADD/DANN/Eigen
    config2 = json.loads(tuning.CONFIG2.read_text(encoding='utf-8'))
    gs = df.variant_key.map(pd.read_parquet(tuning.SPLIT_FILES['gene']).set_index('variant_key').split).to_numpy()
    params = json.loads(tuning.PARAMS.read_text(encoding='utf-8'))['xgboost']['params']
    new = ~in2020
    fin = []
    for name, feats in (('ana set (= c)', main_set), ('ana set − CADD/DANN/Eigen', [f for f in main_set if f not in INDIRECT])):
        row, sub, _ = tuning.evaluate('xgboost', params, feats, True, df, gs, n_boot, extra_mask=new)
        fin.append(dict(feature_set=name, subset='tüm test', **row))
        fin.append(dict(feature_set=name, subset='2020 sonrası', **sub))
    pd.DataFrame(fin).to_csv(TABLES/'leakage_check_final_model.csv', index=False)
    info = dict(checks=checks, test_n=int(te.sum()), prevalence_full=float(prev_full),
                cohort_uniprot=int(uniprot.sum()), cohort_omim=int(omim.sum()),
                post2020_test_uniprot=int((uniprot & ~in2020 & te).sum()), post2020_test_omim=int((omim & ~in2020 & te).sum()),
                post2020_test=int((~in2020 & te).sum()))
    atomic_json(MANIFEST, info)
    print(json.dumps(info, ensure_ascii=False, indent=1))


if __name__ == '__main__':
    main()
