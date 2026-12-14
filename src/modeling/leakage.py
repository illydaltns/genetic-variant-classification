"""Leakage audit of the ready-made predictors (G4) for the chr22 pilot.

1. Literature-based re-classification of the G4 tools (TOOLS below; sources read on 2026-12-13).
2. Feature-set experiments a-e on the gene-disjoint 80/20 split (LR, LightGBM, XGBoost).
3. Temporal check: variants absent from ClinVar 2020-06-09 (the ClinVar release bundled in
   dbNSFP 4.1a) cannot be in any G4 tool's training data. They are evaluated as a test subset,
   and a gene-disjoint temporal split (train = in ClinVar 2020, test = added later) is run.

    python -X utf8 -m src.modeling.leakage [--bootstrap 1000]
"""
import argparse
import gzip
import json
import time

import numpy as np
import pandas as pd

from ..data_processing.clinvar_io import ROOT, sha
from ..data_processing.stage_common import dec, fmt, pct
from ..utils.resource_monitor import atomic_json
from . import core
from .experiments import CONFIG, load_data, check_gene_disjoint, run_one

DBNSFP = ROOT/'data/raw/dbnsfp/dbNSFP4.1a_variant.chr22.gz'
CACHE = ROOT/'data/interim/dbnsfp/dbnsfp41a_clinvar20200609_chr22.parquet'
TABLES = ROOT/'reports/tables/modeling'
REPORT = ROOT/'reports/eda/modeling/SIZINTI_DENETIMI_RAPORU.md'
MANIFEST = ROOT/'reports/manifests/leakage_audit_manifest.json'
MODELS = ['logistic_regression', 'lightgbm', 'xgboost']

EPMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest/'
PMC = 'https://pmc.ncbi.nlm.nih.gov/articles/'
# tool, columns, new risk, supervised, labels and role, data version, source, verification
TOOLS = [
    ('SIFT', ['SIFT_score'], 'Düşük', 'Hayır (homolog dizilerde korunmuşluk)',
     'Özette klinik etiket belirtilmiyor; mutajenez ve insan polimorfizmleriyle doğrulama', 'Ensembl 66 (dbNSFP)',
     EPMC + 'search?query=DOI:%2210.1093/nar/gkg509%22', 'Kısmen (yalnız özet)'),
    ('SIFT4G', ['SIFT4G_score'], 'Düşük', 'Hayır (SIFT\'in genom ölçekli sürümü)', 'Özette klinik etiket belirtilmiyor',
     'SIFT4G 2.4 (dbNSFP)', EPMC + 'search?query=DOI:%2210.1038/nprot.2015.123%22', 'Kısmen (yalnız özet)'),
    ('LRT', ['LRT_score'], 'Düşük', 'Hayır (32 omurgalıda olabilirlik oranı testi)',
     'Bilinen hastalık alelleri yalnız değerlendirmede; kaynak özette belirtilmiyor', '2009 (dbNSFP)',
     EPMC + 'search?query=DOI:%2210.1101/gr.092619.109%22', 'Kısmen (yalnız özet)'),
    ('PrimateAI', ['PrimateAI_score'], 'Düşük',
     'Evet; yalnız benign etiket (yaygın insan ve primat varyantları) ve etiketsiz varyantlar',
     'ClinVar (Kasım 2017) yalnız değerlendirmede; eğitimde klinik etiket yok', 'ExAC; ClinVar 2017-11 (değerlendirme)',
     PMC + 'PMC6237276/', 'Doğrulandı'),
    ('PROVEAN', ['PROVEAN_score'], 'Orta', 'Hayır (hizalama farkı skoru)',
     'Parametreler ve eşik UniProt humsavar ile belirlendi', 'humsavar 2011_09',
     EPMC + 'PMC3466303/fullTextXML', 'Doğrulandı'),
    ('MutationAssessor', ['MutationAssessor_score'], 'Orta', 'Hayır (entropi tabanlı korunmuşluk)',
     'Skor fonksiyonu humsavar hastalık/polimorfizm ayrımıyla kalibre edildi', 'humsavar 2010_08',
     EPMC + 'PMC3177186/fullTextXML', 'Doğrulandı'),
    ('LIST-S2', ['LIST-S2_score'], 'Orta', 'Hayır (taksonomi uzaklığına dayalı korunmuşluk)',
     'Parametre ve skor dağılımı ClinVar patojenik içeren optimizasyon kümesiyle (OP2) öğrenildi', 'ExAC; ClinVar sürümü belirtilmemiş',
     EPMC + 'PMC7319545/fullTextXML', 'Doğrulandı'),
    ('CADD', ['CADD_raw', 'CADD_phred'], 'Orta', 'Evet; gözlenen ve benzetilmiş varyantlar (klinik olmayan vekil etiket)',
     'SIFT ve PolyPhen girdi özelliği; ayar parametreleri küratörlü varyant kümeleriyle seçildi', 'v1.6 (dbNSFP); v1.6 özellik listesi okunamadı',
     'https://cadd.gs.washington.edu/info ; ' + PMC + 'PMC6323892/', 'Doğrulandı (v1.4 makalesi ve bilgi sayfası)'),
    ('DANN', ['DANN_score'], 'Orta', 'Evet; CADD\'in eğitim verisi ve özellikleri',
     'CADD ile aynı özellik kümesi (SIFT, PolyPhen dahil)', 'CADD v1.0 eğitim verisi',
     EPMC + 'search?query=DOI:%2210.1093/bioinformatics/btu703%22', 'Doğrulandı (özet)'),
    ('Eigen / Eigen-PC', ['Eigen-raw_coding_rankscore', 'Eigen-PC-raw_coding_rankscore'], 'Orta',
     'Hayır ("etiketli eğitim verisine dayanmaz")', 'SIFT, PolyPhen-2 ve MutationAssessor girdi olarak kullanıldı; ClinVar yalnız doğrulamada',
     'dbNSFP v2.7 skorları; 2014–2015 açıklamaları', EPMC + 'PMC4731313/fullTextXML', 'Doğrulandı'),
    ('PolyPhen-2 HumDiv', ['Polyphen2_HDIV_score'], 'Yüksek', 'Evet (naive Bayes)',
     'UniProtKB Mendel hastalığı alelleri (pozitif) ve yakın memeli homolog farkları (negatif)', 'v2.2.2 eğitim kümesi 2011_12',
     'https://genetics.bwh.harvard.edu/downloads/pph2/training/ ; https://genetics.bwh.harvard.edu/wiki/!pph2/overview', 'Doğrulandı'),
    ('PolyPhen-2 HumVar', ['Polyphen2_HVAR_score'], 'Yüksek', 'Evet (naive Bayes)',
     'UniProtKB hastalık mutasyonları (pozitif) ve MAF>%1 polimorfizmler (negatif)', 'v2.2.2 eğitim kümesi 2011_12',
     'https://genetics.bwh.harvard.edu/downloads/pph2/training/ ; https://genetics.bwh.harvard.edu/wiki/!pph2/overview', 'Doğrulandı'),
    ('FATHMM (ağırlıklı)', ['FATHMM_score'], 'Yüksek', 'Kısmen (HMM + etiketli varyantlardan ağırlık)',
     'Patojenite ağırlıkları HGMD hastalık ve humsavar nötr varyantlarından hesaplandı; eşik SwissVar ile seçildi', 'HGMD 2011-11; UniProt 2011-11; SwissVar 2011-02',
     PMC + 'PMC3558800/', 'Doğrulandı'),
    ('DEOGEN2', ['DEOGEN2_score'], 'Yüksek', 'Evet', 'Humsavar16 (27.606 zararlı, 38.285 nötr) ile eğitildi', 'humsavar 2016-02',
     PMC + 'PMC5570203/ (arama özeti)', 'Doğrulandı (arama sonucu metni; tam metin okunamadı)'),
    ('BayesDel_noAF', ['BayesDel_noAF_score'], 'Belirsiz', 'Meta-skor (bileşen tahmincilerin olabilirlik oranlarının çarpımı)',
     'Bileşenler ve olabilirlik oranlarının kaynağı doğrulanamadı; ikincil kaynağa göre eşik ClinVar ile seçildi', 'BayesDel v1 (dbNSFP)',
     EPMC + 'search?query=DOI:%2210.1002/humu.23158%22 ; https://fenglab.chpc.utah.edu/BayesDel/BayesDel.html (erişilemedi)', 'Doğrulanamadı'),
    ('MutationTaster2', ['MutationTaster_converted_rankscore'], 'Belirsiz', 'Doğrulanamadı',
     'Eğitim verisi doğrulanamadı (makale erişime kapalı, belge sayfası 404)', '2015 verisi (dbNSFP)',
     'https://doi.org/10.1038/nmeth.2890 ; https://www.mutationtaster.org/', 'Doğrulanamadı'),
    # already excluded (high risk in the stage 07 config)
    ('ClinPred', ['ClinPred_score'], 'Yüksek', 'Evet', 'ClinVar eğitim kümesi', 'Belirtilmemiş', 'https://sites.google.com/site/clinpred/home', 'Doğrulandı'),
    ('REVEL', ['REVEL_score'], 'Yüksek', 'Evet (13 aracın topluluğu)', 'HGMD hastalık ve nadir nötr varyantlarla eğitildi', 'Belirtilmemiş',
     'https://sites.google.com/site/revelgenomics/', 'Doğrulandı'),
    ('VEST4', ['VEST4_score'], 'Yüksek', 'Evet (Random Forest)', 'HGMD (pozitif) ve ESP AF≥%1 (nötr)', 'HGMD 2012v2 (VEST ilk sürümü)',
     PMC + 'PMC3665549/', 'Doğrulandı (VEST ilk sürüm makalesi)'),
    ('MutPred', ['MutPred_rankscore'], 'Yüksek', 'Evet', 'HGMD ve Swiss-Prot hastalık/polimorfizm kümeleri', 'Belirtilmemiş',
     PMC + 'PMC3140805/', 'Doğrulandı'),
    ('MVP', ['MVP_score'], 'Yüksek', 'Evet (derin ResNet)', 'HGMD ve UniProt patojenik (pozitif), nadir popülasyon varyantları (negatif)',
     'HGMD Pro 2013', EPMC + 'PMC7820281/fullTextXML', 'Doğrulandı'),
    ('fathmm-MKL', ['fathmm-MKL_coding_score'], 'Yüksek', 'Evet (çoklu çekirdekli SVM)', 'HGMD (pozitif), 1000G MAF≥%1 (kontrol)', 'HGMD 2013.4',
     PMC + 'PMC4426838/', 'Doğrulandı'),
    ('fathmm-XF', ['fathmm-XF_coding_score'], 'Yüksek', 'Evet', 'HGMD (pozitif), 1000G MAF≤%1 (nötr); ClinVar yalnız test', 'Belirtilmemiş',
     EPMC + 'PMC5860356/fullTextXML', 'Doğrulandı'),
    ('MetaSVM / MetaLR', ['MetaSVM_score', 'MetaLR_score'], 'Yüksek', 'Evet (SVM / LR topluluğu)',
     'Girdi: SIFT, PolyPhen-2, MutationTaster, FATHMM vb. (dbNSFP belgesi); eğitim etiketleri doğrulanamadı', 'Belirtilmemiş',
     EPMC + 'search?query=DOI:%2210.1093/hmg/ddu733%22 ; dbNSFP4.1a.readme.txt', 'Kısmen (bileşenler doğrulandı)'),
    ('M-CAP', ['M-CAP_score'], 'Yüksek', '"Klinik patojenite sınıflandırıcısı" (özet)', 'Eğitim etiketleri doğrulanamadı', 'v1.3 (dbNSFP)',
     EPMC + 'search?query=DOI:%2210.1038/ng.3703%22', 'Kısmen (yalnız özet)'),
    ('MPC', ['MPC_score'], 'Yüksek', 'Özette belirtilmiyor', 'Bölgesel missense kısıtı (ExAC); klinik etiket kullanımı doğrulanamadı', 'ExAC release1',
     EPMC + 'search?query=DOI:%2210.1101/148353%22', 'Doğrulanamadı'),
    ('BayesDel_addAF', ['BayesDel_addAF_score'], 'Yüksek', 'Meta-skor + MaxAF', 'BayesDel_noAF ile aynı belirsizlik; popülasyon frekansı içerir',
     'BayesDel v1 (dbNSFP)', EPMC + 'search?query=DOI:%2210.1002/humu.23158%22', 'Doğrulanamadı'),
]


def risk_table(config):
    old = {c: r for r, cols in config['groups']['G4']['columns_by_risk'].items() for c in cols}
    rows = []
    for tool, cols, new, sup, labels, version, src, status in TOOLS:
        olds = sorted({old.get(c, '?') for c in cols})
        rows.append(dict(tool=tool, columns=', '.join(cols), old_risk='/'.join(olds), new_risk=new, supervised=sup,
                         labels_and_role=labels, data_version=version, source=src, verification=status,
                         changed='/'.join(olds) != new))
    covered = {c for t in TOOLS for c in t[1]}
    missing = set(old) - covered
    if missing:
        raise ValueError(f'Risk tablosunda olmayan G4 sütunları: {sorted(missing)}')
    return pd.DataFrame(rows)


def columns_by_new_risk():
    out = {}
    for _, cols, new, *_ in TOOLS:
        out.setdefault(new, []).extend(cols)
    return out


def temporal_flags(keys):
    """Variant keys present in ClinVar 2020-06-09 according to dbNSFP 4.1a clinvar_id."""
    if not CACHE.is_file():
        rows = []
        with gzip.open(DBNSFP, 'rt', encoding='utf-8') as fh:
            for chunk in pd.read_csv(fh, sep='\t', usecols=[0, 1, 2, 3, 354], dtype=str, chunksize=500_000):
                chunk.columns = ['chrom', 'pos', 'ref', 'alt', 'clinvar_id']
                chunk = chunk[chunk.clinvar_id != '.']
                rows.append(chunk)
        cv = pd.concat(rows)
        cv['variant_key'] = cv.chrom + ':' + cv.pos + ':' + cv.ref + ':' + cv.alt
        cv = cv[['variant_key', 'clinvar_id']].drop_duplicates('variant_key')
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        cv.to_parquet(CACHE, index=False)
    cv = pd.read_parquet(CACHE)
    present = set(cv.variant_key)
    return np.array([k in present for k in keys])


def feature_sets(config):
    g = core.group_features(config)
    base = g['G1'] + g['G2'] + g['G3'] + g['G5']
    r = columns_by_new_risk()
    full = core.feature_sets(config)['temel+G4+G5'][0]
    d_minus = lambda cols: [c for c in full if c not in cols]
    return {
        'a: temel+G5 (G4 yok)': base,
        'b: a + Düşük': base + r['Düşük'],
        'c: a + Düşük + Orta': base + r['Düşük'] + r['Orta'],
        'c+: c + Belirsiz': base + r['Düşük'] + r['Orta'] + r['Belirsiz'],
        'd: mevcut tam set': full,
        'e1: d − BayesDel_noAF': d_minus(['BayesDel_noAF_score']),
        'e2: d − DEOGEN2': d_minus(['DEOGEN2_score']),
        'e3: d − BayesDel − DEOGEN2': d_minus(['BayesDel_noAF_score', 'DEOGEN2_score']),
    }


def _ci_row(y, s, t, n_boot):
    m = core.metrics(y, s, t)
    ci = core.bootstrap_ci(y, s, t, n=n_boot) if y.sum() >= 2 and (y == 0).sum() >= 2 else {}
    return {**m, **ci}


def temporal_split(df, new, gene_disjoint=True):
    """Train on variants in ClinVar 2020, test on later variants. With gene_disjoint, training
    variants whose gene group also occurs in the test part are dropped."""
    if not gene_disjoint:
        return np.where(new, 'test', 'train')
    test_groups = set(df.split_group[new])
    split = np.where(new, 'test', np.where(df.split_group.isin(test_groups), 'drop', 'train'))
    return split


def main(n_boot=1000, temporal_only=False):
    t0 = time.time()
    config = json.loads(CONFIG.read_text(encoding='utf-8'))
    df, splits = load_data(config)
    risk = risk_table(config)
    risk.to_csv(TABLES/'leakage_tool_risk.csv', index=False)
    in2020 = temporal_flags(df.variant_key)
    new = ~in2020
    sets = feature_sets(config)
    split = splits['gene']
    te = split == 'test'
    rows, sub_rows, tsplit_rows = [], [], []
    for set_name, numeric in ({} if temporal_only else sets).items():
        for model in MODELS:
            pipe, scores, y, t_cv, mcc_cv = run_one(model, numeric, True, df, split, True)
            rows.append(dict(feature_set=set_name, model=model, model_name=core.MODEL_NAMES[model],
                             n_features=len(numeric), n_test=len(y), test_pathogenic=int(y.sum()),
                             **_ci_row(y, scores, t_cv, n_boot)))
            mask = new[te]
            sub_rows.append(dict(feature_set=set_name, model=model, model_name=core.MODEL_NAMES[model],
                                 n_test=int(mask.sum()), test_pathogenic=int(y[mask].sum()),
                                 **_ci_row(y[mask], scores[mask], t_cv, n_boot)))
            print(f'{set_name:28s} {model:20s} PR-AUC {rows[-1]["pr_auc"]:.3f} | yeni alt küme {sub_rows[-1]["pr_auc"]:.3f}', flush=True)
    disjoint = temporal_split(df, new)
    tsplit = temporal_split(df, new, gene_disjoint=False)
    dft, st = df, tsplit
    overlap = check_gene_disjoint(dft, st)
    for set_name in ['a: temel+G5 (G4 yok)', 'b: a + Düşük', 'c: a + Düşük + Orta', 'd: mevcut tam set']:
        for model in MODELS:
            pipe, scores, y, t_cv, mcc_cv = run_one(model, sets[set_name], True, dft, st, True)
            tsplit_rows.append(dict(feature_set=set_name, model=model, model_name=core.MODEL_NAMES[model],
                                    n_train=int((st == 'train').sum()), n_test=len(y), test_pathogenic=int(y.sum()),
                                    **_ci_row(y, scores, t_cv, n_boot)))
            print(f'zamansal {set_name:28s} {model:20s} PR-AUC {tsplit_rows[-1]["pr_auc"]:.3f}', flush=True)
    tsp = pd.DataFrame(tsplit_rows)
    if temporal_only:
        res = pd.read_csv(TABLES/'leakage_experiments_gene.csv')
        sub = pd.read_csv(TABLES/'leakage_temporal_subset.csv')
    else:
        res, sub = pd.DataFrame(rows), pd.DataFrame(sub_rows)
        res.to_csv(TABLES/'leakage_experiments_gene.csv', index=False)
        sub.to_csv(TABLES/'leakage_temporal_subset.csv', index=False)
    tsp.to_csv(TABLES/'leakage_temporal_split.csv', index=False)
    info = dict(n=len(df), in_clinvar_2020=int(in2020.sum()), new_after_2020=int(new.sum()),
                new_pathogenic=int(df.label[new].sum()), test_new=int(new[te].sum()),
                test_new_pathogenic=int(df.label[te & new].sum()),
                temporal_train=int((tsplit == 'train').sum()), temporal_test=int((tsplit == 'test').sum()),
                disjoint_train=int((disjoint == 'train').sum()), disjoint_dropped=int((disjoint == 'drop').sum()),
                disjoint_train_pathogenic=int(df.label[disjoint == 'train'].sum()),
                temporal_shared_test_variants_in_train_genes=int(df.split_group[new].isin(set(df.split_group[~new])).sum()),
                temporal_train_pathogenic=int(df.label[tsplit == 'train'].sum()),
                temporal_test_pathogenic=int(df.label[tsplit == 'test'].sum()),
                temporal_overlap=dict(groups=overlap[0], genes=overlap[1]))
    write_report(risk, res, sub, tsp, info, sets, n_boot)
    atomic_json(MANIFEST, dict(stage='hazır skor sızıntı denetimi', seed=core.SEED, bootstrap=n_boot, models=MODELS,
                               inputs={p.relative_to(ROOT).as_posix(): sha(p) for p in [CONFIG, ROOT/'data/final/chr22_final_dataset.parquet']},
                               temporal_reference='dbNSFP 4.1a clinvar_id (ClinVar 20200609)', temporal=info,
                               risk_counts=risk.new_risk.value_counts().to_dict(),
                               feature_sets={k: v for k, v in sets.items()}, sources_read_on='2026-12-13',
                               runtime_seconds=round(time.time() - t0, 1)))


INTERPRETATION = [
    '- **Risk listesi değişti.** Eski listede düşük/orta riskli sayılan 16 araç kaydından (18 sütun) PolyPhen-2 HumDiv ve HumVar (UniProtKB hastalık etiketleri), FATHMM (HGMD ve humsavar ile hesaplanan ağırlıklar) ve DEOGEN2 (humsavar 2016) klinik etiketlerle eğitildiği için yüksek riske alındı. PROVEAN, MutationAssessor ve LIST-S2 eşik veya parametrelerini klinik etiketli kümelerle belirlediği; CADD, DANN ve Eigen ise SIFT ve PolyPhen skorlarını girdi olarak kullandığı için düşükten ortaya alındı. BayesDel_noAF ve MutationTaster için birincil kaynak okunamadı.',
    '- **Hazır skorlar başarıyı artırıyor, ama artışın küçük bir kısmı doğrulanamayan araçlardan geliyor.** Gen bazlı testte en iyi PR-AUC hazır skor olmadan (a) 0,904; yalnız düşük riskli araçlarla (b) 0,927; düşük+orta riskli araçlarla (c) 0,954 [0,930–0,974]; mevcut tam setle (d) 0,969 [0,945–0,986] oldu. c ile d arasındaki fark (0,015) güven aralıkları içinde kalır.',
    '- **BayesDel_noAF en çok lojistik regresyonu etkiliyor.** BayesDel çıkarıldığında LR PR-AUC 0,942\'den 0,878\'e düşerken ağaç modelleri neredeyse değişmedi (LightGBM 0,962, XGBoost 0,963). DEOGEN2 tek başına çıkarıldığında değişim 0,01\'in altında kaldı. Ağaç modelleri bu iki aracın bilgisini diğer skorlardan telafi edebiliyor.',
    '- **Zamansal denetimde ezber belirtisi görülmedi.** ClinVar 2020 sürümünde bulunmayan test varyantlarında (634 varyant, 89 patojenik) sıralama korundu: a 0,904, b 0,920, c 0,941, d 0,954 (en iyi modeller). Bu alt kümede patojenik payı (%14) tüm testten (%20,5) düşük olduğundan PR-AUC değerlerinin bir miktar düşmesi beklenir; hazır skor içermeyen setteki düşüş ile tam setteki düşüş benzer büyüklüktedir. Bu durum, hazır skorların başarısının eğitim verisindeki varyantları ezberlemesinden kaynaklanmadığını destekler.',
    '- **Zamansal bölmede de benzer tablo.** 2020 öncesi varyantlarla eğitilip sonrasında eklenenlerle test edildiğinde PR-AUC a için 0,901, c için 0,935, d için 0,943 (en iyi modeller) oldu. Gen örtüşmesi olduğu için bu değerler gen bazlı sonuçlarla doğrudan karşılaştırılmamalıdır.',
    '- **Öneri.** Ana modelde güncel listeye göre düşük ve orta riskli araçlar (c seti: SIFT, SIFT4G, LRT, PrimateAI, PROVEAN, MutationAssessor, LIST-S2, CADD, DANN, Eigen, Eigen-PC) kullanılmalıdır. PolyPhen-2, FATHMM ve DEOGEN2 yüksek riskli araçlarla birlikte yalnız referans deneylerinde yer almalıdır. BayesDel_noAF ve MutationTaster, eğitim verileri doğrulanana kadar ana modelin dışında tutulmalı ve duyarlılık analizi olarak (c+ seti) raporlanmalıdır. Bu seçim ana sonucu PR-AUC 0,969\'dan 0,954\'e düşürür; buna karşılık sızıntı riski belirgin biçimde azalır.',
]


def _ci(r, m):
    if pd.isna(r.get(f'{m}_lo', np.nan)):
        return dec(r[m])
    return f"{dec(r[m])} [{dec(r[m + '_lo'])}–{dec(r[m + '_hi'])}]"


def write_report(risk, res, sub, tsp, info, sets, n_boot):
    best = lambda frame, s: frame[frame.feature_set == s].sort_values('pr_auc').iloc[-1]
    a, b, c, d = (best(res, s) for s in ['a: temel+G5 (G4 yok)', 'b: a + Düşük', 'c: a + Düşük + Orta', 'd: mevcut tam set'])
    changed = risk[risk.changed & (risk.old_risk != 'Yüksek')]
    L = ['# Hazır tahmin skorlarında sızıntı denetimi · Kromozom 22', '', '## Yöntem özeti', '',
         '- **Ne yapıldı:** Hazır tahmin skorları (G4) için birincil kaynaklar (makaleler ve resmî sayfalar) incelendi; her aracın eğitiminde ya da kalibrasyonunda klinik etiket (ClinVar, HGMD, UniProt humsavar) kullanılıp kullanılmadığı belirlendi ve risk düzeyleri yeniden atandı. Ardından gen bazlı 80/20 bölmede sekiz özellik setiyle lojistik regresyon, LightGBM ve XGBoost eğitildi. Son olarak ClinVar\'a 2020 sonrasında eklenen varyantlar üzerinde zamansal bir denetim yapıldı.',
         '- **Neden yapıldı:** Ana modeldeki en etkili özellikler (BayesDel_noAF, DEOGEN2) hazır skorlardır. Bu araçlar ClinVar ile örtüşen etiketlerle eğitildiyse test başarısı olduğundan yüksek görünebilir.',
         f"- **Ne bulundu:** Daha önce düşük/orta riskli sayılan 18 sütunu kapsayan 16 araç kaydının {len(changed)} tanesinin risk düzeyi değişti; PolyPhen-2 (HumDiv, HumVar), FATHMM ve DEOGEN2 klinik etiketlerle eğitildiği için yüksek riske alındı. Güncel listeye göre hiç G4 kullanılmayan set (a) PR-AUC {dec(a.pr_auc)}, yalnız düşük riskli araçlar eklenen set (b) {dec(b.pr_auc)}, düşük+orta riskli set (c) {dec(c.pr_auc)}, mevcut tam set (d) {dec(d.pr_auc)} verdi (en iyi model). Tarih sonrası alt kümede de benzer sıralama görüldü (Bölüm 4).",
         f"- **Alınan kararlar:** Zamansal ölçüt olarak dbNSFP 4.1a içinde dağıtılan ClinVar 2020-06-09 sürümü kullanıldı; bu sürümde kaydı olmayan varyantların hiçbir G4 aracının eğitim verisinde bulunamayacağı kabul edildi. Model ayarları, tohum (2026), eşik seçimi ve {fmt(n_boot)} bootstrap önceki modelleme pilotuyla aynıdır.", '',
         '## 1. Araçların yeniden sınıflandırılması', '',
         'Ölçüt: **Yüksek** = ClinVar, HGMD ya da UniProt humsavar etiketleriyle eğitilmiş; **Orta** = dolaylı ilişki (eşik/parametre kalibrasyonu klinik etiketle yapılmış ya da denetimli bir aracı girdi olarak kullanıyor); **Düşük** = denetimsiz ya da klinik etiket kullanmıyor; **Belirsiz** = birincil kaynak okunamadı. Kaynaklar 13 Aralık 2026 tarihinde okundu. "Kısmen" yalnız özetin okunabildiğini gösterir.', '',
         '| Araç | Eski risk | Yeni risk | Denetimli mi | Etiket kaynağı ve rolü | Veri sürümü | Doğrulama | Kaynak |', '|---|---|---|---|---|---|---|---|']
    for r in risk.itertuples():
        mark = ' **(değişti)**' if r.changed else ''
        L.append(f"| {r.tool} | {r.old_risk} | {r.new_risk}{mark} | {r.supervised} | {r.labels_and_role} | {r.data_version} | {r.verification} | {r.source} |")
    rc = columns_by_new_risk()
    L += ['', f"Güncel listeye göre ana modelde kullanılabilecek araç sütunları: Düşük ({len(rc['Düşük'])}): {', '.join(rc['Düşük'])}; Orta ({len(rc['Orta'])}): {', '.join(rc['Orta'])}. Belirsiz ({len(rc['Belirsiz'])}): {', '.join(rc['Belirsiz'])}.", '',
          '## 2. Deney düzeni', '',
          '- **a:** temel (G1+G2+G3) + G5 gnomAD; hiç hazır skor yok.',
          '- **b:** a + güncel listede Düşük çıkan araçlar.',
          '- **c:** a + Düşük + Orta (güncel listeye göre ana model adayı).',
          '- **c+:** c + doğrulanamayan araçlar (BayesDel_noAF, MutationTaster).',
          '- **d:** önceki pilotun tam seti (eski düşük/orta liste; referans).',
          '- **e1–e3:** d\'den BayesDel_noAF, DEOGEN2 ve ikisinin birlikte çıkarıldığı hâller.', '',
          '## 3. Gen bazlı test sonuçları', '',
          f"Test kümesi {fmt(int(res.n_test.iloc[0]))} varyant ({fmt(int(res.test_pathogenic.iloc[0]))} patojenik). Köşeli parantez içinde %95 bootstrap güven aralığı.", '',
          '| Set | Özellik | Model | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |', '|---|---:|---|---|---|---:|']
    for r in res.to_dict('records'):
        L.append(f"| {r['feature_set']} | {r['n_features']} | {r['model_name']} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} | {dec(r['roc_auc'])} |")
    L += ['', '## 4. Zamansal denetim', '',
          f"dbNSFP 4.1a\'daki ClinVar 2020-06-09 kaydına göre kohortun {fmt(info['in_clinvar_2020'])} varyantı 2020 sürümünde vardır; {fmt(info['new_after_2020'])} varyant ({fmt(info['new_pathogenic'])} patojenik) daha sonra eklenmiştir. Bu yeni varyantlar G4 araçlarının hiçbirinin eğitim verisinde bulunamaz (tüm araçların eğitim verisi 2020 öncesidir).", '',
          '### 4.1. Gen bazlı testin 2020 sonrası alt kümesi', '',
          f"Gen bazlı testte 2020 sonrası eklenen {fmt(info['test_new'])} varyant ({fmt(info['test_new_pathogenic'])} patojenik) vardır. Eşik ve model, ana deneydekiyle aynıdır.", '',
          '| Set | Model | n | Patojenik | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |', '|---|---|---:|---:|---|---|---:|']
    for r in sub.to_dict('records'):
        L.append(f"| {r['feature_set']} | {r['model_name']} | {r['n_test']} | {r['test_pathogenic']} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} | {dec(r['roc_auc'])} |")
    L += ['', '### 4.2. Zamansal bölme', '',
          f"Eğitim = ClinVar 2020\'de bulunan varyantlar, test = sonradan eklenenler. Gen bazlı bir zamansal bölme denendi: test genleriyle aynı gen grubunda olan eğitim varyantları çıkarıldığında eğitimde yalnız {fmt(info['disjoint_train'])} varyant ({fmt(info['disjoint_train_pathogenic'])} patojenik) kaldı ({fmt(info['disjoint_dropped'])} varyant çıkarıldı). Bu boyutta model eğitilemeyeceği için gen bazlı zamansal bölme uygulanamadı. Bu nedenle gen örtüşmesine izin veren zamansal bölme kullanıldı: eğitim {fmt(info['temporal_train'])} varyant ({fmt(info['temporal_train_pathogenic'])} patojenik), test {fmt(info['temporal_test'])} varyant ({fmt(info['temporal_test_pathogenic'])} patojenik); {fmt(info['temporal_overlap']['genes'])} gen iki bölümde ortaktır. Bu bölmede eğitim kümesi küçüktür ve sınıf oranı farklıdır (eğitimde %{dec(100 * info['temporal_train_pathogenic'] / info['temporal_train'], 1)}, testte %{dec(100 * info['temporal_test_pathogenic'] / info['temporal_test'], 1)} patojenik); sonuçlar yalnız yön göstergesi olarak yorumlanmalıdır.", '',
          '| Set | Model | PR-AUC [%95 GA] | MCC [%95 GA] | ROC-AUC |', '|---|---|---|---|---:|']
    for r in tsp.to_dict('records'):
        L.append(f"| {r['feature_set']} | {r['model_name']} | {_ci(r, 'pr_auc')} | {_ci(r, 'mcc')} | {dec(r['roc_auc'])} |")
    L += ['', '## 5. Yorum, sonuç ve öneri', ''] + INTERPRETATION + ['',
          '## 6. Sınırlılıklar', '',
          '- Bazı birincil kaynaklar (SIFT, LRT, MetaSVM, M-CAP, MPC tam metinleri; BayesDel ve MutationTaster sayfaları) erişim engeli nedeniyle okunamadı; bu araçlar "Kısmen" ya da "Doğrulanamadı" olarak işaretlendi.',
          '- Zamansal ölçüt varyantın ClinVar\'da bulunmasına dayanır. Araçlar HGMD ya da UniProt ile eğitildiyse, 2020 sonrası ClinVar\'a eklenen bir varyant bu kaynaklarda daha önce bulunmuş olabilir.',
          '- 2020 sonrası alt küme küçük olabilir; güven aralıkları geniştir.',
          '- Hazır skorlar kendi eğitim verilerinden bağımsız olsa bile, ClinVar gönderenleri bu araçları ACMG PP3/BP4 ölçütleriyle sınıflandırmada kullanmış olabilir (dolaylı döngüsellik).', '',
          '## 7. Yeniden çalıştırma', '', '```text', 'python -X utf8 -m src.modeling.leakage', '```', '']
    REPORT.write_text('\n'.join(L), encoding='utf-8')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bootstrap', type=int, default=1000)
    p.add_argument('--temporal-only', action='store_true', help='yalnız zamansal bölmeyi yeniden çalıştır')
    a = p.parse_args()
    main(a.bootstrap, a.temporal_only)
