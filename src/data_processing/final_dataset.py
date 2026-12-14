"""Stage 07: final chr22 missense dataset with G1-G5 feature groups and gene-disjoint splits.

No imputation is done here (it belongs inside model training, fitted on the training part only).
Missingness flags are added. Splits follow the connected-component gene grouping used in the
team's model preparation (scripts/prepare_chr22_model_data.py on the gnomAD pilot branch):
variants that share a gene symbol, transcript or protein are linked, and each component goes
wholly into one part.
"""
import argparse
from collections import Counter, defaultdict
import json
import logging
import math
from random import Random

import numpy as np
import pandas as pd

from .clinvar_io import ROOT, sha
from .stage_common import fmt, pct, dec
from . import integration_pilot as ip
from ..utils.resource_monitor import ResourceMonitor, atomic_json

CONFIG = ROOT/'configs/feature_groups.json'
OUTPUT = ROOT/'data/final/chr22_final_dataset.parquet'
SPLITS = ROOT/'data/splits'
MANIFEST = ROOT/'reports/manifests/final_dataset_manifest.json'
DICTIONARY = ROOT/'docs/VERI_SOZLUGU_NIHAI.md'
TABLES = ROOT/'reports/tables/final'
LOGS = ROOT/'logs'
SEED = 2026
SCHEMES = {'80_20': (('train', .80), ('test', .20)),
           '70_15_15': (('train', .70), ('validation', .15), ('test', .15))}
LABELS = (0, 1)
MISSING_SYMBOLS = {'', '.', '-', 'NA', '-1', 'NAN', 'NONE'}
AF_FLOOR = 1e-8

# Zamyatnin AA. Prog Biophys Mol Biol 1972;24:107-123 (Å³).
VOLUME = {'A': 88.6, 'R': 173.4, 'N': 114.1, 'D': 111.1, 'C': 108.5, 'Q': 143.8, 'E': 138.4, 'G': 60.1,
          'H': 153.2, 'I': 166.7, 'L': 166.7, 'K': 168.6, 'M': 162.9, 'F': 189.9, 'P': 112.7, 'S': 89.0,
          'T': 116.1, 'W': 227.8, 'Y': 193.6, 'V': 140.0}
# Kyte J, Doolittle RF. J Mol Biol 1982;157:105-132. https://doi.org/10.1016/0022-2836(82)90515-0
HYDROPATHY = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4,
              'H': -3.2, 'I': 4.5, 'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8,
              'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2}
CHARGE = {'D': -1, 'E': -1, 'K': 1, 'R': 1}  # pH 7; histidine treated as neutral
POLARITY = {**{a: 'apolar' for a in 'GAVLIMFWP'}, **{a: 'polar' for a in 'STCYNQ'},
            **{a: 'charged' for a in 'DEKRH'}}

SOURCE = {'G1': 'dbNSFP 4.1a', 'G2': 'Türetilmiş (dbNSFP aaref/aaalt)', 'G3': 'dbNSFP 4.1a',
          'G4': 'dbNSFP 4.1a', 'G5': 'gnomAD v4.1.1 exomes'}
UNITS = {'aa_volume_diff': 'Å³', 'aa_volume_absdiff': 'Å³', 'aa_hydropathy_diff': 'Kyte–Doolittle birimi',
         'aa_hydropathy_absdiff': 'Kyte–Doolittle birimi', 'gnomad_log10_af': 'log10(AF)',
         'gnomad_an': 'alel sayısı', 'gnomad_nhomalt': 'birey sayısı', 'missense_transcripts': 'transkript sayısı',
         'pos': 'bp (GRCh38, 1 tabanlı)', 'aapos': 'amino asit konumu', 'stars': 'ClinVar yıldızı (0–4)'}


def load_config(path=CONFIG):
    return json.loads(path.read_text(encoding='utf-8'))


def group_columns(config, include_high_risk=False, include_medium_risk=True):
    """Return {column: (group, leakage)} for the numeric features in the order of the config."""
    out = {}
    for gid, g in config['groups'].items():
        if 'columns_by_risk' in g:
            for risk, cols in g['columns_by_risk'].items():
                if risk == 'Yüksek' and not include_high_risk:
                    continue
                if risk == 'Orta' and not include_medium_risk:
                    continue
                out.update({c: (gid, risk) for c in cols})
        else:
            out.update({c: (gid, g['leakage']) for c in g['columns']})
    return out


def all_g4_risks(config):
    return {c: r for r, cols in config['groups']['G4']['columns_by_risk'].items() for c in cols}


def add_derived(df):
    df = df.copy()
    ref, alt = df.aaref.astype(str), df.aaalt.astype(str)
    df['aa_volume_diff'] = alt.map(VOLUME) - ref.map(VOLUME)
    df['aa_volume_absdiff'] = df.aa_volume_diff.abs()
    df['aa_hydropathy_diff'] = alt.map(HYDROPATHY) - ref.map(HYDROPATHY)
    df['aa_hydropathy_absdiff'] = df.aa_hydropathy_diff.abs()
    df['aa_charge_change'] = (alt.map(CHARGE).fillna(0) - ref.map(CHARGE).fillna(0)).astype('int8')
    df['aa_polarity_change'] = (alt.map(POLARITY) != ref.map(POLARITY)).astype('int8')
    df['aa_to_proline'] = (alt == 'P').astype('int8')
    df['aa_from_glycine'] = (ref == 'G').astype('int8')
    df['aa_cysteine_change'] = ((ref == 'C') | (alt == 'C')).astype('int8')
    df['is_canonical'] = df.canonical.astype(str).eq('YES').astype('int8')
    df['multi_gene'] = df.multi_gene.astype('int8')
    df['gnomad_log10_af'] = np.log10(df.gnomad_af.clip(lower=AF_FLOOR))
    for col in ('in_gnomad', 'gnomad_pass'):
        df[col] = df[col].astype('int8')
    for col in ('gnomad_lcr', 'gnomad_segdup'):
        df[col] = df[col].astype('Float64').astype('float64')  # missing when not in gnomAD
    for col in ('gnomad_an', 'gnomad_nhomalt', 'gnomad_ac'):
        if col in df:
            df[col] = df[col].astype('Float64').astype('float64')
    return df


def apply_af_policy(df, af_pass_only):
    """Default keeps AF of filtered gnomAD records (gnomad_pass flags them). With af_pass_only,
    every gnomAD value of a non-PASS record is set to missing (team pilot approach)."""
    if not af_pass_only:
        return df
    df = df.copy()
    numeric = [c for c in df.columns if c.startswith('gnomad_') and c not in
               ('gnomad_filter', 'gnomad_pass', 'gnomad_grpmax') and df[c].dtype.kind in 'fiu']
    mask = df.gnomad_pass.eq(0)
    df.loc[mask, numeric] = np.nan
    return df


def entities(row):
    """Gene symbols (ClinVar + dbNSFP missense genes), transcript and protein without version."""
    symbols = set()
    for value in str(row.clinvar_gene or '').replace(',', ';').replace('|', ';').split(';'):
        symbols.add(value.strip().upper())
    genes = row.missense_genes if isinstance(row.missense_genes, (list, np.ndarray)) else []
    symbols |= {str(g).strip().upper() for g in genes}
    if row.gene:
        symbols.add(str(row.gene).strip().upper())
    out = {'gene:' + s for s in symbols - MISSING_SYMBOLS}
    for kind in ('transcript', 'protein'):
        v = getattr(row, kind)
        if v and str(v) not in MISSING_SYMBOLS:
            out.add(f'{kind}:' + str(v).split('.', 1)[0])
    if not out:
        out.add('variant:' + row.variant_key)
    return sorted(out)


def connected_groups(entity_map):
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for ents in entity_map.values():
        first = root(ents[0])
        for other in ents[1:]:
            a, b = sorted((first, root(other)))
            parent[b] = a
            first = a
    return {key: root(ents[0]) for key, ents in entity_map.items()}


def class_targets(labels, parts):
    counts = Counter(labels)
    targets = {p: {} for p, _ in parts}
    for label in LABELS:
        n = counts[label]
        exact = [n * r for _, r in parts]
        rounded = [int(x) for x in exact]
        order = sorted(range(len(parts)), key=lambda i: (-(exact[i] - rounded[i]), i))
        for i in order[:n - sum(rounded)]:
            rounded[i] += 1
        for (p, _), c in zip(parts, rounded):
            targets[p][label] = c
    return targets


def random_split(df, parts, seed=SEED):
    targets = class_targets(df.label, parts)
    rng = Random(seed)
    out = {}
    for label in LABELS:
        keys = sorted(df.loc[df.label == label, 'variant_key'])
        rng.shuffle(keys)
        start = 0
        for p, _ in parts:
            end = start + targets[p][label]
            out.update((k, p) for k in keys[start:end])
            start = end
    return out


def grouped_split(df, groups, parts, seed=SEED):
    """Largest components first; each goes to the part whose class targets it fills best
    (same squared-relative-error rule as the team's preparation script)."""
    targets = class_targets(df.label, parts)
    names = [p for p, _ in parts]
    members = defaultdict(list)
    for key, label in zip(df.variant_key, df.label):
        members[groups[key]].append((key, label))
    order = sorted(members)
    Random(seed).shuffle(order)
    order.sort(key=lambda g: -len(members[g]))
    counts = {p: Counter() for p in names}
    out = {}

    def cost(p, add):
        return sum((add[l] ** 2 + 2 * add[l] * (counts[p][l] - targets[p][l])) / max(targets[p][l], 1)
                   for l in LABELS)

    for g in order:
        add = Counter(l for _, l in members[g])
        best = min(names, key=lambda p: cost(p, add))
        counts[best].update(add)
        out.update((k, best) for k, _ in members[g])
    return out


def audit(df, assign, entity_map, groups):
    parts = sorted(set(assign.values()), key=['train', 'validation', 'test'].index)
    rows = []
    seen_entity, seen_group, seen_gene = defaultdict(set), defaultdict(set), defaultdict(set)
    for key, part in assign.items():
        for e in entity_map[key]:
            seen_entity[e].add(part)
        seen_group[groups[key]].add(part)
    gene_of = dict(zip(df.variant_key, df.gene))
    for key, part in assign.items():
        seen_gene[gene_of[key]].add(part)
    for part in parts:
        sub = df[df.variant_key.map(assign) == part]
        rows.append(dict(part=part, n=len(sub), benign=int((sub.label == 0).sum()),
                         pathogenic=int((sub.label == 1).sum()),
                         pathogenic_share=float(sub.label.mean()) if len(sub) else float('nan'),
                         genes=int(sub.gene.nunique()), groups=int(sub.variant_key.map(groups).nunique())))
    overlap = Counter(e.split(':', 1)[0] for e, s in seen_entity.items() if len(s) > 1)
    return rows, dict(gene=overlap['gene'], transcript=overlap['transcript'], protein=overlap['protein'],
                      representative_gene=sum(len(s) > 1 for s in seen_gene.values()),
                      connected_group=sum(len(s) > 1 for s in seen_group.values()))


def build(df, config, af_pass_only=False, include_high_risk=False):
    """Pure transformation of the integrated table into the final table (no I/O)."""
    df = apply_af_policy(add_derived(df), af_pass_only)
    features = group_columns(config, include_high_risk=include_high_risk)
    missing_cols = [c for c in features if c not in df.columns]
    if missing_cols:
        raise KeyError('Eksik özellik sütunları: ' + ', '.join(missing_cols))
    entity_map = {r.variant_key: entities(r) for r in df.itertuples()}
    groups = connected_groups(entity_map)
    df['split_group'] = df.variant_key.map(groups)
    meta = [c for c in config['metadata'] if c in df.columns]
    cat = config['groups']['G2'].get('categorical', [])
    out = df[meta + [c for c in features]].copy()
    flags = {}
    for col in features:
        if out[col].isna().any():
            flags[f'missing__{col}'] = out[col].isna().astype('int8')
    out = pd.concat([out, pd.DataFrame(flags, index=out.index)], axis=1)
    if not out.variant_key.is_unique:
        raise ValueError('Tekrar eden varyant anahtarı')
    return out, features, list(flags), entity_map, groups, cat


def make_splits(out, entity_map, groups, scheme, seed=SEED):
    parts = SCHEMES[scheme]
    result = {}
    for kind, fn in (('gene', lambda: grouped_split(out, groups, parts, seed)),
                     ('random', lambda: random_split(out, parts, seed))):
        assign = fn()
        rows, overlap = audit(out, assign, entity_map, groups)
        if kind == 'gene' and any(overlap.values()):
            raise ValueError(f'Gen bazlı bölmede kesişim var: {overlap}')
        result[kind] = dict(assign=assign, rows=rows, overlap=overlap)
    return result


def cohort(min_stars):
    with ip.connect(min_stars) as db:
        out, flow, _ = ip.integrate(db, min_stars, ip.score_columns_from_profile())
    return out, flow


def dictionary_rows(out, features, flags, config, include_high_risk):
    g4 = all_g4_risks(config)
    names = {gid: g['name'] for gid, g in config['groups'].items()}
    meta_desc = {
        'variant_key': 'Varyant anahtarı chrom:pos:ref:alt (GRCh38)', 'chrom': 'Kromozom', 'pos': 'Konum',
        'ref': 'Referans alel', 'alt': 'Alternatif alel', 'label': 'Hedef: 0 benign/likely benign, 1 pathogenic/likely pathogenic',
        'stars': 'ClinVar inceleme yıldızı', 'ClinicalSignificance': 'ClinVar klinik anlam metni',
        'LastEvaluated': 'ClinVar son değerlendirme tarihi', 'gene': 'Temsilci transkriptin geni (dbNSFP)',
        'clinvar_gene': 'ClinVar GeneSymbol', 'missense_genes': 'Missense olduğu tüm genler',
        'transcript': 'Temsilci Ensembl transkripti', 'protein': 'Temsilci Ensembl proteini', 'aapos': 'Amino asit konumu',
        'aaref': 'Referans amino asit (kategorik özellik, G2)', 'aaalt': 'Alternatif amino asit (kategorik özellik, G2)',
        'gnomad_filter': 'gnomAD FILTER değeri', 'split_group': 'Gen bazlı bölme için bağlı bileşen kimliği'}
    rows = []
    n = len(out)
    for col in out.columns:
        miss = float(out[col].isna().mean() * 100) if not col.startswith('missing__') else 0.0
        if col in features:
            gid, risk = features[col]
            role, group, source = 'Özellik', f'{gid} · {names[gid]}', SOURCE[gid]
        elif col.startswith('missing__'):
            base = col[len('missing__'):]
            gid, risk = features[base]
            role, group, source = 'Eksiklik bayrağı', f'{gid} · {names[gid]}', 'Türetilmiş'
        else:
            role, group, source, risk = 'Üst veri / hedef', '—', 'ClinVar / dbNSFP / türetilmiş', '—'
            if col in ('aaref', 'aaalt'):
                role, group, risk = 'Özellik (kategorik)', 'G2 · ' + names['G2'], 'Düşük'
            if col == 'label':
                role = 'Hedef'
        rows.append(dict(column=col, role=role, group=group, source=source, dtype=str(out[col].dtype),
                         unit=UNITS.get(col, 'oran/skor' if role == 'Özellik' else '—'),
                         missing_pct=miss, leakage=risk, description=meta_desc.get(col, '')))
    excluded = [c for c, r in g4.items() if r == 'Yüksek'] if not include_high_risk else []
    return pd.DataFrame(rows), excluded


def write_dictionary(dic, excluded, params, counts):
    lines = ['# Nihai veri seti sözlüğü · Aşama 07', '',
             '## Yöntem özeti', '',
             f"- **Ne:** `data/final/chr22_final_dataset.parquet` dosyasındaki her sütunun adı, rolü, özellik grubu, kaynağı, tipi, birimi, eksiklik oranı ve sızıntı riski. {fmt(counts['n'])} satır (benign {fmt(counts['benign'])}, patojenik {fmt(counts['pathogenic'])}).",
             f"- **Parametreler:** asgari yıldız {params['min_stars']}; gnomAD AF politikası: {'yalnız PASS' if params['af_pass_only'] else 'tüm kayıtlar + gnomad_pass bayrağı'}; yüksek riskli tahminciler {'dahil' if params['include_high_risk'] else 'hariç'}.",
             '- **Eksik değerler doldurulmadı.** Doldurma, sızıntıyı önlemek için model eğitiminde yalnız eğitim bölümüne göre yapılmalıdır. Eksik değeri olan her özellik için `missing__<sütun>` bayrağı eklendi.',
             '- Gen kimliği (`gene`, `split_group`) model özelliği değildir; yalnız gen bazlı bölmede kullanılır.', '',
             '## Özellik grupları', '',
             '| Grup | Ad | Kaynak | Sızıntı riski | Özellik sayısı |', '|---|---|---|---|---:|']
    feats = dic[dic.role == 'Özellik']
    for g, sub in feats.groupby('group', sort=True):
        lines.append(f"| {g.split(' · ')[0]} | {g.split(' · ')[1]} | {sub.source.iloc[0]} | {', '.join(sorted(sub.leakage.unique()))} | {len(sub)} |")
    if excluded:
        lines += ['', f"Varsayılan olarak dışarıda bırakılan yüksek sızıntı riskli G4 araçları ({len(excluded)}): " + ', '.join(f'`{c}`' for c in excluded) + '. `--include-high-risk` ile eklenebilir.']
    lines += ['', '## Sütunlar', '', '| Sütun | Rol | Grup | Kaynak | Tip | Birim | Eksik % | Sızıntı | Açıklama |',
              '|---|---|---|---|---|---|---:|---|---|']
    for r in dic[~dic.role.eq('Eksiklik bayrağı')].itertuples():
        lines.append(f"| `{r.column}` | {r.role} | {r.group} | {r.source} | {r.dtype} | {r.unit} | {dec(r.missing_pct, 1)} | {r.leakage} | {r.description} |")
    nflag = int(dic.role.eq('Eksiklik bayrağı').sum())
    lines += ['', f"Ayrıca {nflag} eksiklik bayrağı (`missing__<sütun>`, int8, 1 = eksik) vardır.", '']
    DICTIONARY.parent.mkdir(parents=True, exist_ok=True)
    DICTIONARY.write_text('\n'.join(lines), encoding='utf-8')


def main(min_stars=1, af_pass_only=False, include_high_risk=False, scheme='80_20', seed=SEED):
    LOGS.mkdir(exist_ok=True)
    logging.basicConfig(filename=LOGS/'final_dataset.log', encoding='utf-8', level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')
    config = load_config()
    inputs = {p.relative_to(ROOT).as_posix(): sha(p) for p in
              (ip.CLINVAR, ip.MISSENSE, ip.TRANSCRIPTS, ip.NORMALIZED, ip.GNOMAD, CONFIG)}
    with ResourceMonitor(LOGS/'final_dataset_checkpoint.json') as monitor:
        integrated, flow = cohort(min_stars)
        out, features, flags, entity_map, groups, cat = build(integrated, config, af_pass_only, include_high_risk)
        splits = {s: make_splits(out, entity_map, groups, s, seed) for s in SCHEMES}
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUTPUT.with_suffix('.parquet.tmp')
    out.to_parquet(tmp, index=False, compression='zstd')
    tmp.replace(OUTPUT)
    split_files, split_tables = {}, []
    SPLITS.mkdir(parents=True, exist_ok=True)
    for scheme_name, kinds in splits.items():
        for kind, res in kinds.items():
            frame = pd.DataFrame({'variant_key': out.variant_key, 'label': out.label,
                                  'split_group': out.split_group, 'gene': out.gene,
                                  'split': out.variant_key.map(res['assign'])})
            path = SPLITS/f'chr22_final_{kind}_{scheme_name}.parquet'
            frame.to_parquet(path, index=False)
            split_files[f'{kind}_{scheme_name}'] = dict(path=path.relative_to(ROOT).as_posix(), sha256=sha(path),
                                                         parts=res['rows'], overlap=res['overlap'])
            split_tables += [dict(scheme=scheme_name, kind=kind, **r) for r in res['rows']]
    TABLES.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(split_tables).to_csv(TABLES/'split_summary.csv', index=False)
    dic, excluded = dictionary_rows(out, features, flags, config, include_high_risk)
    dic.to_csv(TABLES/'column_dictionary.csv', index=False)
    feats = dic[dic.role == 'Özellik']
    missing = feats[['column', 'group', 'missing_pct']].sort_values('missing_pct', ascending=False)
    by_class = [dict(column=c, benign_missing_pct=float(out.loc[out.label == 0, c].isna().mean() * 100),
                     pathogenic_missing_pct=float(out.loc[out.label == 1, c].isna().mean() * 100))
                for c in features]
    missing.merge(pd.DataFrame(by_class), on='column').to_csv(TABLES/'missing_by_column.csv', index=False)
    counts = dict(n=len(out), benign=int((out.label == 0).sum()), pathogenic=int((out.label == 1).sum()),
                  genes=int(out.gene.nunique()), split_groups=int(out.split_group.nunique()),
                  largest_group=int(out.split_group.value_counts().max()))
    params = dict(min_stars=min_stars, af_pass_only=af_pass_only, include_high_risk=include_high_risk,
                  primary_scheme=scheme, seed=seed, imputation='yok (eğitimde, yalnız eğitim bölümüne göre)',
                  gene_grouping='ClinVar + dbNSFP gen sembolleri, transkript, protein (sürüm eki olmadan) bağlı bileşenleri')
    write_dictionary(dic, excluded, params, counts)
    manifest = dict(stage='07', parameters=params, inputs=inputs, counts=counts,
                    flow=flow.to_dict('records'),
                    output=dict(path=OUTPUT.relative_to(ROOT).as_posix(), sha256=sha(OUTPUT),
                                rows=len(out), columns=len(out.columns)),
                    feature_groups={gid: [c for c, (g, _) in features.items() if g == gid] for gid in config['groups']},
                    categorical_features=cat, excluded_high_risk=excluded, missing_flags=flags,
                    columns=[dict(name=r.column, role=r.role, group=r.group, leakage=r.leakage,
                                  missing_pct=round(r.missing_pct, 3)) for r in dic.itertuples()],
                    splits=split_files, resources=monitor.results(ROOT))
    atomic_json(MANIFEST, manifest)
    print(pd.DataFrame(split_tables).to_string(), flush=True)
    return manifest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--min-stars', type=int, default=1)
    p.add_argument('--af-pass-only', action='store_true')
    p.add_argument('--include-high-risk', action='store_true')
    p.add_argument('--scheme', choices=list(SCHEMES), default='80_20')
    p.add_argument('--seed', type=int, default=SEED)
    a = p.parse_args()
    main(a.min_stars, a.af_pass_only, a.include_high_risk, a.scheme, a.seed)
