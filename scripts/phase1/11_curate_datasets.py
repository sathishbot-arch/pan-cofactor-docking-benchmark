#!/usr/bin/env python3
"""Curate paired ChEMBL 37 datasets for the pan-cofactor benchmark. All counts derive from datasets/raw/chembl37_raw.json (live ChEMBL 37 download)."""
import json, math, re
import numpy as np, pandas as pd
from collections import Counter, defaultdict
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.*')

raw = json.load(open('datasets/raw/chembl37_raw.json'))
STATUS = raw['status']
RIGHT = {'>', '>='}
LEFT = {'<', '<='}
EXACT = {'=', None}
BAD_VALIDITY = {'Potential transcription error', 'Potential missing data', 'Outside typical range'}
# 'Outside typical range' is kept but flagged (it is a warning, not an error); transcription errors are dropped.
DROP_VALIDITY = {'Potential transcription error', 'Potential missing data'}

chooser = rdMolStandardize.LargestFragmentChooser()
uncharger_note = 'no neutralization applied (charge state kept as in ChEMBL parent)'

def standardize(smi):
    if not smi: return None
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    try:
        m = rdMolStandardize.Cleanup(m)
        m = chooser.choose(m)
        Chem.SanitizeMol(m)
    except Exception:
        return None
    if m.GetNumHeavyAtoms() == 0: return None
    can = Chem.MolToSmiles(m)
    ik = Chem.MolToInchiKey(m)
    if not ik: return None
    try:
        scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception:
        scaf = ''
    return dict(canonical_smiles=can, inchikey=ik, inchikey_connectivity=ik.split('-')[0], murcko_scaffold=scaf,
                MW=round(Descriptors.MolWt(m), 3), LogP=round(Crippen.MolLogP(m), 3), TPSA=round(rdMolDescriptors.CalcTPSA(m), 3),
                HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m), RotBonds=rdMolDescriptors.CalcNumRotatableBonds(m),
                heavy_atoms=m.GetNumHeavyAtoms())

def fval(a):
    try:
        v = float(a['standard_value'])
        return v if v > 0 else None
    except Exception:
        return None

def mol_maps(tk):
    d = raw[tk]
    std = {}; missing = []
    for m in d['molecules']:
        s = (m.get('molecule_structures') or {}).get('canonical_smiles')
        st = standardize(s)
        if st is None:
            missing.append(m['molecule_chembl_id']); continue
        st['chembl_pref_name'] = m.get('pref_name')
        std[m['molecule_chembl_id']] = st
    return std, missing

def agg_endpoint(records):
    """records: list of (key, relation, value). Returns per key dict."""
    by = defaultdict(lambda: {'exact': [], 'right': [], 'left': [], 'n': 0})
    for k, rel, v in records:
        e = by[k]; e['n'] += 1
        if rel in EXACT: e['exact'].append(v)
        elif rel in RIGHT: e['right'].append(v)
        elif rel in LEFT: e['left'].append(v)
    out = {}
    for k, e in by.items():
        if e['exact']:
            status = 'exact'; val = float(np.median(e['exact']))
        elif e['right']:
            status = 'right_censored'; val = float(max(e['right']))  # most informative (highest) lower bound
        elif e['left']:
            status = 'left_censored_only'; val = float(min(e['left']))
        else:
            status = 'unqualified'; val = None
        out[k] = dict(status=status, value=val, n_records=e['n'], n_exact=len(e['exact']), n_right=len(e['right']), n_left=len(e['left']))
    return out

def scaffolds(df, mask=None):
    sub = df if mask is None else df[mask]
    return int(sub['murcko_scaffold'].nunique())

summary = {'chembl_status': STATUS, 'standardization': 'RDKit Cleanup + largest fragment (desalt); parent molecule structures from ChEMBL molecule endpoint; deduplication by InChIKey connectivity block of the standardized parent; ' + uncharger_note,
           'value_rules': "exact: standard_relation '=' or null; right-censored: '>' or '>='; left-censored ('<','<=') records are not used as exact and compounds with only left-censored records are flagged left_censored_only and excluded from paired counts. Records with data_validity_comment in {Potential transcription error, Potential missing data} dropped. Biochemical: assay_type B, standard_type IC50/Ki, standard_units nM, pBiochem = 9 - log10(nM).",
           'targets': {}}

# ---------------- IDO1 assay classification ----------------
MAMMALIAN = re.compile(r'hela|hek ?293|hek293|a375|pbmc|sk-?ov|a-?431|thp-?1|thp1|bxpc|mda-mb|mcf-?7|u87|bt-549|a-?172|a549|hct-?116|hepg2|lxf-289|dan-g|oci-aml2|p815|lltc|cos1|trex|dendritic|human tumor cells|cell-based|cell based|cellular|intracellular', re.I)
ECOLI_EXPR = re.compile(r'escherichia coli|e\. coli', re.I)
KYN = re.compile(r'kyn|kynurenine|tryptophan degradation|formyl', re.I)
TCELL = re.compile(r't-cell proliferation|t cell proliferation', re.I)
PURIFIED = re.compile(r'purified', re.I)

def classify_ido1(desc):
    s = desc or ''
    if TCELL.search(s):
        return 'cellular_immune_functional_non_kynurenine'
    if MAMMALIAN.search(s):
        if PURIFIED.search(s):
            return 'biochemical_enzyme'
        return 'cellular_kynurenine_on_target'
    return 'biochemical_enzyme'

def build_biochem(tk, std, exclude_cellular=False):
    d = raw[tk]
    recs = []; dropped = Counter(); cls_counter = Counter(); cls_desc = defaultdict(Counter)
    cell_recs = []
    for a in d['biochem_all_assay_types']:
        if a['assay_type'] != 'B': dropped['not_assay_type_B'] += 1; continue
        if a['standard_type'] not in ('IC50', 'Ki') or a['standard_units'] != 'nM': dropped['type_or_units'] += 1; continue
        v = fval(a)
        if v is None: dropped['no_positive_standard_value'] += 1; continue
        if a['data_validity_comment'] in DROP_VALIDITY: dropped['validity_' + a['data_validity_comment']] += 1; continue
        pid = a['parent_molecule_chembl_id'] or a['molecule_chembl_id']
        if pid not in std: dropped['no_structure'] += 1; continue
        key = std[pid]['inchikey_connectivity']
        if exclude_cellular:
            c = classify_ido1(a['assay_description'])
            cls_counter[c] += 1; cls_desc[c][a['assay_description'] or ''] += 1
            if c != 'biochemical_enzyme':
                cell_recs.append((key, a['standard_relation'], v, c, pid))
                continue
        recs.append((key, a['standard_relation'], v, pid))
    return recs, cell_recs, dropped, cls_counter, cls_desc

def compound_table(std):
    rows = {}
    for pid, st in std.items():
        k = st['inchikey_connectivity']
        rows.setdefault(k, {'key': k, 'parent_chembl_ids': set(), **st})
        rows[k]['parent_chembl_ids'].add(pid)
    return rows

def base_df(std, bio_agg):
    ct = compound_table(std)
    rows = []
    for k, b in bio_agg.items():
        r = dict(ct[k]); r['parent_chembl_ids'] = ';'.join(sorted(r['parent_chembl_ids']))
        r.update({'biochem_status': b['status'], 'biochem_median_nM': b['value'], 'biochem_n_records': b['n_records'],
                  'biochem_n_exact_records': b['n_exact'], 'biochem_n_right_censored_records': b['n_right'],
                  'pBiochem': round(9 - math.log10(b['value']), 4) if (b['value'] and b['status'] in ('exact', 'right_censored')) else None})
        rows.append(r)
    return pd.DataFrame(rows)

def mic_ugml(a, mw):
    u = a['standard_units']; v = fval(a)
    if v is None: return None, 'no_value'
    if u == 'ug.mL-1': return v, 'ug.mL-1'
    if u == 'nM':
        return v * mw / 1e6, 'nM_converted_with_MW'
    return None, 'no_standard_units'

def bacterial(tk, org_ok, label):
    d = raw[tk]
    std, missing = mol_maps(tk)
    recs, _, dropped, _, _ = build_biochem(tk, std)
    bio_agg = agg_endpoint([(k, rel, v) for k, rel, v, pid in recs])
    df = base_df(std, bio_agg)
    mw = {r['key']: r['MW'] for _, r in df.iterrows()}
    mrecs = []; mdrop = Counter(); unit_conv = Counter(); org_counter = Counter()
    for a in d['mic_records']:
        o = a.get('target_organism') or ''
        if not org_ok(o): mdrop['organism_not_matched'] += 1; continue
        org_counter[o] += 1
        if a['data_validity_comment'] in DROP_VALIDITY: mdrop['validity'] += 1; continue
        pid = a['parent_molecule_chembl_id'] or a['molecule_chembl_id']
        if pid not in std: mdrop['parent_not_in_biochem_structures'] += 1; continue
        k = std[pid]['inchikey_connectivity']
        if k not in mw: mdrop['compound_without_valid_biochem_record'] += 1; continue
        val, how = mic_ugml(a, mw[k])
        unit_conv[how] += 1
        if val is None: mdrop['mic_' + how] += 1; continue
        rel = a['standard_relation']
        if rel is None and a.get('relation') is None and a['standard_units'] is None:
            pass
        mrecs.append((k, rel, val))
    mic_agg = agg_endpoint(mrecs)
    df['paired'] = df['key'].isin(mic_agg.keys())
    for col in ['mic_status', 'mic_median_ug_mL', 'mic_n_records', 'mic_n_exact_records', 'mic_n_right_censored_records', 'pMIC']:
        df[col] = None
    for i, r in df.iterrows():
        m = mic_agg.get(r['key'])
        if not m: continue
        df.at[i, 'mic_status'] = m['status']; df.at[i, 'mic_median_ug_mL'] = m['value']
        df.at[i, 'mic_n_records'] = m['n_records']; df.at[i, 'mic_n_exact_records'] = m['n_exact']; df.at[i, 'mic_n_right_censored_records'] = m['n_right']
        if m['value'] and m['status'] in ('exact', 'right_censored'):
            molar = m['value'] * 1e-3 / r['MW']
            df.at[i, 'pMIC'] = round(-math.log10(molar), 4)
    # paired definition: biochemical usable (exact or right-censored) AND MIC usable (exact or right-censored)
    bio_ok = df['biochem_status'].isin(['exact', 'right_censored'])
    mic_ok = df['mic_status'].isin(['exact', 'right_censored'])
    df['is_paired'] = bio_ok & mic_ok
    df['is_censored'] = df['is_paired'] & ((df['biochem_status'] == 'right_censored') | (df['mic_status'] == 'right_censored'))
    df['mic_is_censored'] = df['mic_status'] == 'right_censored'
    df['biochem_is_censored'] = df['biochem_status'] == 'right_censored'
    df['delta_pActivity'] = [round(b - p, 4) if (ip and bs == 'exact' and ms == 'exact' and b is not None and p is not None) else None
                             for ip, bs, ms, b, p in zip(df['is_paired'], df['biochem_status'], df['mic_status'], df['pBiochem'], df['pMIC'])]
    paired = df[df['is_paired']].copy()
    paired = paired.sort_values(['mic_status', 'parent_chembl_ids'])
    paired.to_csv(f'datasets/{tk}_paired.csv', index=False)
    df.to_csv(f'datasets/{tk}_biochem_all_compounds.csv', index=False)
    s = {
        'label': label, 'chembl_id': d['chembl_id'],
        'biochem_records_used': len(recs), 'biochem_records_dropped': dict(dropped),
        'biochem_unique_compounds_standardized': int(len(df)),
        'biochem_compounds_exact': int((df['biochem_status'] == 'exact').sum()),
        'biochem_compounds_right_censored_only': int((df['biochem_status'] == 'right_censored').sum()),
        'molecules_without_parsable_structure': missing,
        'mic_organism_records_matched': dict(org_counter), 'mic_records_dropped': dict(mdrop), 'mic_unit_handling': dict(unit_conv),
        'paired_compounds_total': int(len(paired)),
        'paired_compounds_exact_MIC': int((paired['mic_status'] == 'exact').sum()),
        'paired_compounds_right_censored_MIC': int((paired['mic_status'] == 'right_censored').sum()),
        'paired_compounds_exact_MIC_and_exact_biochem': int(((paired['mic_status'] == 'exact') & (paired['biochem_status'] == 'exact')).sum()),
        'paired_compounds_with_right_censored_biochem': int((paired['biochem_status'] == 'right_censored').sum()),
        'paired_compounds_any_right_censored_(MIC_or_biochem)': int(paired['is_censored'].sum()),
        'unique_bemis_murcko_scaffolds_paired': scaffolds(paired),
        'unique_bemis_murcko_scaffolds_paired_exact_MIC': scaffolds(paired, paired['mic_status'] == 'exact'),
        'unique_bemis_murcko_scaffolds_paired_right_censored_MIC': scaffolds(paired, paired['mic_status'] == 'right_censored'),
        'compounds_with_MIC_left_censored_only': int((df['mic_status'] == 'left_censored_only').sum()),
    }
    summary['targets'][tk] = s
    return s

def cancer(tk, label):
    d = raw[tk]
    std, missing = mol_maps(tk)
    is_ido = tk == 'human_ido1'
    recs, cell_recs, dropped, cls_counter, cls_desc = build_biochem(tk, std, exclude_cellular=is_ido)
    bio_agg = agg_endpoint([(k, rel, v) for k, rel, v, pid in recs])
    df = base_df(std, bio_agg)
    tt = {t['target_chembl_id']: t for t in d['paired_targets']}
    crecs = []; cdrop = Counter(); cls_cell = Counter(); line_counter = Counter()
    for a in d['functional_records']:
        t = tt.get(a['target_chembl_id'], {})
        if t.get('target_type') != 'CELL-LINE': cdrop['target_not_CELL-LINE'] += 1; continue
        if a['standard_type'] not in ('IC50', 'GI50', 'EC50'): cdrop['type'] += 1; continue
        if a['data_validity_comment'] in DROP_VALIDITY: cdrop['validity'] += 1; continue
        pid = a['parent_molecule_chembl_id'] or a['molecule_chembl_id']
        if pid not in std: cdrop['no_structure'] += 1; continue
        k = std[pid]['inchikey_connectivity']
        v = fval(a)
        if v is None: cdrop['no_positive_standard_value'] += 1; continue
        u = a['standard_units']
        if u == 'nM': vn = v
        elif u == 'ug.mL-1': vn = v * 1e6 / std[pid]['MW']
        else: cdrop['units_not_convertible'] += 1; continue
        desc = (a['assay_description'] or '')
        org = a.get('target_organism')
        # classification
        if is_ido:
            if re.search(r'kynurenine|kyn\b', desc, re.I) and not re.search(r'cytotox|viab', desc, re.I):
                c = 'on_target_kynurenine'
            elif re.search(r'cytotox|viab|growth inhib|prolifer|mtt|anticancer|anti-cancer', desc, re.I) or a['standard_type'] == 'GI50':
                c = 'general_cytotoxicity_or_growth_inhibition'
            else:
                c = 'other_or_unspecified_cellular'
        else:
            if org == 'Homo sapiens' and (re.search(r'cytotox|viab|growth inhib|prolifer|anticancer|anti-cancer|antitumo|anti-tumo|tumor', desc, re.I) or a['standard_type'] == 'GI50'):
                c = 'human_cancer_cell_growth_or_cytotoxicity'
            elif org == 'Homo sapiens':
                c = 'human_cell_other_or_unspecified'
            else:
                c = 'non_human_or_unknown_organism_cell_line'
        cls_cell[c] += 1
        line_counter[t.get('pref_name')] += 1
        crecs.append((k, a['standard_relation'], vn, c, t.get('pref_name'), org, a['standard_type']))
    cell_agg = agg_endpoint([(k, rel, v) for k, rel, v, *_ in crecs])
    df['cell_status'] = None
    for i, r in df.iterrows():
        m = cell_agg.get(r['key'])
        if m:
            df.at[i, 'cell_status'] = m['status']; 
    for col in ['cell_median_nM', 'cell_n_records', 'cell_n_exact_records', 'cell_n_right_censored_records', 'pCell', 'cell_classes', 'cell_lines', 'cell_standard_types']:
        df[col] = None
    byk = defaultdict(list)
    for rec in crecs: byk[rec[0]].append(rec)
    for i, r in df.iterrows():
        m = cell_agg.get(r['key'])
        if not m: continue
        df.at[i, 'cell_median_nM'] = m['value']; df.at[i, 'cell_n_records'] = m['n_records']
        df.at[i, 'cell_n_exact_records'] = m['n_exact']; df.at[i, 'cell_n_right_censored_records'] = m['n_right']
        if m['value'] and m['status'] in ('exact', 'right_censored'):
            df.at[i, 'pCell'] = round(9 - math.log10(m['value']), 4)
        rr = byk[r['key']]
        df.at[i, 'cell_classes'] = ';'.join(sorted({x[3] for x in rr}))
        df.at[i, 'cell_lines'] = ';'.join(sorted({str(x[4]) for x in rr}))
        df.at[i, 'cell_standard_types'] = ';'.join(sorted({str(x[6]) for x in rr}))
    bio_ok = df['biochem_status'].isin(['exact', 'right_censored'])
    cell_ok = df['cell_status'].isin(['exact', 'right_censored'])
    df['is_paired'] = bio_ok & cell_ok
    df['is_censored'] = df['is_paired'] & ((df['biochem_status'] == 'right_censored') | (df['cell_status'] == 'right_censored'))
    df['delta_pActivity'] = [round(b - p, 4) if (ip and bs == 'exact' and cs == 'exact' and b is not None and p is not None) else None
                             for ip, bs, cs, b, p in zip(df['is_paired'], df['biochem_status'], df['cell_status'], df['pBiochem'], df['pCell'])]
    s = {'label': label, 'chembl_id': d['chembl_id'],
         'biochem_records_used': len(recs), 'biochem_records_dropped': dict(dropped),
         'biochem_unique_compounds_standardized': int(len(df)),
         'biochem_compounds_exact': int((df['biochem_status'] == 'exact').sum()),
         'biochem_compounds_right_censored_only': int((df['biochem_status'] == 'right_censored').sum()),
         'molecules_without_parsable_structure': missing,
         'cell_line_F_records_dropped': dict(cdrop), 'cell_line_F_record_classes': dict(cls_cell)}
    paired = df[df['is_paired']].copy()
    s.update({
        'paired_cell_line_F_compounds_total': int(len(paired)),
        'paired_cell_line_F_exact': int((paired['cell_status'] == 'exact').sum()),
        'paired_cell_line_F_right_censored': int((paired['cell_status'] == 'right_censored').sum()),
        'paired_cell_line_F_exact_cell_and_exact_biochem': int(((paired['cell_status'] == 'exact') & (paired['biochem_status'] == 'exact')).sum()),
        'paired_with_right_censored_biochem': int((paired['biochem_status'] == 'right_censored').sum()),
        'paired_any_right_censored_(cell_or_biochem)': int(paired['is_censored'].sum()),
        'unique_bemis_murcko_scaffolds_paired_cell_line_F': scaffolds(paired),
        'unique_bemis_murcko_scaffolds_paired_cell_line_F_exact': scaffolds(paired, paired['cell_status'] == 'exact'),
    })
    if not is_ido:
        # clean subset: compounds with >=1 human cancer cell growth/cytotoxicity record
        clean_keys = {k for k, rr in byk.items() if any(x[3] == 'human_cancer_cell_growth_or_cytotoxicity' for x in rr)}
        clean_recs = [(k, rel, v) for k, rel, v, c, *_ in crecs if c == 'human_cancer_cell_growth_or_cytotoxicity']
        clean_agg = agg_endpoint(clean_recs)
        df['clean_cell_status'] = df['key'].map(lambda k: clean_agg[k]['status'] if k in clean_agg else None)
        df['clean_cell_median_nM'] = df['key'].map(lambda k: clean_agg[k]['value'] if k in clean_agg else None)
        df['in_clean_human_cancer_subset'] = bio_ok & df['clean_cell_status'].isin(['exact', 'right_censored'])
        sub = df[df['in_clean_human_cancer_subset']]
        s.update({'clean_subset_definition': 'paired compounds with at least one assay_type F CELL-LINE record on a Homo sapiens cell line whose description indicates cytotoxicity / viability / growth inhibition / proliferation (or standard_type GI50)',
                  'clean_human_cancer_subset_compounds': int(len(sub)),
                  'clean_human_cancer_subset_exact': int((sub['clean_cell_status'] == 'exact').sum()),
                  'clean_human_cancer_subset_right_censored': int((sub['clean_cell_status'] == 'right_censored').sum()),
                  'clean_human_cancer_subset_unique_bemis_murcko_scaffolds': scaffolds(sub)})
        # defined classic antifolate lines
        defined = {'CCRF-CEM', 'K-562', 'K562', 'MCF7', 'MCF-7'}
        defline = defaultdict(list)
        for k, rel, v, c, line, org, st in crecs:
            if line in defined: defline[k].append((k, rel, v))
        dl_agg = agg_endpoint([x for v in defline.values() for x in v])
        df['defined_lines_status'] = df['key'].map(lambda k: dl_agg[k]['status'] if k in dl_agg else None)
        dsub = df[bio_ok & df['defined_lines_status'].isin(['exact', 'right_censored'])]
        s.update({'defined_antifolate_cell_lines': sorted(defined), 'defined_line_subset_compounds': int(len(dsub)),
                  'defined_line_subset_exact': int((dsub['defined_lines_status'] == 'exact').sum()),
                  'defined_line_subset_right_censored': int((dsub['defined_lines_status'] == 'right_censored').sum()),
                  'defined_line_subset_unique_bemis_murcko_scaffolds': scaffolds(dsub),
                  'cell_line_names_top': dict(line_counter.most_common(15))})
        out = df[df['is_paired']].sort_values(['cell_status', 'parent_chembl_ids'])
        out.to_csv(f'datasets/{tk}_paired.csv', index=False)
    else:
        # cellular kynurenine records deposited on CHEMBL4685 as assay_type B
        on_recs = [(k, rel, v) for k, rel, v, c, pid in cell_recs if c == 'cellular_kynurenine_on_target']
        imm_recs = [(k, rel, v) for k, rel, v, c, pid in cell_recs if c == 'cellular_immune_functional_non_kynurenine']
        on_agg = agg_endpoint(on_recs); imm_agg = agg_endpoint(imm_recs)
        # compounds that only appear in cellular records still need a row if they have biochemical enzyme data; pairing requires enzyme biochem
        df['cell_kyn_status'] = df['key'].map(lambda k: on_agg[k]['status'] if k in on_agg else None)
        df['cell_kyn_median_nM'] = df['key'].map(lambda k: on_agg[k]['value'] if k in on_agg else None)
        df['pCell_kynurenine'] = [round(9 - math.log10(v), 4) if (v and st in ('exact', 'right_censored')) else None for v, st in zip(df['cell_kyn_median_nM'], df['cell_kyn_status'])]
        df['in_on_target_cellular_kynurenine_subset'] = bio_ok & df['cell_kyn_status'].isin(['exact', 'right_censored'])
        on_only_keys = set(on_agg) - set(df['key'])
        sub = df[df['in_on_target_cellular_kynurenine_subset']]
        s.update({
            'ido1_target_record_classification': dict(cls_counter),
            'ido1_classification_rule': 'Records on CHEMBL4685 (assay_type B, IC50/Ki, nM) whose description names a mammalian cell line / cell-based format (HeLa, HEK293, A375, SKOV3, A431, PBMC, THP-1, etc.) are cellular kynurenine assays; T-cell proliferation readouts are separated; all others (recombinant/purified enzyme, E. coli-expressed protein) are biochemical enzyme assays. Descriptions were reviewed manually from datasets/raw/ido1_celllike_descriptions.txt.',
            'on_target_cellular_kynurenine_records': len(on_recs),
            'on_target_cellular_kynurenine_subset_compounds_paired_with_enzyme': int(len(sub)),
            'on_target_cellular_kynurenine_subset_exact': int((sub['cell_kyn_status'] == 'exact').sum()),
            'on_target_cellular_kynurenine_subset_right_censored': int((sub['cell_kyn_status'] == 'right_censored').sum()),
            'on_target_cellular_kynurenine_subset_exact_cell_and_exact_enzyme': int(((sub['cell_kyn_status'] == 'exact') & (sub['biochem_status'] == 'exact')).sum()),
            'on_target_cellular_kynurenine_subset_unique_bemis_murcko_scaffolds': scaffolds(sub),
            'cellular_kynurenine_compounds_without_enzyme_record': len(on_only_keys),
            'immune_functional_non_kynurenine_records': len(imm_recs),
        })
        # union output: paired if enzyme biochem AND (cell-line F OR cellular kynurenine)
        df['is_paired_any_cellular'] = bio_ok & (cell_ok | df['cell_kyn_status'].isin(['exact', 'right_censored']))
        out = df[df['is_paired_any_cellular']].sort_values(['parent_chembl_ids'])
        out.to_csv(f'datasets/{tk}_paired.csv', index=False)
        s['output_rows_union_cell_line_F_or_cellular_kynurenine'] = int(len(out))
        with open('datasets/raw/ido1_classification_descriptions.json', 'w') as f:
            json.dump({c: dict(v) for c, v in cls_desc.items()}, f, indent=1)
    df.to_csv(f'datasets/{tk}_biochem_all_compounds.csv', index=False)
    summary['targets'][tk] = s
    return s

if __name__ == '__main__':
    bacterial('mtb_inha', lambda o: o == 'Mycobacterium tuberculosis' or o.startswith('Mycobacterium tuberculosis (strain'), 'M. tuberculosis InhA')
    bacterial('ecoli_dhfr', lambda o: o == 'Escherichia coli', 'E. coli DHFR')
    cancer('human_dhfr', 'Human DHFR')
    cancer('human_ido1', 'Human IDO1')
    json.dump(summary, open('datasets/curation_summary.json', 'w'), indent=1)
    print(json.dumps(summary, indent=1))
