#!/usr/bin/env python
"""Phase 3 analysis: H4 delta_Score_cof invasion detector and H3 scaffold-split
exact + right-censored benchmark, plus cross-barrier delta_pActivity.

Censoring convention
--------------------
A right-censored concentration (MIC / IC50 reported as '> x') means the true
concentration is >= x, i.e. the compound is LESS potent than x indicates.
On the concentration scale (nM, or log10 concentration) this is ordinary RIGHT
censoring of the "time" variable. On the pActivity scale (p = -log10 C) it is
left censoring. Track B therefore models log10(concentration / nM) with
XGBoost survival:cox, labels = +log10(C) for exact and -log10(C) for
right-censored observations (XGBoost convention: negative label = right censored).
XGBoost survival:cox returns a risk score; empirically higher risk = shorter
time = lower concentration = more potent, so Harrell's C-index is computed with
the risk score as the "predicted potency" ranking.
"""
import json, math, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
import xgboost as xgb
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, QED
from rdkit.Chem import rdFingerprintGenerator
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')
warnings.filterwarnings('ignore')

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase3_benchmark'
TARGETS = ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']
LABEL = {'mtb_inha': 'Mtb InhA', 'ecoli_dhfr': 'E. coli DHFR', 'human_dhfr': 'Human DHFR', 'human_ido1': 'Human IDO1'}
NBOOT = 1000
SEED = 42

# ------------------------------------------------------------------ data
dock = pd.read_csv(f'{OUT}/phase3_docking_all.csv')
liglog = {l['key']: l for l in json.load(open(f'{OUT}/logs/ligand_preparation_log.json'))}

def endpoint_frame(t, subset=None):
    d = pd.read_csv(f'{BASE}/datasets/{t}_paired.csv')
    if t == 'human_ido1':
        d = d[d['in_on_target_cellular_kynurenine_subset'] == True].copy()
        d['cell_status_'] = d['cell_kyn_status']; d['cell_nM'] = d['cell_kyn_median_nM']; d['pCell_'] = d['pCell_kynurenine']
        d['endpoint'] = 'cellular kynurenine IC50'
    elif t == 'human_dhfr':
        if subset == 'cancer':
            d = d[d['in_clean_human_cancer_subset'] == True].copy()
            d['cell_status_'] = d['clean_cell_status']; d['cell_nM'] = d['clean_cell_median_nM']
            d['pCell_'] = 9.0 - np.log10(d['cell_nM'])
            d['endpoint'] = 'human cancer-cell growth/cytotoxicity'
        else:
            d['cell_status_'] = d['cell_status']; d['cell_nM'] = d['cell_median_nM']; d['pCell_'] = d['pCell']
            d['endpoint'] = 'cell-line assay (all paired)'
    else:
        d['cell_status_'] = d['mic_status']
        d['pCell_'] = d['pMIC']
        d['cell_nM'] = 10 ** (9.0 - d['pMIC'])  # molar MIC in nM derived from curated pMIC
        d['endpoint'] = 'whole-cell MIC'
    d['murcko_group'] = d['murcko_scaffold'].fillna('').replace('', np.nan)
    # acyclic compounds (empty Bemis-Murcko scaffold): each treated as its own group
    miss = d['murcko_group'].isna()
    d.loc[miss, 'murcko_group'] = ['ACYCLIC_' + k for k in d.loc[miss, 'key']]
    d['target'] = t
    return d

frames = {}
for t in TARGETS:
    frames[t] = endpoint_frame(t)
frames['human_dhfr_cancer'] = endpoint_frame('human_dhfr', 'cancer')

# merge docking
dcols = [c for c in dock.columns if c not in ('parent_chembl_ids', 'canonical_smiles', 'murcko_scaffold')]
for k in list(frames):
    t = 'human_dhfr' if k == 'human_dhfr_cancer' else k
    dd = dock[dock.target == t][dcols].drop(columns=['target'])
    frames[k] = frames[k].merge(dd, on='key', how='left')

# ------------------------------------------------------------------ descriptors
DESC = {
    'MW': Descriptors.MolWt, 'LogP': Crippen.MolLogP, 'TPSA': rdMolDescriptors.CalcTPSA,
    'HBD': rdMolDescriptors.CalcNumHBD, 'HBA': rdMolDescriptors.CalcNumHBA,
    'RotBonds': rdMolDescriptors.CalcNumRotatableBonds, 'HeavyAtoms': lambda m: m.GetNumHeavyAtoms(),
    'Rings': rdMolDescriptors.CalcNumRings, 'AromaticRings': rdMolDescriptors.CalcNumAromaticRings,
    'FractionCSP3': rdMolDescriptors.CalcFractionCSP3, 'FormalCharge': Chem.GetFormalCharge,
    'MolMR': Crippen.MolMR, 'QED': QED.qed, 'Heteroatoms': rdMolDescriptors.CalcNumHeteroatoms,
}
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
feat_cache = {}
def featurize(key, smi):
    if key in feat_cache:
        return feat_cache[key]
    m = Chem.MolFromSmiles(smi)
    desc = [float(f(m)) for f in DESC.values()]
    fp = gen.GetFingerprintAsNumPy(m).astype(float)
    feat_cache[key] = (np.array(desc), fp)
    return feat_cache[key]

for k, d in frames.items():
    dd, ff = zip(*[featurize(r.key, r.canonical_smiles) for r in d.itertuples()])
    d['_desc'] = list(dd); d['_fp'] = list(ff)

def X_of(d, fset):
    desc = np.vstack(d['_desc'].values); fp = np.vstack(d['_fp'].values)
    two = np.hstack([desc, fp])
    rp = d['score_Rplus'].values.reshape(-1, 1).astype(float)
    rm = d['score_Rminus'].values.reshape(-1, 1).astype(float)
    ds = d['delta_score_cof'].values.reshape(-1, 1).astype(float)
    pb = d['pBiochem'].values.reshape(-1, 1).astype(float)
    return {'Rminus_score': rm, 'Rplus_score': rp, '2D': two, '2D+Rminus': np.hstack([two, rm]),
            '2D+Rplus': np.hstack([two, rp]), '2D+Rplus+dScore': np.hstack([two, rp, ds]),
            'pBiochem': pb, '2D+pBiochem': np.hstack([two, pb])}[fset]

# ------------------------------------------------------------------ helpers
def scaffold_folds(groups, n_splits=5):
    gkf = GroupKFold(n_splits=n_splits)
    idx = np.arange(len(groups))
    return list(gkf.split(idx, groups=groups))

def check_leak(groups, folds):
    bad = 0
    for tr, te in folds:
        bad += len(set(groups[tr]) & set(groups[te]))
    return bad

def cluster_boot_indices(groups, rng):
    uniq = np.unique(groups)
    samp = rng.choice(uniq, size=len(uniq), replace=True)
    pos = {g: np.where(groups == g)[0] for g in uniq}
    return np.concatenate([pos[g] for g in samp])

def boot_ci(fn, groups, n=NBOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        ii = cluster_boot_indices(groups, rng)
        try:
            v = fn(ii)
        except Exception:
            v = np.nan
        if v is not None and np.isfinite(v):
            vals.append(v)
    if len(vals) < 10:
        return [None, None, len(vals)]
    return [round(float(np.percentile(vals, 2.5)), 4), round(float(np.percentile(vals, 97.5)), 4), len(vals)]

def spearman(a, b):
    if len(a) < 3 or np.std(a) == 0 or np.std(b) == 0:
        return np.nan
    return float(stats.spearmanr(a, b)[0])

def harrell_c(time, event, risk):
    """Harrell's C for right-censored 'time' (here log concentration). risk: higher = higher hazard
    = shorter time. Comparable pairs: i has event and time_i < time_j (or tie with j censored)."""
    time = np.asarray(time, float); event = np.asarray(event, bool); risk = np.asarray(risk, float)
    n = len(time)
    conc = 0.0; comp = 0.0
    order = np.argsort(time)
    for a in range(n):
        i = order[a]
        if not event[i]:
            continue
        for b in range(a + 1, n):
            j = order[b]
            if time[j] > time[i]:
                comp += 1
                if risk[i] > risk[j]:
                    conc += 1
                elif risk[i] == risk[j]:
                    conc += 0.5
            elif time[j] == time[i] and not event[j]:
                comp += 1
                if risk[i] > risk[j]:
                    conc += 1
                elif risk[i] == risk[j]:
                    conc += 0.5
    return conc / comp if comp > 0 else np.nan

# ==================================================================
# H4 detector
# ==================================================================
def youden(y, s):
    fpr, tpr, thr = roc_curve(y, s)
    j = tpr - fpr
    k = int(np.argmax(j))
    return float(thr[k]), float(tpr[k]), float(fpr[k])

def detector_eval(d, label_col, score):
    y = d[label_col].values.astype(int)
    s = np.asarray(score, float)
    out = dict(n=int(len(y)), n_invading=int(y.sum()), invasion_rate=round(float(y.mean()), 4))
    if y.sum() == 0 or y.sum() == len(y):
        out['note'] = 'single class; AUC undefined'
        return out
    auc = float(roc_auc_score(y, s))
    out['roc_auc_delta_score_cof'] = round(auc, 4)
    out['roc_auc_neg_delta_score_cof'] = round(1 - auc, 4)
    direction = 'higher delta_Score_cof -> invading' if auc >= 0.5 else 'lower delta_Score_cof -> invading'
    out['empirical_direction'] = direction
    sgn = 1.0 if auc >= 0.5 else -1.0
    out['roc_auc_in_empirical_direction'] = round(max(auc, 1 - auc), 4)
    pr = float(average_precision_score(y, sgn * s))
    out['pr_auc_in_empirical_direction'] = round(pr, 4)
    out['pr_auc_baseline_prevalence'] = round(float(y.mean()), 4)
    thr, tpr, fpr = youden(y, sgn * s)
    pred = (sgn * s) >= thr
    tp = int((pred & (y == 1)).sum()); fp = int((pred & (y == 0)).sum())
    fn = int((~pred & (y == 1)).sum()); tn = int((~pred & (y == 0)).sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / (tp + fn) if tp + fn else np.nan
    f1 = 2 * prec * rec / (prec + rec) if prec + rec > 0 else np.nan
    out['youden_threshold_on_delta_score_cof'] = round(float(sgn * thr), 4)
    out['youden_rule'] = ('delta_Score_cof >= %.3f' % thr) if sgn > 0 else ('delta_Score_cof <= %.3f' % (-thr))
    out['youden_sensitivity'] = round(float(tpr), 4); out['youden_specificity'] = round(float(1 - fpr), 4)
    out['youden_precision'] = round(float(prec), 4); out['youden_recall'] = round(float(rec), 4); out['youden_F1'] = round(float(f1), 4)
    out['confusion_at_youden'] = dict(TP=tp, FP=fp, FN=fn, TN=tn)
    g = d['murcko_group'].values
    def auc_fn(ii):
        yy = y[ii]
        if yy.sum() == 0 or yy.sum() == len(yy):
            return np.nan
        return roc_auc_score(yy, s[ii])
    ci = boot_ci(auc_fn, g)
    out['roc_auc_delta_score_cof_scaffold_boot95CI'] = ci[:2]
    def auc_dir_fn(ii):
        v = auc_fn(ii)
        return max(v, 1 - v) if np.isfinite(v) else np.nan
    out['roc_auc_in_empirical_direction_scaffold_boot95CI'] = boot_ci(auc_dir_fn, g)[:2]
    def pr_fn(ii):
        yy = y[ii]
        if yy.sum() == 0:
            return np.nan
        return average_precision_score(yy, sgn * s[ii])
    out['pr_auc_scaffold_boot95CI'] = boot_ci(pr_fn, g)[:2]
    # Mann-Whitney
    a = s[y == 1]; b = s[y == 0]
    out['median_delta_invading'] = round(float(np.median(a)), 3)
    out['median_delta_noninvading'] = round(float(np.median(b)), 3)
    out['mannwhitney_p'] = float(stats.mannwhitneyu(a, b, alternative='two-sided').pvalue)
    return out

H4 = {}
ok_dock = dock[(dock.status_Rplus == 'ok') & (dock.status_Rminus == 'ok')].copy()
ok_dock['murcko_group'] = ok_dock['murcko_scaffold'].fillna('').replace('', np.nan)
miss = ok_dock['murcko_group'].isna()
ok_dock.loc[miss, 'murcko_group'] = ['ACYCLIC_' + k for k in ok_dock.loc[miss, 'key']]
# pooled bootstrap clusters: scaffold within target (same scaffold in two targets = two clusters)
ok_dock['pool_group'] = ok_dock['target'] + '|' + ok_dock['murcko_group']

for label_col, tag in [('invasion_phase2_Rminus', 'phase2_definition_primary'), ('invasion_lt2p0_Rminus', 'ge1_atom_lt2p0'),
                       ('invasion_lt2p5_Rminus', 'ge1_atom_lt2p5')]:
    H4[tag] = {}
    for t in TARGETS:
        H4[tag][t] = detector_eval(ok_dock[ok_dock.target == t], label_col, ok_dock.loc[ok_dock.target == t, 'delta_score_cof'].values)
    dd = ok_dock.copy(); dd['murcko_group'] = dd['pool_group']
    H4[tag]['pooled'] = detector_eval(dd, label_col, dd['delta_score_cof'].values)

# R+ invasion control
H4['Rplus_top1_invasion_counts'] = {t: int(ok_dock.loc[ok_dock.target == t, 'invasion_phase2_Rplus'].sum()) for t in TARGETS}
H4['Rplus_top1_invasion_counts']['pooled'] = int(ok_dock['invasion_phase2_Rplus'].sum())

# detector using R- score alone and R+ score alone (context)
H4['other_scores_primary_label'] = {}
for t in TARGETS + ['pooled']:
    d = ok_dock if t == 'pooled' else ok_dock[ok_dock.target == t]
    y = d['invasion_phase2_Rminus'].values.astype(int)
    if 0 < y.sum() < len(y):
        H4['other_scores_primary_label'][t] = dict(
            roc_auc_score_Rminus=round(float(roc_auc_score(y, d['score_Rminus'])), 4),
            roc_auc_score_Rplus=round(float(roc_auc_score(y, d['score_Rplus'])), 4))

# LOTO transferability: logistic regression on delta_Score_cof + 2D descriptors (14 descriptors + ECFP4)
feat = {}
for r in ok_dock.itertuples():
    feat[r.key] = featurize(r.key, r.canonical_smiles)
LOTO = {}
for label_col in ['invasion_phase2_Rminus']:
    for held in TARGETS:
        tr = ok_dock[ok_dock.target != held]; te = ok_dock[ok_dock.target == held]
        res = {}
        for name, cols in [('delta_only', 'd'), ('2D_only', '2d'), ('delta_plus_2D', 'both')]:
            def mat(dd):
                ds = dd['delta_score_cof'].values.reshape(-1, 1)
                two = np.hstack([np.vstack([feat[k][0] for k in dd.key]), np.vstack([feat[k][1] for k in dd.key])])
                return {'d': ds, '2d': two, 'both': np.hstack([ds, two])}[cols]
            ytr = tr[label_col].values.astype(int); yte = te[label_col].values.astype(int)
            clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=0.1, solver='liblinear'))
            clf.fit(mat(tr), ytr)
            p = clf.predict_proba(mat(te))[:, 1]
            res[name] = round(float(roc_auc_score(yte, p)), 4) if 0 < yte.sum() < len(yte) else None
        # threshold transferred: Youden threshold from training targets applied to held-out target
        ytr = tr[label_col].values.astype(int)
        auc_tr = roc_auc_score(ytr, tr['delta_score_cof'].values)
        sgn = 1.0 if auc_tr >= 0.5 else -1.0
        thr, _, _ = youden(ytr, sgn * tr['delta_score_cof'].values)
        pred = (sgn * te['delta_score_cof'].values) >= thr
        yte = te[label_col].values.astype(int)
        tp = int((pred & (yte == 1)).sum()); fp = int((pred & (yte == 0)).sum())
        fn = int((~pred & (yte == 1)).sum()); tn = int((~pred & (yte == 0)).sum())
        res['transferred_youden_threshold_delta'] = round(float(sgn * thr), 4)
        res['transferred_rule'] = ('delta_Score_cof >= %.3f' % thr) if sgn > 0 else ('delta_Score_cof <= %.3f' % (-thr))
        res['transferred_sensitivity'] = round(tp / (tp + fn), 4) if tp + fn else None
        res['transferred_specificity'] = round(tn / (tn + fp), 4) if tn + fp else None
        res['transferred_precision'] = round(tp / (tp + fp), 4) if tp + fp else None
        res['held_out_invasion_rate'] = round(float(yte.mean()), 4)
        res['n_train'] = int(len(tr)); res['n_test'] = int(len(te))
        LOTO[held] = res
H4['LOTO_primary_label'] = LOTO

# docking ranking vs activity
RANK = {}
for k in TARGETS + ['human_dhfr_cancer']:
    d = frames[k]
    d = d[(d.status_Rplus == 'ok') & (d.status_Rminus == 'ok')]
    res = {}
    for endp, pcol, scol in [('biochem', 'pBiochem', 'biochem_status'), ('cellular', 'pCell_', 'cell_status_')]:
        e = d[d[scol] == 'exact']
        r = dict(n_exact=int(len(e)))
        for cond in ['Rplus', 'Rminus']:
            s = e[f'score_{cond}'].values; y = e[pcol].values
            rho = spearman(s, y)
            r[f'spearman_score_{cond}_vs_p'] = round(rho, 4)
            g = e['murcko_group'].values
            r[f'spearman_score_{cond}_vs_p_scaffold_boot95CI'] = boot_ci(lambda ii, s=s, y=y: spearman(s[ii], y[ii]), g)[:2]
            # potent = top quartile of exact pActivity within this set
            cut = np.quantile(y, 0.75)
            act = (y >= cut).astype(int)
            r['potent_definition'] = f'exact pActivity >= 75th percentile ({cut:.3f})'
            r[f'roc_auc_potent_{cond}'] = round(float(roc_auc_score(act, -s)), 4)
            n_top = max(1, int(round(0.10 * len(e))))
            top = np.argsort(s)[:n_top]  # most negative scores
            r[f'EF10_{cond}'] = round(float((act[top].sum() / n_top) / act.mean()), 3) if act.mean() > 0 else None
        res[endp] = r
    RANK[k] = res

# ==================================================================
# H3 scaffold-split models
# ==================================================================
FSETS_BIO = ['Rminus_score', 'Rplus_score', '2D', '2D+Rminus', '2D+Rplus', '2D+Rplus+dScore']
FSETS_CELL = FSETS_BIO + ['pBiochem', '2D+pBiochem']

def fit_predict_reg(model, Xtr, ytr, Xte):
    if model == 'HGB':
        m = HistGradientBoostingRegressor(random_state=SEED, max_iter=300, learning_rate=0.05, max_leaf_nodes=15)
    elif model == 'Ridge':
        m = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
    m.fit(Xtr, ytr)
    return m.predict(Xte)

def track_a(d, ycol, fsets):
    groups = d['murcko_group'].values
    folds = scaffold_folds(groups)
    leak = check_leak(groups, folds)
    y = d[ycol].values.astype(float)
    out = dict(n=int(len(d)), n_scaffolds=int(len(np.unique(groups))), shared_scaffolds_train_test=int(leak),
               fold_sizes=[int(len(te)) for _, te in folds], models={})
    for model in ['HGB', 'Ridge']:
        out['models'][model] = {}
        for fs in fsets:
            X = X_of(d, fs)
            pred = np.full(len(d), np.nan)
            for tr, te in folds:
                pred[te] = fit_predict_reg(model, X[tr], y[tr], X[te])
            rho = spearman(pred, y)
            pear = float(stats.pearsonr(pred, y)[0]) if np.std(pred) > 0 else np.nan
            rmse = float(np.sqrt(np.mean((pred - y) ** 2)))
            mae = float(np.mean(np.abs(pred - y)))
            out['models'][model][fs] = dict(
                spearman=round(rho, 4), spearman_scaffold_boot95CI=boot_ci(lambda ii: spearman(pred[ii], y[ii]), groups)[:2],
                pearson=round(pear, 4), rmse=round(rmse, 4),
                rmse_scaffold_boot95CI=boot_ci(lambda ii: float(np.sqrt(np.mean((pred[ii] - y[ii]) ** 2))), groups)[:2],
                mae=round(mae, 4))
    return out

def cox_fit_predict(Xtr, time_tr, ev_tr, Xte):
    lab = np.where(ev_tr, time_tr, -time_tr)
    dm = xgb.DMatrix(Xtr, label=lab)
    params = dict(objective='survival:cox', tree_method='hist', max_depth=3, eta=0.05, subsample=0.8,
                  colsample_bytree=0.5, min_child_weight=3, seed=SEED, nthread=4)
    bst = xgb.train(params, dm, num_boost_round=300)
    return bst.predict(xgb.DMatrix(Xte))

def track_b(d, time_col, status_col, fsets):
    groups = d['murcko_group'].values
    folds = scaffold_folds(groups)
    leak = check_leak(groups, folds)
    time = np.log10(d[time_col].values.astype(float))
    ev = (d[status_col].values == 'exact')
    out = dict(n=int(len(d)), n_exact=int(ev.sum()), n_right_censored=int((~ev).sum()),
               n_scaffolds=int(len(np.unique(groups))), shared_scaffolds_train_test=int(leak),
               time_scale='log10(concentration in nM); right-censored on this scale', models={'CoxGB_XGB_survival_cox': {}})
    for fs in fsets:
        X = X_of(d, fs)
        risk = np.full(len(d), np.nan)
        for tr, te in folds:
            risk[te] = cox_fit_predict(X[tr], time[tr], ev[tr], X[te])
        c = harrell_c(time, ev, risk)
        out['models']['CoxGB_XGB_survival_cox'][fs] = dict(
            harrell_c=round(float(c), 4),
            harrell_c_scaffold_boot95CI=boot_ci(lambda ii: harrell_c(time[ii], ev[ii], risk[ii]), groups)[:2])
    return out

H3 = {}
for k in TARGETS + ['human_dhfr_cancer']:
    d0 = frames[k]
    d = d0[(d0.status_Rplus == 'ok') & (d0.status_Rminus == 'ok')].reset_index(drop=True)
    res = dict(n_total=int(len(d0)), n_docked=int(len(d)), endpoint=str(d0['endpoint'].iloc[0]))
    # Track A
    eb = d[d.biochem_status == 'exact'].reset_index(drop=True)
    res['trackA_pBiochem'] = track_a(eb, 'pBiochem', FSETS_BIO)
    ec = d[d.cell_status_ == 'exact'].reset_index(drop=True)
    res['trackA_pCellular'] = track_a(ec, 'pCell_', FSETS_CELL)
    ed = d[(d.cell_status_ == 'exact') & (d.biochem_status == 'exact')].copy()
    ed['delta_p'] = ed['pBiochem'] - ed['pCell_']
    ed = ed.reset_index(drop=True)
    res['trackA_delta_pActivity'] = track_a(ed, 'delta_p', FSETS_CELL)
    # Track B
    res['trackB_cellular_or_MIC'] = track_b(d, 'cell_nM', 'cell_status_', FSETS_CELL)
    db = d[d.biochem_median_nM > 0].reset_index(drop=True)
    res['trackB_biochem'] = track_b(db, 'biochem_median_nM', 'biochem_status', FSETS_BIO)
    H3[k] = res
    print('done H3', k, flush=True)

# ==================================================================
# delta_pActivity distributions
# ==================================================================
DELTA = {}
for k in TARGETS + ['human_dhfr_cancer']:
    d = frames[k]
    ed = d[(d.cell_status_ == 'exact') & (d.biochem_status == 'exact')]
    dp = (ed['pBiochem'] - ed['pCell_']).values
    q1, q3 = np.percentile(dp, [25, 75])
    DELTA[k] = dict(n_both_exact=int(len(dp)), median=round(float(np.median(dp)), 3), q1=round(float(q1), 3), q3=round(float(q3), 3),
                    mean=round(float(np.mean(dp)), 3),
                    pct_loss_gt_1=round(float(100 * np.mean(dp > 1)), 1), pct_loss_gt_2=round(float(100 * np.mean(dp > 2)), 1),
                    pct_gain_gt_1=round(float(100 * np.mean(dp < -1)), 1),
                    n_right_censored_cell_or_biochem_excluded=int(len(d) - len(dp)))
    # bounds for censored: if cell is right-censored (true C >= x -> true pCell <= pCell_obs), delta >= pBiochem - pCell_obs
DELTA['barrier_map'] = {'mtb_inha': 'mycobacterial cell envelope', 'ecoli_dhfr': 'Gram-negative outer membrane',
                        'human_dhfr': 'human cell membrane (all paired cell-line assays)',
                        'human_dhfr_cancer': 'human cancer cell membrane (clean growth/cytotoxicity subset)',
                        'human_ido1': 'human cell membrane (on-target cellular kynurenine)'}

summary = dict(
    software=dict(xgboost=xgb.__version__),
    docking_counts={t: dict(n=int((dock.target == t).sum()), docked_both=int(((dock.target == t) & (dock.status_Rplus == 'ok') & (dock.status_Rminus == 'ok')).sum())) for t in TARGETS},
    ligand_preparation=dict(unique_structures=len(liglog), status_counts=pd.Series([l['status'] for l in liglog.values()]).value_counts().to_dict()),
    selected_receptors=json.load(open(f'{OUT}/selected_receptors.json')),
    invasion_definitions=dict(primary_phase2='>=1 ligand heavy atom < 2.0 A OR >=2 ligand heavy atoms < 2.5 A from any crystal cofactor heavy atom',
                              ge1_atom_lt2p0='>=1 ligand heavy atom < 2.0 A', ge1_atom_lt2p5='>=1 ligand heavy atom < 2.5 A'),
    H4_detector=H4, docking_ranking_vs_activity=RANK, H3_scaffold_benchmark=H3, delta_pActivity=DELTA,
)
json.dump(summary, open(f'{OUT}/phase3_summary.json', 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print('written summary')
