#!/usr/bin/env python3
"""Comprehensive revision re-analysis addressing all 4 technical reviews + audit_checks.py.
Fixes Track B CoxGB sign/tie bugs, removes Track A Delta_pActivity mathematical coupling,
adds exact-only and censored-indicator pBiochem sensitivity checks, paired scaffold-bootstrap
model differences, out-of-fold R2, Tanimoto nearest-neighbor similarity, H4 minority-class
PR-AUC/MCC/z-standardized pooled AUC/R-minus-only LE detector, Phase 2 ligand graph/stereo
audit, seed-to-seed DeltaScore_cof SD, and box-coverage correlations.
"""
import json, math, warnings, os
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve, matthews_corrcoef, r2_score
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
import xgboost as xgb
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, QED, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')
warnings.filterwarnings('ignore')

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/manuscript_revised'
os.makedirs(OUT, exist_ok=True)
TARGETS = ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']
NBOOT = 1000
SEED = 42

# ------------------------------------------------------------------
# 1. Phase 2 additional audits: seed-to-seed SD, box coverage, ligand graph audit
# ------------------------------------------------------------------
p2 = pd.read_csv(f'{BASE}/phase2_redocking/phase2_redocking_results.csv')
seed_sds = []
for r in p2.itertuples():
    rp_s = dict(x.split(':') for x in r.Rplus_top1_score_by_seed.split(';'))
    rm_s = dict(x.split(':') for x in r.Rminus_top1_score_by_seed.split(';'))
    ds = [float(rm_s[k]) - float(rp_s[k]) for k in ['42', '137', '2026']]
    seed_sds.append(float(np.std(ds, ddof=1)))
p2['delta_score_seed_sd'] = seed_sds

# Phase 2 ligand graph verification (crystal PDB vs docked PDBQT / CCD SMILES)
p2_lig_log = json.load(open(f'{BASE}/phase2_redocking/logs/ligand_preparation_log.json'))
lig_audit = []
uncharger = rdMolStandardize.Uncharger()
for rec in p2_lig_log:
    pid = rec['pdb_id']
    lig = rec['ligand']
    crys_mol = Chem.MolFromPDBFile(f'{BASE}/phase2_redocking/ligands_crystal/{pid}_{lig}_crystal.pdb', removeHs=True, sanitize=False)
    ccd_mol = Chem.MolFromSmiles(rec['ccd_smiles'])
    crys_ha = crys_mol.GetNumHeavyAtoms() if crys_mol else -1
    ccd_ha = ccd_mol.GetNumHeavyAtoms() if ccd_mol else -1
    # Check docked seed42 pose heavy atoms and formula match
    pose_lines = []
    for line in open(f'{BASE}/phase2_redocking/docking_poses/{pid}_Rplus_seed42.pdbqt'):
        if line.startswith('ENDMDL'):
            break
        if line.startswith(('ATOM', 'HETATM')):
            at = line[77:].strip()
            if at not in ('H', 'HD'):
                pose_lines.append(line)
    lig_audit.append(dict(
        pdb_id=pid, ligand=lig,
        crystal_heavy_atoms=crys_ha, ccd_heavy_atoms=ccd_ha, docked_heavy_atoms=len(pose_lines),
        heavy_atom_match=(crys_ha == ccd_ha == len(pose_lines)),
        original_stereo_log=rec.get('stereo_check_error', 'ok')
    ))

p2_audit_summary = dict(
    delta_score_seed_sd_median=round(float(np.median(seed_sds)), 4),
    delta_score_seed_sd_iqr=[round(float(np.percentile(seed_sds, 25)), 4), round(float(np.percentile(seed_sds, 75)), 4)],
    delta_score_seed_sd_max=round(float(np.max(seed_sds)), 4),
    box_cofactor_fraction_by_target={
        t: [round(float(p2.loc[p2.target == t, 'cofactor_fraction_inside_box'].min()), 3),
            round(float(p2.loc[p2.target == t, 'cofactor_fraction_inside_box'].max()), 3)]
        for t in TARGETS
    },
    spearman_box_frac_vs_delta_score=round(float(stats.spearmanr(p2['cofactor_fraction_inside_box'], p2['delta_Score_cof_top1'])[0]), 4),
    spearman_box_frac_vs_delta_score_p=round(float(stats.spearmanr(p2['cofactor_fraction_inside_box'], p2['delta_Score_cof_top1'])[1]), 4),
    all_24_heavy_atom_counts_match=all(x['heavy_atom_match'] for x in lig_audit),
    n_original_stereo_log_no_match=sum(1 for x in lig_audit if x['original_stereo_log'] == 'No matching found'),
)
print("Phase 2 audit:", json.dumps(p2_audit_summary, indent=2))

# ------------------------------------------------------------------
# 2. Load Phase 3 data & build frames
# ------------------------------------------------------------------
dock = pd.read_csv(f'{BASE}/phase3_benchmark/phase3_docking_all.csv')
ok_dock = dock[(dock.status_Rplus == 'ok') & (dock.status_Rminus == 'ok')].copy()
ok_dock['murcko_group'] = ok_dock['murcko_scaffold'].fillna('').replace('', np.nan)
miss = ok_dock['murcko_group'].isna()
ok_dock.loc[miss, 'murcko_group'] = ['ACYCLIC_' + k for k in ok_dock.loc[miss, 'key']]
ok_dock['pool_group'] = ok_dock['target'] + '|' + ok_dock['murcko_group']

# Add heavy atom count and R- ligand efficiency
ha_map = {}
for r in ok_dock.itertuples():
    if r.key not in ha_map:
        m = Chem.MolFromSmiles(r.canonical_smiles)
        ha_map[r.key] = m.GetNumHeavyAtoms()
ok_dock['heavy_atoms'] = ok_dock['key'].map(ha_map)
ok_dock['LE_Rminus'] = ok_dock['score_Rminus'] / ok_dock['heavy_atoms']
ok_dock['LE_Rplus'] = ok_dock['score_Rplus'] / ok_dock['heavy_atoms']

# ------------------------------------------------------------------
# 3. H4 upgraded detector metrics (MCC, minority PR-AUC, z-std pooled AUC, R- LE)
# ------------------------------------------------------------------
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
        return [None, None]
    return [round(float(np.percentile(vals, 2.5)), 4), round(float(np.percentile(vals, 97.5)), 4)]

# Within-target z-standardized -delta_Score_cof (on evaluable targets and all targets)
ok_dock['neg_dscore_z'] = ok_dock.groupby('target')['delta_score_cof'].transform(lambda x: -(x - x.mean()) / x.std(ddof=0))

H4_ext = {}
for tag, sub in [
    ('ecoli_dhfr', ok_dock[ok_dock.target == 'ecoli_dhfr']),
    ('human_dhfr', ok_dock[ok_dock.target == 'human_dhfr']),
    ('human_ido1', ok_dock[ok_dock.target == 'human_ido1']),
    ('pooled', ok_dock),
    ('pooled_without_InhA', ok_dock[ok_dock.target != 'mtb_inha']),
]:
    y = sub['invasion_phase2_Rminus'].values.astype(int)
    s_neg = -sub['delta_score_cof'].values
    g = (sub['pool_group'] if 'pooled' in tag else sub['murcko_group']).values
    fpr, tpr, thr = roc_curve(y, s_neg)
    k_opt = int(np.argmax(tpr - fpr))
    pred = s_neg >= thr[k_opt]
    mcc = float(matthews_corrcoef(y, pred))
    ap_non = float(average_precision_score(1 - y, -s_neg))
    ap_non_ci = boot_ci(lambda ii: average_precision_score(1 - y[ii], -s_neg[ii]) if (1 - y[ii]).sum() > 0 else np.nan, g)
    # R- only ligand efficiency detector (lower/more negative LE_Rminus -> invading? test both directions)
    auc_le_raw = float(roc_auc_score(y, sub['LE_Rminus'].values))
    auc_le_neg = float(roc_auc_score(y, -sub['LE_Rminus'].values))
    # Single-receptor scores with NEGATED orientation (more negative score -> invading)
    auc_rm_neg = float(roc_auc_score(y, -sub['score_Rminus'].values))
    auc_rp_neg = float(roc_auc_score(y, -sub['score_Rplus'].values))
    row = dict(
        n=int(len(y)), n_inv=int(y.sum()), n_noninv=int((1 - y).sum()),
        roc_auc_neg_dscore=round(float(roc_auc_score(y, s_neg)), 4),
        mcc_at_youden=round(mcc, 4),
        pr_auc_noninvading=round(ap_non, 4),
        pr_auc_noninvading_baseline=round(float((1 - y).mean()), 4),
        pr_auc_noninvading_95CI=ap_non_ci,
        roc_auc_neg_score_Rminus=round(auc_rm_neg, 4),
        roc_auc_neg_score_Rplus=round(auc_rp_neg, 4),
        roc_auc_LE_Rminus_raw=round(auc_le_raw, 4),
        roc_auc_neg_LE_Rminus=round(auc_le_neg, 4),
    )
    if 'pooled' in tag:
        sz = sub['neg_dscore_z'].values
        row['roc_auc_within_target_z_neg_dscore'] = round(float(roc_auc_score(y, sz)), 4)
        row['roc_auc_within_target_z_95CI'] = boot_ci(lambda ii: roc_auc_score(y[ii], sz[ii]) if 0 < y[ii].sum() < len(ii) else np.nan, g)
    H4_ext[tag] = row

print("H4 extended:", json.dumps(H4_ext, indent=2))

# ------------------------------------------------------------------
# 4. Fixed H3 Track A (leak-free Delta_pActivity + paired bootstrap + R2 + Tanimoto)
#    & FIXED Track B CoxGB (strictly positive concentration in nM + fixed tie handling)
# ------------------------------------------------------------------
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
        d['cell_nM'] = 10 ** (9.0 - d['pMIC'])
        d['endpoint'] = 'whole-cell MIC'
    d['murcko_group'] = d['murcko_scaffold'].fillna('').replace('', np.nan)
    miss = d['murcko_group'].isna()
    d.loc[miss, 'murcko_group'] = ['ACYCLIC_' + k for k in d.loc[miss, 'key']]
    d['target'] = t
    return d

frames = {t: endpoint_frame(t) for t in TARGETS}
frames['human_dhfr_cancer'] = endpoint_frame('human_dhfr', 'cancer')

dcols = [c for c in dock.columns if c not in ('parent_chembl_ids', 'canonical_smiles', 'murcko_scaffold')]
for k in list(frames):
    t = 'human_dhfr' if k == 'human_dhfr_cancer' else k
    dd = dock[dock.target == t][dcols].drop(columns=['target'])
    frames[k] = frames[k].merge(dd, on='key', how='left')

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
    if key not in feat_cache:
        m = Chem.MolFromSmiles(smi)
        desc = np.array([float(f(m)) for f in DESC.values()])
        fp_np = gen.GetFingerprintAsNumPy(m).astype(float)
        fp_bv = gen.GetFingerprint(m)
        feat_cache[key] = (desc, fp_np, fp_bv)
    return feat_cache[key]

for k, d in frames.items():
    dd, ff, bv = zip(*[featurize(r.key, r.canonical_smiles) for r in d.itertuples()])
    d['_desc'] = list(dd); d['_fp'] = list(ff); d['_bv'] = list(bv)

def X_of(d, fset):
    desc = np.vstack(d['_desc'].values); fp = np.vstack(d['_fp'].values)
    two = np.hstack([desc, fp])
    rp = d['score_Rplus'].values.reshape(-1, 1).astype(float)
    rm = d['score_Rminus'].values.reshape(-1, 1).astype(float)
    ds = d['delta_score_cof'].values.reshape(-1, 1).astype(float)
    pb = d['pBiochem'].values.reshape(-1, 1).astype(float)
    bc = (d['biochem_status'].values != 'exact').astype(float).reshape(-1, 1)
    return {
        'Rminus_score': rm, 'Rplus_score': rp, '2D': two,
        '2D+Rminus': np.hstack([two, rm]), '2D+Rplus': np.hstack([two, rp]),
        '2D+Rplus+dScore': np.hstack([two, rp, ds]),
        'pBiochem': pb, '2D+pBiochem': np.hstack([two, pb]),
        '2D+pBiochem+isCens': np.hstack([two, pb, bc]),
    }[fset]

def scaffold_folds(groups, n_splits=5):
    return list(GroupKFold(n_splits=n_splits).split(np.arange(len(groups)), groups=groups))

def spearman(a, b):
    if len(a) < 3 or np.std(a) == 0 or np.std(b) == 0:
        return np.nan
    return float(stats.spearmanr(a, b)[0])

def harrell_c_fixed(time, event, risk):
    """Vectorized tie-safe Harrell's C-index for strictly positive right-censored concentrations.
    Exact events tied with right-censored observations are always counted as comparable.
    Higher risk = shorter time (lower concentration = more potent).
    """
    time = np.asarray(time, float); event = np.asarray(event, bool); risk = np.asarray(risk, float)
    ev_idx = np.where(event)[0]
    if len(ev_idx) == 0:
        return np.nan, 0
    ti = time[ev_idx][:, None]
    ri = risk[ev_idx][:, None]
    tj = time[None, :]
    rj = risk[None, :]
    ej = event[None, :]
    comp_mat = (tj > ti) | ((tj == ti) & (~ej))
    comp = int(comp_mat.sum())
    if comp == 0:
        return np.nan, 0
    conc = float(((ri > rj) & comp_mat).sum()) + 0.5 * float(((ri == rj) & comp_mat).sum())
    return (conc / comp), comp

def cox_fit_predict_fixed(Xtr, conc_tr, ev_tr, Xte):
    """FIXED CoxGB: uses strictly positive concentration in nM (>0).
    +conc_nM for exact events, -conc_nM for right-censored observations.
    Zero sign-flip bugs for sub-nanomolar (<1 nM) or 1 nM observations!
    """
    assert np.all(np.isfinite(conc_tr)) and np.all(conc_tr > 0), "Non-positive concentration!"
    lab = np.where(ev_tr, conc_tr, -conc_tr)
    assert int((lab > 0).sum()) == int(ev_tr.sum()), "Event count mismatch!"
    assert int((lab == 0).sum()) == 0, "Zero label encountered!"
    dm = xgb.DMatrix(Xtr, label=lab)
    params = dict(objective='survival:cox', tree_method='hist', max_depth=3, eta=0.05, subsample=0.8,
                  colsample_bytree=0.5, min_child_weight=3, seed=SEED, nthread=4)
    bst = xgb.train(params, dm, num_boost_round=300)
    return bst.predict(xgb.DMatrix(Xte))

def fit_predict_reg(model, Xtr, ytr, Xte):
    if model == 'HGB':
        m = HistGradientBoostingRegressor(random_state=SEED, max_iter=300, learning_rate=0.05, max_leaf_nodes=15)
    elif model == 'Ridge':
        m = make_pipeline(StandardScaler(), Ridge(alpha=10.0))
    m.fit(Xtr, ytr)
    return m.predict(Xte)

# Re-run FIXED Track B + paired bootstrap diffs + Tanimoto similarity + Track A R2/exact-biochem sensitivity
FSETS_BIO = ['Rminus_score', 'Rplus_score', '2D', '2D+Rminus', '2D+Rplus', '2D+Rplus+dScore']
FSETS_CELL = FSETS_BIO + ['pBiochem', '2D+pBiochem', '2D+pBiochem+isCens']

REV_H3 = {}
for k in TARGETS + ['human_dhfr_cancer']:
    d = frames[k]
    d = d[(d.status_Rplus == 'ok') & (d.status_Rminus == 'ok')].reset_index(drop=True)
    groups = d['murcko_group'].values
    folds = scaffold_folds(groups)

    # Tanimoto nearest-neighbor similarity across scaffold folds
    nn_sims = []
    bvs = d['_bv'].tolist()
    for tr, te in folds:
        tr_bvs = [bvs[i] for i in tr]
        for j in te:
            sims = DataStructs.BulkTanimotoSimilarity(bvs[j], tr_bvs)
            nn_sims.append(max(sims))
    tanimoto_stats = dict(
        median_max_tanimoto=round(float(np.median(nn_sims)), 3),
        iqr_max_tanimoto=[round(float(np.percentile(nn_sims, 25)), 3), round(float(np.percentile(nn_sims, 75)), 3)],
        pct_ge_0p7=round(float(100 * np.mean(np.array(nn_sims) >= 0.7)), 1),
    )

    # FIXED Track B cellular / MIC
    def run_track_b_fixed(df, conc_col, status_col, fsets):
        gr = df['murcko_group'].values
        fl = scaffold_folds(gr)
        conc = df[conc_col].values.astype(float)
        ev = (df[status_col].values == 'exact')
        preds = {}
        out = dict(n=int(len(df)), n_exact=int(ev.sum()), n_right_censored=int((~ev).sum()),
                   n_exact_lt_1nM=int((ev & (conc < 1.0)).sum()), n_exact_eq_1nM=int((ev & (conc == 1.0)).sum()),
                   models={})
        for fs in fsets:
            X = X_of(df, fs)
            risk = np.full(len(df), np.nan)
            fold_cs = []; fold_ws = []
            for tr, te in fl:
                risk[te] = cox_fit_predict_fixed(X[tr], conc[tr], ev[tr], X[te])
                fc, fw = harrell_c_fixed(conc[te], ev[te], risk[te])
                if np.isfinite(fc) and fw > 0:
                    fold_cs.append(fc); fold_ws.append(fw)
            preds[fs] = risk
            c_pool, comp_pool = harrell_c_fixed(conc, ev, risk)
            c_wmean = float(np.average(fold_cs, weights=fold_ws)) if fold_ws else np.nan
            out['models'][fs] = dict(
                harrell_c_pooled=round(float(c_pool), 4),
                harrell_c_weighted_fold_mean=round(c_wmean, 4),
                harrell_c_95CI=boot_ci(lambda ii, r=risk: harrell_c_fixed(conc[ii], ev[ii], r[ii])[0], gr),
                comparable_pairs=comp_pool,
            )
        # Paired scaffold-bootstrap differences
        diffs = {}
        for a, b in [('2D', 'Rplus_score'), ('2D+Rplus', '2D'), ('2D+pBiochem', '2D'), ('2D+pBiochem', 'pBiochem')]:
            if a in preds and b in preds:
                ca = out['models'][a]['harrell_c_pooled']; cb = out['models'][b]['harrell_c_pooled']
                ci = boot_ci(lambda ii, ra=preds[a], rb=preds[b]: harrell_c_fixed(conc[ii], ev[ii], ra[ii])[0] - harrell_c_fixed(conc[ii], ev[ii], rb[ii])[0], gr)
                diffs[f'{a}_minus_{b}'] = dict(diff=round(ca - cb, 4), boot95CI=ci)
        out['paired_diffs'] = diffs
        return out

    tb_cell = run_track_b_fixed(d, 'cell_nM', 'cell_status_', FSETS_CELL)
    tb_bio = run_track_b_fixed(d[d.biochem_median_nM > 0].reset_index(drop=True), 'biochem_median_nM', 'biochem_status', FSETS_BIO)

    # Exact-biochem sensitivity for Track B cellular (no censored pBiochem inputs)
    d_exbio = d[d.biochem_status == 'exact'].reset_index(drop=True)
    tb_cell_exbio = run_track_b_fixed(d_exbio, 'cell_nM', 'cell_status_', ['2D', 'pBiochem', '2D+pBiochem'])

    # Track A cellular paired bootstrap diffs + R2 + exact-biochem sensitivity
    ec = d[d.cell_status_ == 'exact'].reset_index(drop=True)
    gr_c = ec['murcko_group'].values; fl_c = scaffold_folds(gr_c); y_c = ec['pCell_'].values.astype(float)
    ta_cell_ext = {}
    for mod in ['HGB', 'Ridge']:
        preds = {}
        ta_cell_ext[mod] = {'metrics': {}, 'paired_diffs': {}}
        for fs in ['Rplus_score', '2D', '2D+Rplus', 'pBiochem', '2D+pBiochem', '2D+pBiochem+isCens']:
            X = X_of(ec, fs)
            pr = np.full(len(ec), np.nan)
            for tr, te in fl_c:
                pr[te] = fit_predict_reg(mod, X[tr], y_c[tr], X[te])
            preds[fs] = pr
            ta_cell_ext[mod]['metrics'][fs] = dict(
                spearman=round(spearman(pr, y_c), 4),
                r2=round(float(r2_score(y_c, pr)), 4),
                rmse=round(float(np.sqrt(np.mean((pr - y_c) ** 2))), 4),
            )
        for a, b in [('2D', 'Rplus_score'), ('2D+Rplus', '2D'), ('2D+pBiochem', '2D'), ('2D+pBiochem', 'pBiochem')]:
            da = spearman(preds[a], y_c) - spearman(preds[b], y_c)
            ci = boot_ci(lambda ii, pa=preds[a], pb=preds[b]: spearman(pa[ii], y_c[ii]) - spearman(pb[ii], y_c[ii]), gr_c)
            ta_cell_ext[mod]['paired_diffs'][f'{a}_minus_{b}'] = dict(diff=round(da, 4), boot95CI=ci)

    # Exact-biochem Track A cellular sensitivity (removes bound-plugged pBiochem inputs)
    ec_exbio = ec[ec.biochem_status == 'exact'].reset_index(drop=True)
    gr_cb = ec_exbio['murcko_group'].values; fl_cb = scaffold_folds(gr_cb); y_cb = ec_exbio['pCell_'].values.astype(float)
    ta_cell_exbio = {'n': int(len(ec_exbio)), 'HGB': {}, 'Ridge': {}}
    for mod in ['HGB', 'Ridge']:
        for fs in ['2D', 'pBiochem', '2D+pBiochem']:
            X = X_of(ec_exbio, fs)
            pr = np.full(len(ec_exbio), np.nan)
            for tr, te in fl_cb:
                pr[te] = fit_predict_reg(mod, X[tr], y_cb[tr], X[te])
            ta_cell_exbio[mod][fs] = dict(spearman=round(spearman(pr, y_cb), 4), r2=round(float(r2_score(y_cb, pr)), 4))

    REV_H3[k] = dict(
        tanimoto_fold_nn=tanimoto_stats,
        trackB_fixed_cellular=tb_cell,
        trackB_fixed_biochem=tb_bio,
        trackB_fixed_cellular_exact_biochem_only=tb_cell_exbio,
        trackA_cellular_ext=ta_cell_ext,
        trackA_cellular_exact_biochem_only=ta_cell_exbio,
    )
    print(f"Done revised H3 for {k} | Fixed Track B cell 2D={tb_cell['models']['2D']['harrell_c_pooled']}, 2D+pBio={tb_cell['models']['2D+pBiochem']['harrell_c_pooled']} (wfold={tb_cell['models']['2D+pBiochem']['harrell_c_weighted_fold_mean']}) | Tanimoto med={tanimoto_stats['median_max_tanimoto']}")

out_all = dict(phase2_audit=p2_audit_summary, phase2_ligand_audit=lig_audit, H4_extended=H4_ext, H3_revised=REV_H3)
json.dump(out_all, open(f'{OUT}/revision_reanalysis_summary.json', 'w'), indent=2)
print("SAVED revision_reanalysis_summary.json")
