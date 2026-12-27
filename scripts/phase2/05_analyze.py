#!/usr/bin/env python
"""Phase 2 analysis: symmetry-aware in-place RMSD (RDKit CalcRMS), cofactor-cavity
invasion, score shifts, statistics and figure.

Sign convention follows STUDY_DESIGN.md section 4 (H4):
    delta_Score_cof = Score(R-) - Score(R+)
A negative delta_Score_cof means R- gives the more negative (apparently more
favourable) score.
"""
import csv, json, os, math, collections
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.warning')
from meeko import PDBQTMolecule, RDKitMolCreate
from scipy import stats

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase2_redocking'
PRIMARY_SEED = 42
SEEDS = [42, 137, 2026]
rows = list(csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')))
boxes = {b['pdb_id']: b for b in json.load(open(f'{OUT}/boxes/box_definitions.json'))}
liglog = {d['pdb_id']: d for d in json.load(open(f'{OUT}/logs/ligand_preparation_log.json'))}

def crystal_mol(p, lig):
    xtal = Chem.MolFromPDBFile(f'{OUT}/ligands_crystal/{p}_{lig}_crystal.pdb', removeHs=True, proximityBonding=True)
    tmpl = Chem.MolFromSmiles(liglog[p]['ccd_smiles'])
    return AllChem.AssignBondOrdersFromTemplate(tmpl, xtal)

def cofactor_heavy(p, cof):
    xyz, names, els = [], [], []
    for l in open(f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt'):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20].strip() == cof and l[77:79].strip() not in ('HD', 'H'):
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            names.append(l[12:16].strip()); els.append(l[77:79].strip())
    return np.array(xyz), names, els

def parse_poses(path):
    pm = PDBQTMolecule.from_file(path, skip_typing=True)
    mols = RDKitMolCreate.from_pdbqt_mol(pm)
    m = Chem.RemoveHs(mols[0])
    # neutralize protonation-state differences (e.g. 9ESC A1H6R ring [NH2+]) so the
    # graph matches the crystal reference; heavy-atom coordinates are unchanged
    m = rdMolStandardize.Uncharger().uncharge(m)
    m = Chem.RemoveHs(m)
    scores = []
    for l in open(path):
        if l.startswith('REMARK VINA RESULT'):
            scores.append(float(l.split()[3]))
    return m, scores

def heavy_coords(m, cid):
    conf = m.GetConformer(cid)
    idx = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    return np.array([list(conf.GetAtomPosition(i)) for i in idx]), idx

pose_rows = []
struct_rows = []
for r in rows:
    t, p, lig, cof = r['target'], r['pdb_id'], r['inhibitor_ccd'], r['cofactor_ccd']
    xb = crystal_mol(p, lig)
    cof_xyz, cof_names, cof_types = cofactor_heavy(p, cof)
    fe_xyz = None
    if cof == 'HEM':
        fe_xyz = cof_xyz[[i for i, e in enumerate(cof_types) if e == 'Fe']][0]
    xconf = xb.GetConformer()
    x_xyz = np.array([list(xconf.GetAtomPosition(i)) for i in range(xb.GetNumAtoms()) if xb.GetAtomWithIdx(i).GetAtomicNum() > 1])
    xtal_min_cof = float(np.min(np.linalg.norm(x_xyz[:, None, :] - cof_xyz[None, :, :], axis=2)))
    xtal_fe = float(np.min(np.linalg.norm(x_xyz - fe_xyz, axis=1))) if fe_xyz is not None else None
    for seed in SEEDS:
        for cond in ['Rplus', 'Rminus']:
            path = f'{OUT}/docking_poses/{p}_{cond}_seed{seed}.pdbqt'
            if not os.path.exists(path):
                continue
            m, scores = parse_poses(path)
            n = m.GetNumConformers()
            assert n == len(scores), (p, cond, seed, n, len(scores))
            for i in range(n):
                rmsd = float(rdMolAlign.CalcRMS(m, xb, prbId=i))
                xyz, idx = heavy_coords(m, i)
                D = np.linalg.norm(xyz[:, None, :] - cof_xyz[None, :, :], axis=2)
                per_lig_min = D.min(axis=1)
                n_lt2 = int((per_lig_min < 2.0).sum())
                n_lt25 = int((per_lig_min < 2.5).sum())
                inv = bool(n_lt2 >= 1 or n_lt25 >= 2)
                rec = dict(target=t, pdb_id=p, ligand=lig, cofactor=cof, condition=cond, seed=seed,
                           pose_rank=i + 1, score=scores[i], rmsd_sym=round(rmsd, 3),
                           min_dist_to_cofactor=round(float(per_lig_min.min()), 3),
                           n_lig_heavy_within_2p0=n_lt2, n_lig_heavy_within_2p5=n_lt25,
                           invasion=inv, n_lig_heavy=len(idx))
                if fe_xyz is not None:
                    dfe = np.linalg.norm(xyz - fe_xyz, axis=1)
                    rec['min_dist_to_Fe'] = round(float(dfe.min()), 3)
                    # nearest ligand atom element to Fe
                    j = int(np.argmin(dfe))
                    rec['nearest_atom_to_Fe'] = m.GetAtomWithIdx(idx[j]).GetSymbol()
                    # nearest N to Fe
                    nidx = [k for k, a in enumerate(idx) if m.GetAtomWithIdx(a).GetSymbol() == 'N']
                    rec['min_N_dist_to_Fe'] = round(float(dfe[nidx].min()), 3) if nidx else None
                pose_rows.append(rec)
    # structure-level summary
    sr = dict(target=t, pdb_id=p, resolution_A=float(r['resolution_A']), cofactor=cof, ligand=lig,
              ligand_heavy_atoms=int(r['inhibitor_heavy_atoms']),
              crystal_min_lig_cofactor_dist=round(xtal_min_cof, 3))
    if xtal_fe is not None:
        sr['crystal_min_lig_Fe_dist'] = round(xtal_fe, 3)
        dfe = np.linalg.norm(x_xyz - fe_xyz, axis=1)
        nidx = [k for k in range(len(x_xyz)) if xb.GetAtomWithIdx([i for i in range(xb.GetNumAtoms()) if xb.GetAtomWithIdx(i).GetAtomicNum() > 1][k]).GetSymbol() == 'N']
        sr['crystal_min_ligN_Fe_dist'] = round(float(dfe[nidx].min()), 3) if nidx else None
    b = boxes[p]
    sr['box_center'] = ' '.join(f'{x:.3f}' for x in b['center'])
    sr['box_size'] = ' '.join(f'{x:.3f}' for x in b['size'])
    sr['cofactor_fraction_inside_box'] = b['cofactor_fraction_inside_box']
    struct_rows.append(sr)

# ---------- aggregate per structure ----------
def sel(p, cond, seed=None):
    return [x for x in pose_rows if x['pdb_id'] == p and x['condition'] == cond and (seed is None or x['seed'] == seed)]

for sr in struct_rows:
    p = sr['pdb_id']
    for cond, tag in [('Rplus', 'Rplus'), ('Rminus', 'Rminus')]:
        ps = sorted(sel(p, cond, PRIMARY_SEED), key=lambda x: x['pose_rank'])
        if not ps:
            continue
        top1 = ps[0]
        best = min(ps, key=lambda x: x['rmsd_sym'])
        sr[f'{tag}_top1_score'] = top1['score']
        sr[f'{tag}_top1_rmsd'] = top1['rmsd_sym']
        sr[f'{tag}_top1_success_2A'] = top1['rmsd_sym'] <= 2.0
        sr[f'{tag}_best_top9_rmsd'] = best['rmsd_sym']
        sr[f'{tag}_best_top9_rank'] = best['pose_rank']
        sr[f'{tag}_best_top9_success_2A'] = best['rmsd_sym'] <= 2.0
        sr[f'{tag}_n_poses'] = len(ps)
        sr[f'{tag}_top1_min_dist_to_cofactor'] = top1['min_dist_to_cofactor']
        sr[f'{tag}_top1_n_within_2p0'] = top1['n_lig_heavy_within_2p0']
        sr[f'{tag}_top1_n_within_2p5'] = top1['n_lig_heavy_within_2p5']
        sr[f'{tag}_top1_invasion'] = top1['invasion']
        sr[f'{tag}_any_top9_invasion'] = any(x['invasion'] for x in ps)
        sr[f'{tag}_frac_top9_invasion'] = round(sum(x['invasion'] for x in ps) / len(ps), 3)
        if 'min_dist_to_Fe' in top1:
            sr[f'{tag}_top1_min_dist_to_Fe'] = top1['min_dist_to_Fe']
            sr[f'{tag}_top1_min_N_dist_to_Fe'] = top1['min_N_dist_to_Fe']
        # seed stability
        t1 = [sorted(sel(p, cond, s), key=lambda x: x['pose_rank'])[0] for s in SEEDS if sel(p, cond, s)]
        sr[f'{tag}_seeds_available'] = len(t1)
        sr[f'{tag}_top1_rmsd_by_seed'] = ';'.join(f"{x['seed']}:{x['rmsd_sym']}" for x in t1)
        sr[f'{tag}_top1_score_by_seed'] = ';'.join(f"{x['seed']}:{x['score']}" for x in t1)
        sr[f'{tag}_top1_rmsd_seed_median'] = round(float(np.median([x['rmsd_sym'] for x in t1])), 3)
        sr[f'{tag}_top1_score_seed_median'] = round(float(np.median([x['score'] for x in t1])), 3)
        sr[f'{tag}_top1_success_fraction_over_seeds'] = round(sum(x['rmsd_sym'] <= 2.0 for x in t1) / len(t1), 3)
        sr[f'{tag}_top1_invasion_fraction_over_seeds'] = round(sum(x['invasion'] for x in t1) / len(t1), 3)
    if 'Rplus_top1_score' in sr and 'Rminus_top1_score' in sr:
        sr['delta_Score_cof_top1'] = round(sr['Rminus_top1_score'] - sr['Rplus_top1_score'], 3)
        sr['delta_Score_cof_top1_seedmedian'] = round(sr['Rminus_top1_score_seed_median'] - sr['Rplus_top1_score_seed_median'], 3)
        sr['delta_RMSD_top1_Rminus_minus_Rplus'] = round(sr['Rminus_top1_rmsd'] - sr['Rplus_top1_rmsd'], 3)

# ---------- statistics ----------
rng = np.random.default_rng(42)
def boot_ci_median(x, n=10000):
    x = np.asarray(x, float)
    if len(x) == 0:
        return [None, None]
    meds = [np.median(rng.choice(x, len(x), replace=True)) for _ in range(n)]
    return [round(float(np.percentile(meds, 2.5)), 3), round(float(np.percentile(meds, 97.5)), 3)]

def boot_ci_prop(flags, n=10000):
    x = np.asarray(flags, float)
    props = [np.mean(rng.choice(x, len(x), replace=True)) for _ in range(n)]
    return [round(float(np.percentile(props, 2.5)), 3), round(float(np.percentile(props, 97.5)), 3)]

def wilcoxon_safe(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = a - b
    if np.all(d == 0):
        return dict(statistic=None, p_value=1.0, note='all paired differences are zero')
    try:
        res = stats.wilcoxon(a, b, zero_method='wilcox', alternative='two-sided', method='exact' if len(a) <= 25 else 'auto')
        return dict(statistic=float(res.statistic), p_value=float(res.pvalue))
    except Exception as e:
        return dict(statistic=None, p_value=None, note=str(e))

def mcnemar_exact(plus_succ, minus_succ):
    # b = R+ success & R- failure; c = R+ failure & R- success
    b = sum(1 for x, y in zip(plus_succ, minus_succ) if x and not y)
    c = sum(1 for x, y in zip(plus_succ, minus_succ) if (not x) and y)
    n = b + c
    if n == 0:
        p = 1.0
    else:
        p = float(stats.binomtest(b, n, 0.5, alternative='two-sided').pvalue)
    return dict(Rplus_success_Rminus_fail=b, Rplus_fail_Rminus_success=c, p_value=p)

def summarize(group, label):
    g = [s for s in group if 'Rplus_top1_rmsd' in s and 'Rminus_top1_rmsd' in s]
    rp = [s['Rplus_top1_rmsd'] for s in g]
    rm = [s['Rminus_top1_rmsd'] for s in g]
    rpb = [s['Rplus_best_top9_rmsd'] for s in g]
    rmb = [s['Rminus_best_top9_rmsd'] for s in g]
    sps = [s['Rplus_top1_success_2A'] for s in g]
    sms = [s['Rminus_top1_success_2A'] for s in g]
    spb = [s['Rplus_best_top9_success_2A'] for s in g]
    smb = [s['Rminus_best_top9_success_2A'] for s in g]
    inv_p = [s['Rplus_top1_invasion'] for s in g]
    inv_m = [s['Rminus_top1_invasion'] for s in g]
    ds = [s['delta_Score_cof_top1'] for s in g]
    def iqr(x):
        return [round(float(np.percentile(x, 25)), 3), round(float(np.percentile(x, 75)), 3)]
    out = dict(
        group=label, n=len(g),
        Rplus_top1_rmsd_median=round(float(np.median(rp)), 3), Rplus_top1_rmsd_IQR=iqr(rp),
        Rminus_top1_rmsd_median=round(float(np.median(rm)), 3), Rminus_top1_rmsd_IQR=iqr(rm),
        Rplus_top1_rmsd_median_boot95CI=boot_ci_median(rp), Rminus_top1_rmsd_median_boot95CI=boot_ci_median(rm),
        paired_diff_top1_rmsd_Rminus_minus_Rplus_median=round(float(np.median(np.array(rm) - np.array(rp))), 3),
        paired_diff_top1_rmsd_median_boot95CI=boot_ci_median(np.array(rm) - np.array(rp)),
        wilcoxon_top1_rmsd=wilcoxon_safe(rp, rm),
        Rplus_best_top9_rmsd_median=round(float(np.median(rpb)), 3), Rminus_best_top9_rmsd_median=round(float(np.median(rmb)), 3),
        wilcoxon_best_top9_rmsd=wilcoxon_safe(rpb, rmb),
        Rplus_top1_success_count=int(sum(sps)), Rminus_top1_success_count=int(sum(sms)),
        Rplus_top1_success_rate=round(float(np.mean(sps)), 3), Rminus_top1_success_rate=round(float(np.mean(sms)), 3),
        Rplus_top1_success_rate_boot95CI=boot_ci_prop(sps), Rminus_top1_success_rate_boot95CI=boot_ci_prop(sms),
        mcnemar_top1_success=mcnemar_exact(sps, sms),
        Rplus_best_top9_success_count=int(sum(spb)), Rminus_best_top9_success_count=int(sum(smb)),
        Rplus_best_top9_success_rate=round(float(np.mean(spb)), 3), Rminus_best_top9_success_rate=round(float(np.mean(smb)), 3),
        mcnemar_best_top9_success=mcnemar_exact(spb, smb),
        Rplus_top1_invasion_count=int(sum(inv_p)), Rminus_top1_invasion_count=int(sum(inv_m)),
        Rplus_top1_invasion_rate=round(float(np.mean(inv_p)), 3), Rminus_top1_invasion_rate=round(float(np.mean(inv_m)), 3),
        Rminus_top1_invasion_rate_boot95CI=boot_ci_prop(inv_m),
        mcnemar_top1_invasion=mcnemar_exact(inv_m, inv_p),
        Rplus_any_top9_invasion_rate=round(float(np.mean([s['Rplus_any_top9_invasion'] for s in g])), 3),
        Rminus_any_top9_invasion_rate=round(float(np.mean([s['Rminus_any_top9_invasion'] for s in g])), 3),
        Rplus_top1_score_median=round(float(np.median([s['Rplus_top1_score'] for s in g])), 3),
        Rminus_top1_score_median=round(float(np.median([s['Rminus_top1_score'] for s in g])), 3),
        delta_Score_cof_median=round(float(np.median(ds)), 3), delta_Score_cof_IQR=iqr(ds),
        delta_Score_cof_median_boot95CI=boot_ci_median(ds),
        wilcoxon_scores_Rplus_vs_Rminus=wilcoxon_safe([s['Rplus_top1_score'] for s in g], [s['Rminus_top1_score'] for s in g]),
    )
    # seed-median sensitivity
    if all('Rplus_top1_rmsd_seed_median' in s for s in g):
        rp_s = [s['Rplus_top1_rmsd_seed_median'] for s in g]
        rm_s = [s['Rminus_top1_rmsd_seed_median'] for s in g]
        out['seed_sensitivity'] = dict(
            seeds=SEEDS,
            Rplus_top1_rmsd_seedmedian_median=round(float(np.median(rp_s)), 3),
            Rminus_top1_rmsd_seedmedian_median=round(float(np.median(rm_s)), 3),
            wilcoxon_top1_rmsd_seedmedian=wilcoxon_safe(rp_s, rm_s),
            delta_Score_cof_seedmedian_median=round(float(np.median([s['delta_Score_cof_top1_seedmedian'] for s in g])), 3),
            Rplus_top1_success_fraction_mean_over_seeds=round(float(np.mean([s['Rplus_top1_success_fraction_over_seeds'] for s in g])), 3),
            Rminus_top1_success_fraction_mean_over_seeds=round(float(np.mean([s['Rminus_top1_success_fraction_over_seeds'] for s in g])), 3),
            Rminus_top1_invasion_fraction_mean_over_seeds=round(float(np.mean([s['Rminus_top1_invasion_fraction_over_seeds'] for s in g])), 3),
            Rplus_top1_invasion_fraction_mean_over_seeds=round(float(np.mean([s['Rplus_top1_invasion_fraction_over_seeds'] for s in g])), 3),
        )
    return out

targets = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr', 'human_ido1']
summary = dict(
    sign_convention='delta_Score_cof = Score(R-) - Score(R+) as defined in STUDY_DESIGN.md (H4); negative values mean R- scores more negative than R+',
    primary_seed=PRIMARY_SEED,
    rmsd_method='RDKit rdMolAlign.CalcRMS (symmetry-aware, in place, no superposition), heavy atoms only',
    success_threshold_A=2.0,
    invasion_definition='pose invades cofactor cavity if >=1 ligand heavy atom < 2.0 A OR >=2 ligand heavy atoms < 2.5 A from any crystal cofactor heavy atom',
    pooled=summarize(struct_rows, 'pooled_n24'),
    per_target={t: summarize([s for s in struct_rows if s['target'] == t], t) for t in targets},
)
# BH across targets for Wilcoxon top1 RMSD
pvals = [summary['per_target'][t]['wilcoxon_top1_rmsd']['p_value'] for t in targets]
order = np.argsort(pvals)
m = len(pvals)
adj = [None] * m
prev = 1.0
for rank, idx in enumerate(reversed(order)):
    i = m - rank
    val = min(prev, pvals[idx] * m / i)
    adj[idx] = float(val)
    prev = val
summary['per_target_wilcoxon_top1_rmsd_BH_adjusted'] = {t: round(a, 5) for t, a in zip(targets, adj)}

# IDO1 H2
ido = [s for s in struct_rows if s['target'] == 'human_ido1']
fe_coord = [s for s in ido if s['pdb_id'] != '5WHR']
ctrl = [s for s in ido if s['pdb_id'] == '5WHR'][0]
def ido_entry(s):
    keys = ['pdb_id', 'ligand', 'crystal_min_lig_Fe_dist', 'crystal_min_ligN_Fe_dist', 'Rplus_top1_rmsd', 'Rminus_top1_rmsd',
            'Rplus_best_top9_rmsd', 'Rminus_best_top9_rmsd', 'Rplus_top1_invasion', 'Rminus_top1_invasion',
            'Rplus_top1_score', 'Rminus_top1_score', 'delta_Score_cof_top1', 'Rplus_top1_min_dist_to_Fe', 'Rminus_top1_min_dist_to_Fe',
            'Rplus_top1_min_N_dist_to_Fe', 'Rminus_top1_min_N_dist_to_Fe', 'Rplus_top1_rmsd_by_seed', 'Rminus_top1_rmsd_by_seed']
    return {k: s.get(k) for k in keys}
summary['H2_IDO1'] = dict(
    fe_coordinating=[ido_entry(s) for s in fe_coord],
    non_coordinating_control_5WHR=ido_entry(ctrl),
    fe_coordinating_group=dict(
        n=len(fe_coord),
        Rplus_top1_rmsd_median=round(float(np.median([s['Rplus_top1_rmsd'] for s in fe_coord])), 3),
        Rminus_top1_rmsd_median=round(float(np.median([s['Rminus_top1_rmsd'] for s in fe_coord])), 3),
        Rplus_top1_success=int(sum(s['Rplus_top1_success_2A'] for s in fe_coord)),
        Rminus_top1_success=int(sum(s['Rminus_top1_success_2A'] for s in fe_coord)),
        Rminus_top1_invasion=int(sum(s['Rminus_top1_invasion'] for s in fe_coord)),
        Rplus_top1_invasion=int(sum(s['Rplus_top1_invasion'] for s in fe_coord)),
        delta_Score_cof_median=round(float(np.median([s['delta_Score_cof_top1'] for s in fe_coord])), 3),
        delta_Score_cof_range=[min(s['delta_Score_cof_top1'] for s in fe_coord), max(s['delta_Score_cof_top1'] for s in fe_coord)],
    ),
)

# write outputs
os.makedirs(OUT, exist_ok=True)
fields = []
for s in struct_rows:
    for k in s:
        if k not in fields:
            fields.append(k)
with open(f'{OUT}/phase2_redocking_results.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for s in struct_rows:
        w.writerow(s)
pf = []
for s in pose_rows:
    for k in s:
        if k not in pf:
            pf.append(k)
with open(f'{OUT}/phase2_all_poses_metrics.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=pf)
    w.writeheader()
    for s in pose_rows:
        w.writerow(s)
json.dump(summary, open(f'{OUT}/phase2_summary.json', 'w'), indent=2, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print(json.dumps(summary, indent=1, default=str))
