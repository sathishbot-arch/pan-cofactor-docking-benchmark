#!/usr/bin/env python
"""Phase 2b analysis: R+ vs R+_swap vs R- for the 18 nicotinamide structures.
Same metrics as Phase 2 (symmetry-aware in-place RMSD via RDKit CalcRMS; cavity
invasion = >=1 ligand heavy atom < 2.0 A or >=2 ligand heavy atoms < 2.5 A from any
crystal cofactor heavy atom of the Phase 2 R+ receptor).
R+ and R- poses are the Phase 2 outputs; R+_swap poses are the Phase 2b outputs.
Sign conventions (STUDY_DESIGN.md):
    delta_Score_redox = Score(R+_swap) - Score(R+)
    delta_Score_cof   = Score(R-) - Score(R+)
"""
import csv, json, os
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.warning')
from meeko import PDBQTMolecule, RDKitMolCreate
from scipy import stats

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase2b_redox_swap'
PRIMARY_SEED = 42
SEEDS = [42, 137, 2026]
CONDS = ['Rplus', 'Rplus_swap', 'Rminus']
prep = {d['pdb_id']: d for d in json.load(open(f'{OUT}/logs/redox_swap_receptor_preparation_log.json'))}
mapdiff = {d['pdb_id']: d for d in json.load(open(f'{OUT}/logs/vina_map_diff_check.json'))}
expl = {d['pdb_id']: d for d in json.load(open(f'{OUT}/logs/explicit_C4N_H_map_check.json'))}
rows = [r for r in csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')) if r['pdb_id'] in prep]
liglog = {d['pdb_id']: d for d in json.load(open(f'{P2}/logs/ligand_preparation_log.json'))}
phase2 = {r['pdb_id']: r for r in csv.DictReader(open(f'{P2}/phase2_redocking_results.csv'))}

def crystal_mol(p, lig):
    xtal = Chem.MolFromPDBFile(f'{P2}/ligands_crystal/{p}_{lig}_crystal.pdb', removeHs=True, proximityBonding=True)
    tmpl = Chem.MolFromSmiles(liglog[p]['ccd_smiles'])
    return AllChem.AssignBondOrdersFromTemplate(tmpl, xtal)

def cofactor_heavy(p, cof):
    xyz = []
    for l in open(f'{P2}/receptors_pdbqt/{p}_Rplus.pdbqt'):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20].strip() == cof and l[77:79].strip() not in ('HD', 'H'):
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

def parse_poses(path):
    pm = PDBQTMolecule.from_file(path, skip_typing=True)
    mols = RDKitMolCreate.from_pdbqt_mol(pm)
    m = Chem.RemoveHs(mols[0])
    m = rdMolStandardize.Uncharger().uncharge(m)
    m = Chem.RemoveHs(m)
    scores = [float(l.split()[3]) for l in open(path) if l.startswith('REMARK VINA RESULT')]
    return m, scores

def heavy_coords(m, cid):
    conf = m.GetConformer()
    idx = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    return np.array([list(conf.GetAtomPosition(i)) for i in idx])

def pose_file(p, cond, seed):
    if cond == 'Rplus_swap':
        return f'{OUT}/docking_poses/{p}_Rplus_swap_seed{seed}.pdbqt'
    return f'{P2}/docking_poses/{p}_{cond}_seed{seed}.pdbqt'

pose_rows = []
struct_rows = []
order = {'mtb_inha': 0, 'human_dhfr': 1, 'ecoli_dhfr': 2}
rows.sort(key=lambda r: order[r['target']])
for r in rows:
    t, p, lig, cof = r['target'], r['pdb_id'], r['inhibitor_ccd'], r['cofactor_ccd']
    xb = crystal_mol(p, lig)
    cof_xyz = cofactor_heavy(p, cof)
    for seed in SEEDS:
        for cond in CONDS:
            path = pose_file(p, cond, seed)
            if not os.path.exists(path):
                continue
            m, scores = parse_poses(path)
            n = m.GetNumConformers()
            assert n == len(scores), (p, cond, seed, n, len(scores))
            for i in range(n):
                rmsd = float(rdMolAlign.CalcRMS(m, xb, prbId=i))
                xyz = heavy_coords(m, i)
                D = np.linalg.norm(xyz[:, None, :] - cof_xyz[None, :, :], axis=2)
                per = D.min(axis=1)
                n2 = int((per < 2.0).sum()); n25 = int((per < 2.5).sum())
                pose_rows.append(dict(target=t, pdb_id=p, ligand=lig, cofactor=cof, condition=cond, seed=seed,
                                      pose_rank=i + 1, score=scores[i], rmsd_sym=round(rmsd, 3),
                                      min_dist_to_cofactor=round(float(per.min()), 3),
                                      n_lig_heavy_within_2p0=n2, n_lig_heavy_within_2p5=n25,
                                      invasion=bool(n2 >= 1 or n25 >= 2)))
    d = prep[p]
    struct_rows.append(dict(target=t, pdb_id=p, resolution_A=float(r['resolution_A']), ligand=lig,
                            cofactor_Rplus=cof, cofactor_Rplus_redox=d['cofactor_Rplus_redox'],
                            cofactor_Rplus_swap=d['cofactor_Rplus_swap'], cofactor_Rplus_swap_redox=d['cofactor_Rplus_swap_redox']))

def sel(p, cond, seed=None):
    return [x for x in pose_rows if x['pdb_id'] == p and x['condition'] == cond and (seed is None or x['seed'] == seed)]

for sr in struct_rows:
    p = sr['pdb_id']
    for cond in CONDS:
        ps = sorted(sel(p, cond, PRIMARY_SEED), key=lambda x: x['pose_rank'])
        if not ps:
            continue
        top1 = ps[0]
        best = min(ps, key=lambda x: x['rmsd_sym'])
        sr[f'{cond}_top1_score'] = top1['score']
        sr[f'{cond}_top1_rmsd'] = top1['rmsd_sym']
        sr[f'{cond}_top1_success_2A'] = top1['rmsd_sym'] <= 2.0
        sr[f'{cond}_best_top9_rmsd'] = best['rmsd_sym']
        sr[f'{cond}_best_top9_rank'] = best['pose_rank']
        sr[f'{cond}_best_top9_success_2A'] = best['rmsd_sym'] <= 2.0
        sr[f'{cond}_n_poses'] = len(ps)
        sr[f'{cond}_top1_min_dist_to_cofactor'] = top1['min_dist_to_cofactor']
        sr[f'{cond}_top1_invasion'] = top1['invasion']
        sr[f'{cond}_n_top9_invasion'] = int(sum(x['invasion'] for x in ps))
        t1 = [sorted(sel(p, cond, s), key=lambda x: x['pose_rank'])[0] for s in SEEDS if sel(p, cond, s)]
        sr[f'{cond}_seeds_available'] = len(t1)
        sr[f'{cond}_top1_rmsd_by_seed'] = ';'.join(f"{x['seed']}:{x['rmsd_sym']}" for x in t1)
        sr[f'{cond}_top1_score_by_seed'] = ';'.join(f"{x['seed']}:{x['score']}" for x in t1)
        sr[f'{cond}_top1_rmsd_seed_median'] = round(float(np.median([x['rmsd_sym'] for x in t1])), 3)
        sr[f'{cond}_top1_score_seed_median'] = round(float(np.median([x['score'] for x in t1])), 3)
        sr[f'{cond}_top1_success_seeds'] = int(sum(x['rmsd_sym'] <= 2.0 for x in t1))
        sr[f'{cond}_top1_invasion_seeds'] = int(sum(x['invasion'] for x in t1))
    sr['delta_Score_redox_top1'] = round(sr['Rplus_swap_top1_score'] - sr['Rplus_top1_score'], 3)
    sr['delta_Score_redox_top1_seedmedian'] = round(sr['Rplus_swap_top1_score_seed_median'] - sr['Rplus_top1_score_seed_median'], 3)
    sr['delta_Score_cof_top1'] = round(sr['Rminus_top1_score'] - sr['Rplus_top1_score'], 3)
    sr['delta_Score_swap_vs_minus_top1'] = round(sr['Rminus_top1_score'] - sr['Rplus_swap_top1_score'], 3)
    sr['delta_RMSD_top1_swap_minus_Rplus'] = round(sr['Rplus_swap_top1_rmsd'] - sr['Rplus_top1_rmsd'], 3)
    sr['delta_RMSD_top1_Rminus_minus_swap'] = round(sr['Rminus_top1_rmsd'] - sr['Rplus_swap_top1_rmsd'], 3)
    # reproducibility vs Phase 2: pose files identical?
    ident = {}
    for seed in SEEDS:
        a = pose_file(p, 'Rplus', seed); b = pose_file(p, 'Rplus_swap', seed)
        la = [l for l in open(a) if l.startswith(('ATOM', 'HETATM', 'REMARK VINA RESULT'))]
        lb = [l for l in open(b) if l.startswith(('ATOM', 'HETATM', 'REMARK VINA RESULT'))]
        ident[seed] = la == lb
    sr['swap_pose_files_identical_to_Rplus_by_seed'] = ';'.join(f'{s}:{ident[s]}' for s in SEEDS)
    sr['swap_pose_files_identical_to_Rplus_all_seeds'] = all(ident.values())
    # consistency with Phase 2 reported values
    p2 = phase2[p]
    sr['matches_phase2_Rplus_top1_rmsd'] = abs(float(p2['Rplus_top1_rmsd']) - sr['Rplus_top1_rmsd']) < 1e-6
    sr['matches_phase2_Rminus_top1_rmsd'] = abs(float(p2['Rminus_top1_rmsd']) - sr['Rminus_top1_rmsd']) < 1e-6
    # verification
    d = prep[p]
    sr['Rplus_ring_types'] = ','.join(f"{k}:{v}" for k, v in d['Rplus_phase2_ring_types'].items())
    sr['Rplus_swap_ring_types'] = ','.join(f"{k}:{v}" for k, v in d['Rplus_swap_ring_types'].items())
    sr['ring_type_changes'] = ';'.join(f'{a} {b}->{c}' for a, b, c in d['ring_type_changes_Rplus_to_Rplus_swap']) or 'none'
    sr['Rplus_ring_H_in_pdbqt'] = len(d['Rplus_phase2_ring_hydrogens_in_pdbqt'])
    sr['Rplus_swap_ring_H_in_pdbqt'] = len(d['Rplus_swap_ring_hydrogens_in_pdbqt'])
    sr['ccd_C4N_H_Rplus_form'] = d['ccd_ring_H_counts_Rplus_form'].get('C4N')
    sr['ccd_C4N_H_swap_form'] = d['ccd_ring_H_counts_swap_form'].get('C4N')
    md = mapdiff[p]
    sr['vina_maps_Rplus_vs_swap_identical'] = md['Rplus_vs_Rplus_swap']['identical']
    sr['vina_maps_Rplus_vs_swap_max_abs_diff'] = md['Rplus_vs_Rplus_swap']['max_abs_diff']
    sr['vina_maps_Rplus_vs_Rminus_max_abs_diff'] = md['Rplus_vs_Rminus']['max_abs_diff']
    sr['vina_maps_explicit_C4NH_identical'] = expl[p]['vs_Rplus_swap']['identical']
    sr['vina_maps_ownform_ccdchem_identical'] = md['Rplus_vs_Rplus_ccdchem_own_form']['identical']

# ---------------- statistics ----------------
rng = np.random.default_rng(42)
def boot_ci_median(x, n=10000):
    x = np.asarray(x, float)
    if len(x) == 0:
        return [None, None]
    meds = [np.median(rng.choice(x, len(x), replace=True)) for _ in range(n)]
    return [round(float(np.percentile(meds, 2.5)), 3), round(float(np.percentile(meds, 97.5)), 3)]

def wilcoxon_safe(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    dd = a - b
    if np.all(dd == 0):
        return dict(statistic=0.0, p_value=1.0, n_nonzero_pairs=0, note='all paired differences are zero; Wilcoxon signed-rank undefined, p reported as 1.0')
    try:
        res = stats.wilcoxon(a, b, zero_method='wilcox', alternative='two-sided', method='exact' if len(a) <= 25 else 'auto')
        return dict(statistic=float(res.statistic), p_value=float(res.pvalue), n_nonzero_pairs=int(np.sum(dd != 0)))
    except Exception as e:
        return dict(statistic=None, p_value=None, note=str(e))

def mcnemar_exact(a_succ, b_succ):
    b = sum(1 for x, y in zip(a_succ, b_succ) if x and not y)
    c = sum(1 for x, y in zip(a_succ, b_succ) if (not x) and y)
    n = b + c
    p = 1.0 if n == 0 else float(stats.binomtest(b, n, 0.5, alternative='two-sided').pvalue)
    return dict(first_success_second_fail=b, first_fail_second_success=c, p_value=p)

def iqr(x):
    return [round(float(np.percentile(x, 25)), 3), round(float(np.percentile(x, 75)), 3)]

def summarize(g, label):
    out = dict(label=label, n=len(g))
    for c in CONDS:
        out[c] = dict(
            top1_rmsd_median=round(float(np.median([s[f'{c}_top1_rmsd'] for s in g])), 3),
            top1_rmsd_iqr=iqr([s[f'{c}_top1_rmsd'] for s in g]),
            top1_success_2A=int(sum(s[f'{c}_top1_success_2A'] for s in g)),
            best_top9_rmsd_median=round(float(np.median([s[f'{c}_best_top9_rmsd'] for s in g])), 3),
            best_top9_success_2A=int(sum(s[f'{c}_best_top9_success_2A'] for s in g)),
            top1_invasion=int(sum(s[f'{c}_top1_invasion'] for s in g)),
            top9_poses_invading=int(sum(s[f'{c}_n_top9_invasion'] for s in g)),
            top9_poses_total=int(sum(s[f'{c}_n_poses'] for s in g)),
            top1_score_median=round(float(np.median([s[f'{c}_top1_score'] for s in g])), 3),
            seed_median_top1_rmsd_median=round(float(np.median([s[f'{c}_top1_rmsd_seed_median'] for s in g])), 3),
            seed_median_top1_success_majority=int(sum(s[f'{c}_top1_success_seeds'] >= 2 for s in g)),
            top1_success_seed_runs=int(sum(s[f'{c}_top1_success_seeds'] for s in g)),
            top1_invasion_seed_runs=int(sum(s[f'{c}_top1_invasion_seeds'] for s in g)),
            structures_success_consistent_across_seeds=int(sum(s[f'{c}_top1_success_seeds'] in (0, 3) for s in g)),
        )
    for a, b, tag in [('Rplus', 'Rplus_swap', 'Rplus_vs_Rplus_swap'), ('Rplus_swap', 'Rminus', 'Rplus_swap_vs_Rminus'), ('Rplus', 'Rminus', 'Rplus_vs_Rminus')]:
        ra = [s[f'{a}_top1_rmsd'] for s in g]; rb = [s[f'{b}_top1_rmsd'] for s in g]
        out[f'wilcoxon_top1_rmsd_{tag}'] = wilcoxon_safe(rb, ra)
        out[f'wilcoxon_best9_rmsd_{tag}'] = wilcoxon_safe([s[f'{b}_best_top9_rmsd'] for s in g], [s[f'{a}_best_top9_rmsd'] for s in g])
        out[f'wilcoxon_top1_score_{tag}'] = wilcoxon_safe([s[f'{b}_top1_score'] for s in g], [s[f'{a}_top1_score'] for s in g])
        out[f'wilcoxon_seedmedian_top1_rmsd_{tag}'] = wilcoxon_safe([s[f'{b}_top1_rmsd_seed_median'] for s in g], [s[f'{a}_top1_rmsd_seed_median'] for s in g])
        out[f'mcnemar_top1_success_{tag}'] = mcnemar_exact([s[f'{a}_top1_success_2A'] for s in g], [s[f'{b}_top1_success_2A'] for s in g])
        out[f'mcnemar_top1_invasion_{tag}'] = mcnemar_exact([s[f'{a}_top1_invasion'] for s in g], [s[f'{b}_top1_invasion'] for s in g])
        diffs = [y - x for x, y in zip(ra, rb)]
        out[f'paired_top1_rmsd_diff_{b}_minus_{a}_median'] = round(float(np.median(diffs)), 3)
        out[f'paired_top1_rmsd_diff_{b}_minus_{a}_bootstrap95ci'] = boot_ci_median(diffs)
    for k in ['delta_Score_redox_top1', 'delta_Score_cof_top1', 'delta_Score_swap_vs_minus_top1']:
        v = [s[k] for s in g]
        out[f'{k}_median'] = round(float(np.median(v)), 3)
        out[f'{k}_iqr'] = iqr(v)
        out[f'{k}_range'] = [round(min(v), 3), round(max(v), 3)]
        out[f'{k}_bootstrap95ci'] = boot_ci_median(v)
        out[f'{k}_n_nonzero'] = int(sum(abs(x) > 1e-9 for x in v))
    out['swap_pose_files_identical_to_Rplus_all_seeds'] = int(sum(s['swap_pose_files_identical_to_Rplus_all_seeds'] for s in g))
    out['vina_maps_Rplus_vs_swap_identical'] = int(sum(s['vina_maps_Rplus_vs_swap_identical'] for s in g))
    return out

summary = dict(
    description='Phase 2b / H2 opposite-redox cofactor swap controls, 18 nicotinamide structures. Primary seed 42.',
    sign_conventions=dict(delta_Score_redox='Score(R+_swap) - Score(R+)', delta_Score_cof='Score(R-) - Score(R+)',
                          delta_Score_swap_vs_minus='Score(R-) - Score(R+_swap)'),
    pooled=summarize(struct_rows, 'pooled n=18'),
    per_target={t: summarize([s for s in struct_rows if s['target'] == t], t) for t in ['mtb_inha', 'human_dhfr', 'ecoli_dhfr']},
)
# BH across the 3 targets for swap vs minus and plus vs swap
def bh(ps):
    ps = np.asarray(ps, float); n = len(ps); o = np.argsort(ps)
    adj = np.empty(n); prev = 1.0
    for rank, i in zip(range(n, 0, -1), o[::-1]):
        prev = min(prev, ps[i] * n / rank); adj[i] = prev
    return [round(float(x), 5) for x in adj]
tg = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr']
for tag in ['Rplus_vs_Rplus_swap', 'Rplus_swap_vs_Rminus', 'Rplus_vs_Rminus']:
    adj = bh([summary['per_target'][t][f'wilcoxon_top1_rmsd_{tag}']['p_value'] for t in tg])
    for t, a in zip(tg, adj):
        summary['per_target'][t][f'wilcoxon_top1_rmsd_{tag}_BH'] = a

# direction split: oxidized->reduced vs reduced->oxidized
for name, cond_fn in [('oxidized_to_reduced', lambda s: s['cofactor_Rplus'] in ('NAD', 'NAP')),
                      ('reduced_to_oxidized', lambda s: s['cofactor_Rplus'] == 'NDP')]:
    g = [s for s in struct_rows if cond_fn(s)]
    summary[name] = summarize(g, name)

summary['verification'] = dict(
    structures=len(struct_rows),
    swap_runs_expected=54,
    swap_runs_found=len({(x['pdb_id'], x['seed']) for x in pose_rows if x['condition'] == 'Rplus_swap'}),
    vina_maps_Rplus_vs_swap_identical=int(sum(s['vina_maps_Rplus_vs_swap_identical'] for s in struct_rows)),
    swap_pose_files_identical_to_Rplus_all_seeds=int(sum(s['swap_pose_files_identical_to_Rplus_all_seeds'] for s in struct_rows)),
    matches_phase2_Rplus_top1_rmsd=int(sum(s['matches_phase2_Rplus_top1_rmsd'] for s in struct_rows)),
    matches_phase2_Rminus_top1_rmsd=int(sum(s['matches_phase2_Rminus_top1_rmsd'] for s in struct_rows)),
    explicit_C4N_H_maps_identical=int(sum(s['vina_maps_explicit_C4NH_identical'] for s in struct_rows)),
    ownform_ccdchem_maps_identical=int(sum(s['vina_maps_ownform_ccdchem_identical'] for s in struct_rows)),
    structures_with_ring_type_change=int(sum(s['ring_type_changes'] != 'none' for s in struct_rows)),
)
summary['per_structure'] = struct_rows

fields = []
for s in struct_rows:
    for k in s:
        if k not in fields:
            fields.append(k)
with open(f'{OUT}/phase2b_redox_swap_results.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
    for s in struct_rows:
        w.writerow(s)
pf = list(pose_rows[0].keys())
with open(f'{OUT}/phase2b_all_poses_metrics.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=pf); w.writeheader()
    for s in pose_rows:
        w.writerow(s)
json.dump(summary, open(f'{OUT}/phase2b_summary.json', 'w'), indent=2, default=lambda o: o.item() if hasattr(o, 'item') else str(o))

for key in ['pooled'] + tg + ['oxidized_to_reduced', 'reduced_to_oxidized']:
    s = summary['pooled'] if key == 'pooled' else (summary['per_target'].get(key) or summary[key])
    print('=====', key, 'n', s['n'])
    for c in CONDS:
        cc = s[c]
        print(f"  {c:11s} top1 med {cc['top1_rmsd_median']} IQR {cc['top1_rmsd_iqr']} succ {cc['top1_success_2A']} best9 med {cc['best_top9_rmsd_median']} best9 succ {cc['best_top9_success_2A']} inv {cc['top1_invasion']} top9inv {cc['top9_poses_invading']}/{cc['top9_poses_total']} seedmed {cc['seed_median_top1_rmsd_median']}")
    for tag in ['Rplus_vs_Rplus_swap', 'Rplus_swap_vs_Rminus', 'Rplus_vs_Rminus']:
        print('  ', tag, 'wilcox top1 p', s[f'wilcoxon_top1_rmsd_{tag}']['p_value'], 'best9 p', s[f'wilcoxon_best9_rmsd_{tag}']['p_value'],
              'score p', s[f'wilcoxon_top1_score_{tag}']['p_value'], 'seedmed p', s[f'wilcoxon_seedmedian_top1_rmsd_{tag}']['p_value'],
              'mcnemar succ', s[f'mcnemar_top1_success_{tag}'], 'mcnemar inv', s[f'mcnemar_top1_invasion_{tag}'], 'BH', s.get(f'wilcoxon_top1_rmsd_{tag}_BH'))
    print('   dScore redox', s['delta_Score_redox_top1_median'], s['delta_Score_redox_top1_range'], 'cof', s['delta_Score_cof_top1_median'], s['delta_Score_cof_top1_iqr'],
          'paired diff swap-plus', s['paired_top1_rmsd_diff_Rplus_swap_minus_Rplus_median'], s['paired_top1_rmsd_diff_Rplus_swap_minus_Rplus_bootstrap95ci'],
          'minus-swap', s['paired_top1_rmsd_diff_Rminus_minus_Rplus_swap_median'], s['paired_top1_rmsd_diff_Rminus_minus_Rplus_swap_bootstrap95ci'])
print(json.dumps(summary['verification'], indent=1))
for s in struct_rows:
    print(s['pdb_id'], s['target'], s['cofactor_Rplus'], '->', s['cofactor_Rplus_swap'],
          '| top1', s['Rplus_top1_rmsd'], s['Rplus_swap_top1_rmsd'], s['Rminus_top1_rmsd'],
          '| best9', s['Rplus_best_top9_rmsd'], s['Rplus_swap_best_top9_rmsd'], s['Rminus_best_top9_rmsd'],
          '| inv', s['Rplus_top1_invasion'], s['Rplus_swap_top1_invasion'], s['Rminus_top1_invasion'],
          '| score', s['Rplus_top1_score'], s['Rplus_swap_top1_score'], s['Rminus_top1_score'],
          '| dRedox', s['delta_Score_redox_top1'], 'dCof', s['delta_Score_cof_top1'],
          '| identical', s['swap_pose_files_identical_to_Rplus_by_seed'],
          '| seeds', s['Rplus_top1_rmsd_by_seed'], '|', s['Rplus_swap_top1_rmsd_by_seed'], '|', s['Rminus_top1_rmsd_by_seed'])
