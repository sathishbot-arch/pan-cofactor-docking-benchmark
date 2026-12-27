#!/usr/bin/env python
"""Collect Phase 3 docking results and compute, for the top-1 pose of every compound
in R+ and R-, the cofactor-cavity distances (crystal cofactor heavy atoms taken from
the Phase 2 R+ receptor PDBQT, exactly as in Phase 2 analysis).

Invasion definitions:
  invading_Rminus  : Phase 2 definition, >=1 ligand heavy atom < 2.0 A OR >=2 ligand heavy atoms < 2.5 A
                     from any crystal cofactor heavy atom (primary label).
  invading_lt2p0   : >=1 ligand heavy atom < 2.0 A (the definition quoted in the Phase 3 brief).
  invading_lt2p5   : >=1 ligand heavy atom < 2.5 A (sensitivity).
Meeko macrocycle dummy atoms (type G0) are ignored; CG0 ring-closure carbons are real atoms.
delta_score_cof = score_Rminus - score_Rplus (STUDY_DESIGN.md H4).
"""
import json, os
import numpy as np
import pandas as pd

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase3_benchmark'
SEL = json.load(open(f'{OUT}/selected_receptors.json'))
COF = {'mtb_inha': 'NAD', 'human_dhfr': 'NDP', 'ecoli_dhfr': 'NDP', 'human_ido1': 'HEM'}

def cofactor_heavy(p, cof):
    xyz = []
    for l in open(f'{P2}/receptors_pdbqt/{p}_Rplus.pdbqt'):
        if l.startswith(('ATOM', 'HETATM')) and l[17:20].strip() == cof and l[77:79].strip() not in ('HD', 'H'):
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

def top1_heavy(path):
    xyz = []
    model = 0
    for l in open(path):
        if l.startswith('MODEL'):
            model += 1
        if model > 1:
            break
        if l.startswith(('ATOM', 'HETATM')):
            typ = l[77:79].strip()
            if typ in ('HD', 'H', 'G0'):
                continue
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

def metrics(xyz, cof):
    D = np.linalg.norm(xyz[:, None, :] - cof[None, :, :], axis=2)
    per = D.min(axis=1)
    n2 = int((per < 2.0).sum()); n25 = int((per < 2.5).sum())
    return dict(min_dist_to_cofactor=round(float(per.min()), 3), n_lig_heavy_within_2p0=n2, n_lig_heavy_within_2p5=n25,
                invasion_phase2=int(n2 >= 1 or n25 >= 2), invasion_lt2p0=int(n2 >= 1), invasion_lt2p5=int(n25 >= 1),
                n_lig_heavy=len(xyz))

def load_raw(t, cond):
    rows = {}
    f = f'{OUT}/docking/raw/{t}_{cond}.jsonl'
    if os.path.exists(f):
        for l in open(f):
            try:
                r = json.loads(l)
            except Exception:
                continue
            rows[r['key']] = r
    return rows

allout = []
status = {}
for t in ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']:
    p = SEL[t]['pdb_id']
    cof = cofactor_heavy(p, COF[t])
    d = pd.read_csv(f'{BASE}/datasets/{t}_paired.csv')
    if t == 'human_ido1':
        d = d[d['in_on_target_cellular_kynurenine_subset'] == True].copy()
    raw = {c: load_raw(t, c) for c in ['Rplus', 'Rminus']}
    recs = []
    for r in d.itertuples():
        rec = dict(target=t, receptor_pdb=p, cofactor=COF[t], key=r.key, parent_chembl_ids=r.parent_chembl_ids,
                   canonical_smiles=r.canonical_smiles, murcko_scaffold=r.murcko_scaffold)
        ok = True
        for c, tag in [('Rplus', 'Rplus'), ('Rminus', 'Rminus')]:
            rr = raw[c].get(r.key)
            pose = f'{OUT}/docking/poses/{t}_{r.key}_{c}.pdbqt'
            if rr is None or rr.get('status') != 'ok' or not os.path.exists(pose):
                ok = False
                rec[f'status_{tag}'] = 'missing' if rr is None else rr.get('status')
                continue
            rec[f'status_{tag}'] = 'ok'
            rec[f'score_{tag}'] = rr['scores'][0]
            rec[f'scores_top3_{tag}'] = ';'.join(f'{s:.3f}' for s in rr['scores'])
            m = metrics(top1_heavy(pose), cof)
            for k, v in m.items():
                rec[f'{k}_{tag}'] = v
        if ok:
            rec['delta_score_cof'] = round(rec['score_Rminus'] - rec['score_Rplus'], 3)
        recs.append(rec)
    df = pd.DataFrame(recs)
    df.to_csv(f'{OUT}/docking/{t}_docking.csv', index=False)
    status[t] = dict(n=len(df), docked_both=int(((df.get('status_Rplus') == 'ok') & (df.get('status_Rminus') == 'ok')).sum()),
                     cofactor_heavy_atoms=int(len(cof)))
    allout.append(df)
A = pd.concat(allout, ignore_index=True)
A.to_csv(f'{OUT}/phase3_docking_all.csv', index=False)
print(json.dumps(status, indent=1))
