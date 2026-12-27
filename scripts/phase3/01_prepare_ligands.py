#!/usr/bin/env python
"""Phase 3 ligand preparation for the 1,215 curated paired ChEMBL 37 compound-target rows.

Protocol identical to Phase 2 native-ligand preparation:
  canonical SMILES -> Open Babel 3.1.0 protonation at pH 7.4 -> RDKit AddHs ->
  ETKDGv3 (randomSeed 42; useRandomCoords fallback) -> MMFF94 minimization
  (UFF fallback) -> SDF -> Meeko 0.9.0 mk_prepare_ligand -> PDBQT.
One PDBQT per unique standardized structure (InChIKey connectivity key); the same
PDBQT is reused when a compound occurs in more than one target dataset.
Parallelized over 8 worker processes.
"""
import json, os, subprocess, collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase3_benchmark'
OBABEL = f'{BASE}/py_env/bin/obabel'
MK = f'{BASE}/py_env/bin/mk_prepare_ligand.py'
LIG = f'{OUT}/ligands'
os.makedirs(LIG, exist_ok=True)

def load_datasets():
    ds = {}
    for t in ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']:
        d = pd.read_csv(f'{BASE}/datasets/{t}_paired.csv')
        if t == 'human_ido1':
            d = d[d['in_on_target_cellular_kynurenine_subset'] == True].copy()
        d['target'] = t
        ds[t] = d
    return ds

def prep(key, smi):
    log = dict(key=key, canonical_smiles=smi)
    try:
        prot = subprocess.run([OBABEL, '-ismi', '-ocan', '-p', '7.4'], input=smi, capture_output=True, text=True, timeout=120).stdout.strip().split()
        prot = prot[0] if prot else smi
        log['smiles_ph7.4_obabel'] = prot
        m0 = Chem.MolFromSmiles(prot)
        if m0 is None:
            m0 = Chem.MolFromSmiles(smi); log['protonation_fallback'] = 'obabel output unparsable; used input SMILES'
        log['formal_charge_ph7.4'] = Chem.GetFormalCharge(m0)
        m = Chem.AddHs(m0)
        params = AllChem.ETKDGv3(); params.randomSeed = 42
        cid = AllChem.EmbedMolecule(m, params)
        if cid != 0:
            params.useRandomCoords = True
            cid = AllChem.EmbedMolecule(m, params)
            log['embed_fallback_random_coords'] = True
        log['embed_status'] = cid
        if cid != 0:
            log['status'] = 'embed_failed'; return log
        mp = AllChem.MMFFGetMoleculeProperties(m, mmffVariant='MMFF94')
        if mp is None:
            ff = AllChem.UFFGetMoleculeForceField(m); log['minimizer'] = 'UFF (MMFF94 unavailable)'
        else:
            ff = AllChem.MMFFGetMoleculeForceField(m, mp, confId=0); log['minimizer'] = 'MMFF94'
        if ff is not None:
            log['minimize_status'] = ff.Minimize(maxIts=2000)
        sdf = f'{LIG}/{key}.sdf'
        w = Chem.SDWriter(sdf); m.SetProp('_Name', key); w.write(m); w.close()
        pdbqt = f'{LIG}/{key}.pdbqt'
        proc = subprocess.run([MK, '-i', sdf, '-o', pdbqt], capture_output=True, text=True, timeout=300)
        log['meeko_returncode'] = proc.returncode
        if proc.returncode != 0 or not os.path.exists(pdbqt):
            log['status'] = 'meeko_failed'; log['meeko_stderr'] = proc.stderr.strip()[-600:]; return log
        lines = open(pdbqt).read().splitlines()
        log['n_models_in_pdbqt'] = sum(1 for l in lines if l.startswith('MODEL'))
        log['ligand_pdbqt_heavy_atoms'] = sum(1 for l in lines if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() not in ('HD', 'H'))
        log['rdkit_heavy_atoms'] = m0.GetNumHeavyAtoms()
        tors = [l for l in lines if l.startswith('TORSDOF')]
        log['torsdof'] = int(tors[0].split()[1]) if tors else None
        log['status'] = 'ok'
    except Exception as e:
        log['status'] = 'error'; log['error'] = repr(e)
    return log

if __name__ == '__main__':
    ds = load_datasets()
    allrows = pd.concat(ds.values(), ignore_index=True)
    uniq = allrows.drop_duplicates('key')[['key', 'canonical_smiles']]
    print('rows', len(allrows), 'unique structures', len(uniq), flush=True)
    logs = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(prep, r.key, r.canonical_smiles) for r in uniq.itertuples()]
        for i, f in enumerate(as_completed(futs), 1):
            logs.append(f.result())
            if i % 100 == 0:
                print('prepared', i, flush=True)
    logs.sort(key=lambda d: d['key'])
    json.dump(logs, open(f'{OUT}/logs/ligand_preparation_log.json', 'w'), indent=1)
    c = collections.Counter(l['status'] for l in logs)
    print('status', dict(c))
    print('minimizers', dict(collections.Counter(l.get('minimizer') for l in logs)))
    mism = [l['key'] for l in logs if l.get('status') == 'ok' and l['ligand_pdbqt_heavy_atoms'] != l['rdkit_heavy_atoms']]
    print('heavy atom mismatches', len(mism), mism[:10])
    for l in logs:
        if l['status'] != 'ok':
            print('FAIL', l['key'], l['status'], l.get('meeko_stderr', l.get('error', ''))[:300])
