#!/usr/bin/env python
"""Dock the two on-target IDO1 selenium ligands that 02_dock.py skipped.

02_dock.py keeps only ligand-preparation status == 'ok'. TWAZFNIRSNDUNZ and
IOVBTKAYZUMLGK have status ok_obabel_pdbqt (Meeko 0.9.0 cannot type selenium;
Open Babel 3.1.0 wrote the PDBQT, atom type Se). Vina 1.2.7 accepts type Se.

Same Phase 3 settings as 02_dock.py: sf vina, exhaustiveness 8, n_poses 3,
seed 42, cpu 1, same 7E0T receptors and box. Results are appended to the
existing JSONL checkpoints only if the key is not already present.
"""
import json, os, time
from vina import Vina

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase3_benchmark'
RAW = f'{OUT}/docking/raw'
TARGET = 'human_ido1'
PDB = '7E0T'
KEYS = ['TWAZFNIRSNDUNZ', 'IOVBTKAYZUMLGK']
boxes = {b['pdb_id']: b for b in json.load(open(f'{P2}/boxes/box_definitions.json'))}

def existing_keys(ck):
    done = set()
    if os.path.exists(ck):
        for l in open(ck):
            try:
                done.add(json.loads(l)['key'])
            except Exception:
                pass
    return done

def dock_one(v, key, cond):
    lig = f'{OUT}/ligands/{key}.pdbqt'
    outp = f'{OUT}/docking/poses/{TARGET}_{key}_{cond}.pdbqt'
    t0 = time.time()
    res = dict(target=TARGET, key=key, pdb_id=PDB, condition=cond)
    try:
        v.set_ligand_from_file(lig)
        v.dock(exhaustiveness=8, n_poses=3)
        v.write_poses(outp, n_poses=3, energy_range=100.0, overwrite=True)
        en = v.energies(n_poses=3, energy_range=100.0)
        res['scores'] = [round(float(x[0]), 3) for x in en]
        res['status'] = 'ok'
        res['ligand_preparation'] = 'ok_obabel_pdbqt'
        res['note'] = 'selenium ligand; PDBQT from Open Babel 3.1.0, atom type Se retained'
    except Exception as e:
        res['status'] = 'error'
        res['error'] = repr(e)[:500]
    res['seconds'] = round(time.time() - t0, 2)
    return res

if __name__ == '__main__':
    b = boxes[PDB]
    appended = []
    for cond in ['Rplus', 'Rminus']:
        ck = f'{RAW}/{TARGET}_{cond}.jsonl'
        done = existing_keys(ck)
        todo = [k for k in KEYS if k not in done]
        print(cond, 'todo', todo, 'already', [k for k in KEYS if k in done], flush=True)
        if not todo:
            continue
        v = Vina(sf_name='vina', cpu=1, seed=42, verbosity=0)
        v.set_receptor(f'{P2}/receptors_pdbqt/{PDB}_{cond}.pdbqt')
        v.compute_vina_maps(center=b['center'], box_size=b['size'], force_even_voxels=True)
        with open(ck, 'a') as fh:
            for key in todo:
                res = dock_one(v, key, cond)
                fh.write(json.dumps(res) + '\n')
                fh.flush()
                appended.append(res)
                print(json.dumps(res), flush=True)
    json.dump(appended, open(f'{OUT}/logs/02b_dock_selenium.json', 'w'), indent=1)
    print('appended', len(appended), flush=True)
