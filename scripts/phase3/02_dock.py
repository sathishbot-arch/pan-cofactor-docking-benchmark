#!/usr/bin/env python
"""Phase 3 high-throughput docking of curated paired ChEMBL 37 compounds into the
selected R+ and R- receptors (exact Phase 2 PDBQT receptors and search boxes).

AutoDock Vina 1.2.7, scoring vina, exhaustiveness 8, num_modes 3, seed 42,
cpu=1 per worker, 8 worker processes (one receptor/condition per worker task batch).
Checkpointed: every finished job is appended to docking/raw/<target>_<cond>.jsonl;
re-running skips finished jobs.
"""
import json, os, sys, time
from multiprocessing import Pool
import pandas as pd
from vina import Vina

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase3_benchmark'
RAW = f'{OUT}/docking/raw'
os.makedirs(RAW, exist_ok=True)
SELECTED = json.load(open(f'{OUT}/selected_receptors.json'))
boxes = {b['pdb_id']: b for b in json.load(open(f'{P2}/boxes/box_definitions.json'))}

_state = {}

def init_worker(pdb, cond):
    b = boxes[pdb]
    v = Vina(sf_name='vina', cpu=1, seed=42, verbosity=0)
    v.set_receptor(f'{P2}/receptors_pdbqt/{pdb}_{cond}.pdbqt')
    v.compute_vina_maps(center=b['center'], box_size=b['size'], force_even_voxels=True)
    _state['v'] = v
    _state['pdb'] = pdb
    _state['cond'] = cond

def dock(job):
    target, key = job
    pdb, cond = _state['pdb'], _state['cond']
    lig = f'{OUT}/ligands/{key}.pdbqt'
    outp = f'{OUT}/docking/poses/{target}_{key}_{cond}.pdbqt'
    t0 = time.time()
    res = dict(target=target, key=key, pdb_id=pdb, condition=cond)
    try:
        v = _state['v']
        v.set_ligand_from_file(lig)
        v.dock(exhaustiveness=8, n_poses=3)
        v.write_poses(outp, n_poses=3, energy_range=100.0, overwrite=True)
        en = v.energies(n_poses=3, energy_range=100.0)
        res['scores'] = [round(float(x[0]), 3) for x in en]
        res['status'] = 'ok'
    except Exception as e:
        res['status'] = 'error'
        res['error'] = repr(e)[:500]
    res['seconds'] = round(time.time() - t0, 2)
    return res

def load_datasets():
    ds = {}
    for t in ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']:
        d = pd.read_csv(f'{BASE}/datasets/{t}_paired.csv')
        if t == 'human_ido1':
            d = d[d['in_on_target_cellular_kynurenine_subset'] == True].copy()
        ds[t] = d
    return ds

if __name__ == '__main__':
    os.makedirs(f'{OUT}/docking/poses', exist_ok=True)
    liglog = {l['key']: l for l in json.load(open(f'{OUT}/logs/ligand_preparation_log.json'))}
    ds = load_datasets()
    targets = sys.argv[1:] or list(ds)
    for t in targets:
        pdb = SELECTED[t]['pdb_id']
        keys = [k for k in ds[t]['key'] if liglog.get(k, {}).get('status') == 'ok']
        for cond in ['Rplus', 'Rminus']:
            ck = f'{RAW}/{t}_{cond}.jsonl'
            done = set()
            if os.path.exists(ck):
                for l in open(ck):
                    try:
                        done.add(json.loads(l)['key'])
                    except Exception:
                        pass
            todo = [(t, k) for k in keys if k not in done]
            print(t, pdb, cond, 'todo', len(todo), 'done', len(done), flush=True)
            if not todo:
                continue
            t0 = time.time()
            with Pool(8, initializer=init_worker, initargs=(pdb, cond)) as pool, open(ck, 'a') as fh:
                for i, res in enumerate(pool.imap_unordered(dock, todo, chunksize=1), 1):
                    fh.write(json.dumps(res) + '\n'); fh.flush()
                    if i % 50 == 0:
                        print(f'  {t} {cond}: {i}/{len(todo)}  {time.time()-t0:.0f}s', flush=True)
            print(t, cond, 'finished in', round(time.time() - t0), 's', flush=True)
