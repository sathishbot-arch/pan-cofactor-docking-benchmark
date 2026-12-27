#!/usr/bin/env python
"""Fixed-seed AutoDock Vina 1.2.7 redocking of each native ligand into R+_swap.
Identical settings to Phase 2 (scripts/04_run_vina.py): scoring vina, exhaustiveness 16,
num_modes 9, energy_range 100, seeds 42, 137, 2026, same Phase 2 search boxes and the
same unbiased Phase 2 ligand PDBQTs. 4 worker processes x cpu=2."""
import csv, json, os, time
from multiprocessing import Pool
from vina import Vina

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase2b_redox_swap'
SEEDS = [42, 137, 2026]
os.makedirs(f'{OUT}/docking_poses', exist_ok=True)
boxes = {b['pdb_id']: b for b in json.load(open(f'{P2}/boxes/box_definitions.json'))}
prep = json.load(open(f'{OUT}/logs/redox_swap_receptor_preparation_log.json'))

def run(job):
    p, lig, seed = job
    b = boxes[p]
    rec = f'{OUT}/receptors_pdbqt/{p}_Rplus_swap.pdbqt'
    ligf = f'{P2}/ligands_docking/{p}_{lig}_ligand.pdbqt'
    outp = f'{OUT}/docking_poses/{p}_Rplus_swap_seed{seed}.pdbqt'
    t0 = time.time()
    res = dict(pdb_id=p, condition='Rplus_swap', seed=seed, receptor=os.path.basename(rec), ligand_file=os.path.basename(ligf),
               box_center=b['center'], box_size=b['size'], exhaustiveness=16, num_modes=9)
    try:
        v = Vina(sf_name='vina', cpu=2, seed=seed, verbosity=0)
        v.set_receptor(rec)
        v.compute_vina_maps(center=b['center'], box_size=b['size'], force_even_voxels=True)
        v.set_ligand_from_file(ligf)
        v.dock(exhaustiveness=16, n_poses=9)
        v.write_poses(outp, n_poses=9, energy_range=100.0, overwrite=True)
        en = v.energies(n_poses=9, energy_range=100.0)
        res['scores'] = [round(float(x[0]), 3) for x in en]
        res['status'] = 'ok'
    except Exception as e:
        res['status'] = 'error'
        res['error'] = repr(e)
    res['seconds'] = round(time.time() - t0, 1)
    res['poses_file'] = os.path.basename(outp)
    return res

if __name__ == '__main__':
    # longest jobs first (9KZ4) to balance the pool
    order = sorted(prep, key=lambda d: d['pdb_id'] != '9KZ4')
    jobs = [(d['pdb_id'], d['ligand'], s) for s in SEEDS for d in order]
    t0 = time.time()
    results = []
    with Pool(4) as pool:
        for res in pool.imap_unordered(run, jobs):
            results.append(res)
            print(len(results), '/', len(jobs), res['pdb_id'], res['condition'], res['seed'], res['status'], res.get('scores', res.get('error')), res['seconds'], 's', flush=True)
    json.dump(results, open(f'{OUT}/logs/vina_runs_log.json', 'w'), indent=2)
    print('total seconds', round(time.time() - t0, 1))
