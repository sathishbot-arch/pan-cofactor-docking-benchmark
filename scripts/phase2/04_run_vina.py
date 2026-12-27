#!/usr/bin/env python
"""Fixed-seed AutoDock Vina 1.2.7 redocking of each native ligand into R+ and R-.
scoring vina, exhaustiveness 16, num_modes 9, energy_range 100 (keep all 9 modes),
seeds 42, 137, 2026. 4 worker processes x cpu=2.
Also verifies that Vina loads every receptor: writes the Vina maps and checks
that R+ and R- maps differ (cofactor contributes), and for IDO1 that removing
the heme Fe atom changes the maps (Fe is retained and typed as Fe)."""
import csv, json, os, time, sys
from multiprocessing import Pool
from vina import Vina

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase2_redocking'
SEEDS = [42, 137, 2026]
os.makedirs(f'{OUT}/docking_poses', exist_ok=True)
os.makedirs(f'{OUT}/logs', exist_ok=True)

rows = list(csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')))
boxes = {b['pdb_id']: b for b in json.load(open(f'{OUT}/boxes/box_definitions.json'))}

def run(job):
    p, lig, cond, seed = job
    b = boxes[p]
    rec = f'{OUT}/receptors_pdbqt/{p}_{cond}.pdbqt'
    ligf = f'{OUT}/ligands_docking/{p}_{lig}_ligand.pdbqt'
    outp = f'{OUT}/docking_poses/{p}_{cond}_seed{seed}.pdbqt'
    t0 = time.time()
    res = dict(pdb_id=p, condition=cond, seed=seed, receptor=os.path.basename(rec), ligand_file=os.path.basename(ligf))
    try:
        v = Vina(sf_name='vina', cpu=2, seed=seed, verbosity=0)
        v.set_receptor(rec)
        v.compute_vina_maps(center=b["center"], box_size=b["size"], force_even_voxels=True)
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

def verify_loading():
    """Load each receptor in Vina, write maps, compare R+ vs R- map files; Fe check for IDO1."""
    import hashlib, glob
    mdir = f'{OUT}/logs/vina_maps_check'
    os.makedirs(mdir, exist_ok=True)
    checks = []
    for r in rows:
        p, cof = r['pdb_id'], r['cofactor_ccd']
        b = boxes[p]
        c = dict(pdb_id=p, target=r['target'], cofactor=cof)
        prefixes = {}
        for cond in ['Rplus', 'Rminus']:
            rec = f'{OUT}/receptors_pdbqt/{p}_{cond}.pdbqt'
            try:
                v = Vina(sf_name='vina', cpu=2, seed=42, verbosity=0)
                v.set_receptor(rec)
                v.compute_vina_maps(center=b["center"], box_size=b["size"], force_even_voxels=True)
                pref = f'{mdir}/{p}_{cond}'
                v.write_maps(pref, overwrite=True)
                c[f'{cond}_loaded'] = True
                prefixes[cond] = pref
            except Exception as e:
                c[f'{cond}_loaded'] = False
                c[f'{cond}_error'] = repr(e)
        if len(prefixes) == 2:
            diffs = []
            for f in sorted(glob.glob(prefixes['Rplus'] + '*.map')):
                g = f.replace('_Rplus', '_Rminus')
                if os.path.exists(g):
                    diffs.append(open(f).read() != open(g).read())
            c['n_maps_compared'] = len(diffs)
            c['maps_differ_Rplus_vs_Rminus'] = any(diffs)
        # cofactor atom counts in receptor files
        c['cofactor_records_in_Rplus'] = sum(1 for l in open(f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt') if l.startswith(('ATOM', 'HETATM')) and l[17:20].strip() == cof)
        c['cofactor_records_in_Rminus'] = sum(1 for l in open(f'{OUT}/receptors_pdbqt/{p}_Rminus.pdbqt') if l.startswith(('ATOM', 'HETATM')) and l[17:20].strip() == cof)
        c['Fe_records_in_Rplus'] = sum(1 for l in open(f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt') if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() == 'Fe')
        if cof == 'HEM':
            src = f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt'
            nofe = f'{mdir}/{p}_Rplus_noFe.pdbqt'
            with open(nofe, 'w') as fo:
                for l in open(src):
                    if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() == 'Fe':
                        continue
                    fo.write(l)
            v = Vina(sf_name='vina', cpu=2, seed=42, verbosity=0)
            v.set_receptor(nofe)
            v.compute_vina_maps(center=b["center"], box_size=b["size"], force_even_voxels=True)
            pref = f'{mdir}/{p}_Rplus_noFe'
            v.write_maps(pref, overwrite=True)
            diffs = []
            for f in sorted(glob.glob(prefixes['Rplus'] + '*.map')):
                g = f.replace(f'{p}_Rplus.', f'{p}_Rplus_noFe.')
                if os.path.exists(g):
                    diffs.append(open(f).read() != open(g).read())
            c['maps_change_when_Fe_removed'] = any(diffs)
        # atom types present
        types = sorted({l[77:79].strip() for l in open(f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt') if l.startswith(('ATOM', 'HETATM'))})
        c['Rplus_atom_types'] = types
        checks.append(c)
        print('load check', p, {k: v for k, v in c.items() if k not in ('Rplus_atom_types',)}, flush=True)
    return checks

if __name__ == '__main__':
    checks = verify_loading()
    json.dump(checks, open(f'{OUT}/logs/vina_receptor_loading_check.json', 'w'), indent=2)
    jobs = [(r['pdb_id'], r['inhibitor_ccd'], cond, s) for s in SEEDS for r in rows for cond in ['Rplus', 'Rminus']]
    t0 = time.time()
    results = []
    with Pool(4) as pool:
        for res in pool.imap_unordered(run, jobs):
            results.append(res)
            print(len(results), '/', len(jobs), res['pdb_id'], res['condition'], res['seed'], res['status'], res.get('scores', res.get('error')), res['seconds'], 's', flush=True)
    json.dump(results, open(f'{OUT}/logs/vina_runs_log.json', 'w'), indent=2)
    print('total seconds', round(time.time() - t0, 1))
