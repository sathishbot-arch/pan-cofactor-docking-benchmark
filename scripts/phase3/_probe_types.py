import json, traceback
from vina import Vina
BASE='/workspace/cofactor_pan_benchmark'
P2=f'{BASE}/phase2_redocking'
OUT=f'{BASE}/phase3_benchmark'
boxes={b['pdb_id']: b for b in json.load(open(f'{P2}/boxes/box_definitions.json'))}
b=boxes['7E0T']
print('box', b)
for cond in ['Rplus']:
    v=Vina(sf_name='vina', cpu=1, seed=42, verbosity=1)
    v.set_receptor(f'{P2}/receptors_pdbqt/7E0T_{cond}.pdbqt')
    v.compute_vina_maps(center=b['center'], box_size=b['size'], force_even_voxels=True)
    for key in ['TWAZFNIRSNDUNZ','IOVBTKAYZUMLGK']:
        try:
            v.set_ligand_from_file(f'{OUT}/ligands/{key}.pdbqt')
            print(key, cond, 'ligand accepted')
        except Exception as e:
            print(key, cond, 'REJECT', repr(e)[:400])
# boron probe: parse only
for key in ['RQCGOVKSYFGMTG','ONOSXQXDILCQLT','LFPCCUGOPWWQQV','NIRSZJKISIXDDH']:
    try:
        v.set_ligand_from_file(f'{OUT}/ligands/{key}.pdbqt')
        print(key, 'ligand accepted')
    except Exception as e:
        print(key, 'REJECT', repr(e)[:250])
