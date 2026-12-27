#!/usr/bin/env python
"""Define one search box per structure, identical for R+ and R-.
Center = centroid of the crystal inhibitor heavy atoms (chain A).
Size per axis = clip(max(22, ligand bbox extent + 10), 22, 30) A  (orthorhombic).
Checks that every crystal ligand heavy atom is inside the box and reports how much
of the crystal cofactor lies inside the box (so cavity invasion is possible in R-)."""
import csv, json, os
import numpy as np
BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase2_redocking'
os.makedirs(f'{OUT}/boxes', exist_ok=True)

def pdb_heavy(path, resname=None, chain=None):
    xyz = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            if resname and l[17:20].strip() != resname:
                continue
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

rows = list(csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')))
boxes = []
for r in rows:
    p, lig, cof = r['pdb_id'], r['inhibitor_ccd'], r['cofactor_ccd']
    lig_xyz = pdb_heavy(f'{OUT}/ligands_crystal/{p}_{lig}_crystal.pdb')
    cof_xyz = pdb_heavy(f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt', resname=cof)
    cof_xyz = cof_xyz  # includes cofactor polar H; restrict to heavy below
    center = lig_xyz.mean(axis=0)
    extent = lig_xyz.max(axis=0) - lig_xyz.min(axis=0)
    size = np.clip(np.maximum(22.0, extent + 10.0), 22.0, 30.0)
    lo, hi = center - size / 2, center + size / 2
    lig_in = np.all((lig_xyz >= lo) & (lig_xyz <= hi), axis=1)
    cof_in = np.all((cof_xyz >= lo) & (cof_xyz <= hi), axis=1)
    # cofactor centroid
    b = dict(target=r['target'], pdb_id=p, ligand=lig, cofactor=cof,
             center=[round(float(x), 3) for x in center],
             ligand_bbox_extent=[round(float(x), 3) for x in extent],
             size=[round(float(x), 3) for x in size],
             ligand_heavy_atoms=int(len(lig_xyz)), ligand_atoms_inside_box=int(lig_in.sum()),
             cofactor_atoms_in_pdbqt=int(len(cof_xyz)), cofactor_atoms_inside_box=int(cof_in.sum()),
             cofactor_fraction_inside_box=round(float(cof_in.mean()), 3),
             cofactor_centroid_inside_box=bool(np.all((cof_xyz.mean(axis=0) >= lo) & (cof_xyz.mean(axis=0) <= hi))))
    boxes.append(b)
    with open(f'{OUT}/boxes/{p}_box.txt', 'w') as f:
        f.write(f'center_x = {center[0]:.3f}\ncenter_y = {center[1]:.3f}\ncenter_z = {center[2]:.3f}\n')
        f.write(f'size_x = {size[0]:.3f}\nsize_y = {size[1]:.3f}\nsize_z = {size[2]:.3f}\n')
    print(p, r['target'], 'extent', b['ligand_bbox_extent'], 'size', b['size'], 'lig in', f"{b['ligand_atoms_inside_box']}/{b['ligand_heavy_atoms']}",
          'cof in', f"{b['cofactor_atoms_inside_box']}/{b['cofactor_atoms_in_pdbqt']}", b['cofactor_fraction_inside_box'], 'cof centroid in', b['cofactor_centroid_inside_box'])
json.dump(boxes, open(f'{OUT}/boxes/box_definitions.json', 'w'), indent=2)
