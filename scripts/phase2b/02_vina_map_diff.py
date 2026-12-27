#!/usr/bin/env python
"""Vina 1.2.7 affinity-map comparison for the redox-swap receptors.
For each of the 18 nicotinamide structures, maps are written for:
  R+ (Phase 2), R+_swap, R- (Phase 2),
  R+_ccdchem: Phase 2 R+ with the nicotinamide ring typed from the CCD bond orders
              of its OWN redox form (oxidized -> aromatic A), diagnostic only,
  R+_swap_explicitH: R+_swap plus the C4N hydrogen(s) of the swapped redox form
              written explicitly (type H), diagnostic only.
Maps are compared grid point by grid point (max abs difference, number of differing points)."""
import csv, json, os, glob
import numpy as np
from vina import Vina

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase2b_redox_swap'
MD = f'{OUT}/logs/vina_maps_check'
os.makedirs(MD, exist_ok=True)
boxes = {b['pdb_id']: b for b in json.load(open(f'{P2}/boxes/box_definitions.json'))}
prep = {d['pdb_id']: d for d in json.load(open(f'{OUT}/logs/redox_swap_receptor_preparation_log.json'))}
SWAP = {'NAD': 'NAI', 'NDP': 'NAP', 'NAP': 'NDP'}
RINGC = ['C2N', 'C3N', 'C4N', 'C5N', 'C6N']

def names(p):
    d = {}
    for l in open(f'{P2}/receptors_pdb/{p}_Rplus_input.pdb'):
        if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C':
            d[(round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))] = (l[12:16].strip(), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return d

def write_maps(rec, prefix):
    p = os.path.basename(prefix).split('_')[0]
    b = boxes[p]
    v = Vina(sf_name='vina', cpu=2, seed=42, verbosity=0)
    v.set_receptor(rec)
    v.compute_vina_maps(center=b['center'], box_size=b['size'], force_even_voxels=True)
    v.write_maps(prefix, overwrite=True)
    d = {}
    for f in glob.glob(prefix + '.*.map'):
        d[os.path.basename(f)[len(os.path.basename(prefix)):]] = np.array([float(x) for x in open(f).read().splitlines()[6:]])
    return d

def compare(a, b):
    per = {}
    for k in sorted(a):
        diff = a[k] - b[k]
        per[k] = dict(max_abs_diff=round(float(np.max(np.abs(diff))), 5), n_points_differ=int(np.sum(diff != 0)))
    changed = {k: v for k, v in per.items() if v['n_points_differ'] > 0}
    return dict(n_maps=len(per), identical=len(changed) == 0, maps_changed=changed,
                max_abs_diff=max(v['max_abs_diff'] for v in per.values()))

results = []
for p, d in prep.items():
    nm = names(p)
    rp = f'{P2}/receptors_pdbqt/{p}_Rplus.pdbqt'
    rs = f'{OUT}/receptors_pdbqt/{p}_Rplus_swap.pdbqt'
    rm = f'{P2}/receptors_pdbqt/{p}_Rminus.pdbqt'
    # diagnostic: own-form CCD chemistry typing
    own = d['ccd_typed_ring_types_Rplus_form']
    lines = []
    for l in open(rp):
        if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C' and l[77:79].strip() not in ('H', 'HD'):
            k = (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))
            n = nm.get(k, (None,))[0]
            if n in RINGC:
                l = l[:77] + f"{own[n]:<2}" + l[79:]
        lines.append(l)
    rc = f'{OUT}/receptors_pdbqt/{p}_Rplus_ccdchem_diagnostic.pdbqt'
    open(rc, 'w').writelines(lines)
    # diagnostic: explicit C4N hydrogens of swapped form
    m_lines = [l for l in open(f"{OUT}/ccd_typed_cofactors/{p}_{d['cofactor_Rplus_swap']}_swap_form_ccd.pdbqt") if l.startswith(('ATOM', 'HETATM'))]
    heavy = []
    for l in m_lines:
        if l[77:79].strip() not in ('H', 'HD'):
            k = (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))
            heavy.append((nm[k][0], np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    c4h = []
    for l in m_lines:
        if l[77:79].strip() in ('H', 'HD'):
            x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            par = min(heavy, key=lambda t: np.linalg.norm(t[1] - x))[0]
            if par == 'C4N':
                c4h.append(l[:21] + 'C' + l[22:17 + 99] if False else l)
    ex = open(rs).read().splitlines(True)
    for l in c4h:
        ex.append('ATOM  ' + l[6:21] + 'C' + l[22:])
    re_ = f'{OUT}/receptors_pdbqt/{p}_Rplus_swap_explicitC4NH_diagnostic.pdbqt'
    open(re_, 'w').writelines(ex)

    M = {tag: write_maps(path, f'{MD}/{p}_{tag}') for tag, path in
         [('Rplus', rp), ('Rplus_swap', rs), ('Rminus', rm), ('Rplus_ccdchem', rc), ('Rplus_swap_explicitC4NH', re_)]}
    rec = dict(pdb_id=p, target=d['target'], cofactor_Rplus=d['cofactor_Rplus'], cofactor_swap=d['cofactor_Rplus_swap'],
               n_explicit_C4N_H_added=len(c4h),
               explicit_C4N_H_types=[l[77:79].strip() for l in c4h],
               Rplus_vs_Rplus_swap=compare(M['Rplus'], M['Rplus_swap']),
               Rplus_vs_Rminus=compare(M['Rplus'], M['Rminus']),
               Rplus_swap_vs_Rminus=compare(M['Rplus_swap'], M['Rminus']),
               Rplus_vs_Rplus_ccdchem_own_form=compare(M['Rplus'], M['Rplus_ccdchem']),
               Rplus_swap_vs_explicitC4NH=compare(M['Rplus_swap'], M['Rplus_swap_explicitC4NH']),
               receptor_files_identical_except_resname=None)
    a = [l[:17] + l[20:] for l in open(rp) if l.startswith(('ATOM', 'HETATM'))]
    b = [l[:17] + l[20:] for l in open(rs) if l.startswith(('ATOM', 'HETATM'))]
    rec['receptor_atom_records_identical_except_resname'] = a == b
    results.append(rec)
    print(p, d['cofactor_Rplus'], '->', d['cofactor_Rplus_swap'],
          '| swap identical:', rec['Rplus_vs_Rplus_swap']['identical'], rec['Rplus_vs_Rplus_swap']['max_abs_diff'],
          '| R- maxdiff:', rec['Rplus_vs_Rminus']['max_abs_diff'],
          '| own-form ccdchem identical:', rec['Rplus_vs_Rplus_ccdchem_own_form']['identical'],
          '| explicit C4N H', len(c4h), [l[77:79].strip() for l in c4h], 'identical:', rec['Rplus_swap_vs_explicitC4NH']['identical'],
          '| records identical except resname:', rec['receptor_atom_records_identical_except_resname'], flush=True)

json.dump(results, open(f'{OUT}/logs/vina_map_diff_check.json', 'w'), indent=2)
print('swap identical count', sum(r['Rplus_vs_Rplus_swap']['identical'] for r in results), '/', len(results))
