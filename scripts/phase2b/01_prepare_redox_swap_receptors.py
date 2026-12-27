#!/usr/bin/env python
"""Phase 2b / H2: opposite-redox cofactor swap receptors (R+_swap).

Starting point: the verified Phase 2 R+ receptor PDBQT of each of the 18
nicotinamide structures (same protein atoms, hydrogens, protonation and
cofactor heavy-atom coordinates).

Why not just rename the cofactor: Open Babel 3.1.0 perceives bonds of HETATM
cofactors from geometry and does not use the CCD bond orders. Its perception
makes every nicotinamide ring non-aromatic, so the Phase 2 R+ receptors carry
AutoDock type C on the nicotinamide ring carbons C2N, C3N, C4N, C5N, C6N for
oxidized NAD/NADP+ as well as for reduced NADPH, and a bare residue rename
(NAD -> NAI) leaves the PDBQT unchanged (verified in logs).

Swap procedure (bond-order aware, coordinates untouched):
  1. The cofactor heavy atoms are taken from the Phase 2 R+ input PDB (chain C).
  2. CCD bond orders of the TARGET redox form (NAI, NAP or NDP) are imposed and
     hydrogens are added by RDKit (AddHs, coordinates from geometry). This gives
     the chemically correct ring: oxidized pyridinium = aromatic ring, C4N with
     1 H; reduced 1,4-dihydronicotinamide = non-aromatic ring, C4N with 2 H.
  3. The typed cofactor is written by Open Babel 3.1.0 as rigid PDBQT (-xr).
  4. Only the nicotinamide ring records (N1N, C2N, C3N, C4N, C5N, C6N) and any
     hydrogen bonded to a ring atom are transferred into a copy of the Phase 2
     R+ PDBQT. All other cofactor atoms (adenine, phosphates, riboses, amide)
     and every protein atom stay exactly as in Phase 2 R+, so phosphate
     protonation cannot drift between conditions.
Swaps: NAD (oxidized, InhA) -> NAI (NADH); NDP (reduced, DHFR) -> NAP (NADP+);
NAP (oxidized, 8DAI) -> NDP (NADPH).
"""
import csv, json, os, subprocess, collections
import numpy as np
import gemmi
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.warning')

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase2b_redox_swap'
OB = f'{BASE}/py_env/bin/obabel'
RING = ['N1N', 'C2N', 'C3N', 'C4N', 'C5N', 'C6N']
SWAP = {'NAD': 'NAI', 'NDP': 'NAP', 'NAP': 'NDP'}
REDOX = {'NAD': 'oxidized NAD+', 'NAP': 'oxidized NADP+', 'NDP': 'reduced NADPH', 'NAI': 'reduced NADH'}
for d in ['receptors_pdbqt', 'receptors_pdb', 'logs', 'ccd_typed_cofactors']:
    os.makedirs(f'{OUT}/{d}', exist_ok=True)

def ccd_info(code):
    blk = gemmi.cif.read(f'{OUT}/ccd/{code}.cif').sole_block()
    atoms = {r[0].strip(): (r[1].strip(), r[2].strip()) for r in blk.find('_chem_comp_atom.', ['atom_id', 'type_symbol', 'charge'])}
    bonds = [(b[0].strip(), b[1].strip(), b[2].upper()) for b in blk.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order'])]
    return atoms, bonds

def ccd_ring_hydrogens(code):
    atoms, bonds = ccd_info(code)
    hs = collections.Counter()
    for a, b, o in bonds:
        if atoms[a][0] == 'H' and b in RING:
            hs[b] += 1
        if atoms[b][0] == 'H' and a in RING:
            hs[a] += 1
    return dict(hs)

def input_names(p):
    d = {}
    for l in open(f'{P2}/receptors_pdb/{p}_Rplus_input.pdb'):
        if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C':
            d[(round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))] = l[12:16].strip()
    return d

def key(l):
    return (round(float(l[30:38]), 3), round(float(l[38:46]), 3), round(float(l[46:54]), 3))

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

def build_ccd_mol(p, code, add_hs=True):
    st = gemmi.read_structure(f'{P2}/receptors_pdb/{p}_Rplus_input.pdb')
    res = list(st[0]['C'])[0]
    atoms, bonds = ccd_info(code)
    rw = Chem.RWMol(); idx = {}; pts = []
    for a in res:
        if a.is_hydrogen():
            continue
        sym, chg = atoms[a.name.strip()]
        at = Chem.Atom(sym.capitalize())
        at.SetFormalCharge(int(chg) if chg not in ('?', '.') else 0)
        at.SetProp('ccd_name', a.name.strip())
        idx[a.name.strip()] = rw.AddAtom(at)
        pts.append((a.pos.x, a.pos.y, a.pos.z))
    bt = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    for a, b, o in bonds:
        if a in idx and b in idx:
            rw.AddBond(idx[a], idx[b], bt[o])
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, q in enumerate(pts):
        conf.SetAtomPosition(i, q)
    m.AddConformer(conf)
    Chem.SanitizeMol(m)
    ring_chem = {}
    for nm in RING:
        a = m.GetAtomWithIdx(idx[nm])
        ring_chem[nm] = dict(aromatic=bool(a.GetIsAromatic()), formal_charge=int(a.GetFormalCharge()),
                             implicit_H=int(a.GetNumImplicitHs()))
    if add_hs:
        m = Chem.AddHs(m, addCoords=True)
    return m, ring_chem

def type_with_obabel(m, tag):
    sdf = f'{OUT}/ccd_typed_cofactors/{tag}.sdf'
    w = Chem.SDWriter(sdf); w.write(m); w.close()
    qt = f'{OUT}/ccd_typed_cofactors/{tag}.pdbqt'
    pr = subprocess.run([OB, sdf, '-O', qt, '-xr'], capture_output=True, text=True)
    assert pr.returncode == 0, pr.stderr
    return qt

def parent_name(h_xyz, heavy_named):
    best = min(heavy_named, key=lambda t: np.linalg.norm(t[1] - h_xyz))
    return best[0], float(np.linalg.norm(best[1] - h_xyz))

def ring_report(pdbqt_lines, names, cof_resn):
    """Ring atom types and hydrogens attached to ring atoms in a receptor PDBQT."""
    cof = [l for l in pdbqt_lines if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C']
    heavy_named = []
    ring_types = {}
    for l in cof:
        if l[77:79].strip() in ('H', 'HD'):
            continue
        nm = names.get(key(l))
        heavy_named.append((nm, xyz(l)))
        if nm in RING:
            ring_types[nm] = l[77:79].strip()
    ring_H = []
    cof_H = []
    for l in cof:
        if l[77:79].strip() in ('H', 'HD'):
            par, dd = parent_name(xyz(l), heavy_named)
            cof_H.append((par, l[77:79].strip()))
            if par in RING:
                ring_H.append((par, l[77:79].strip(), round(dd, 2)))
    return ring_types, ring_H, sorted(cof_H, key=str), len(cof)

rows = [r for r in csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')) if r['cofactor_ccd'] in SWAP]
assert len(rows) == 18, len(rows)
logs = []
for r in rows:
    t, p, cof = r['target'], r['pdb_id'], r['cofactor_ccd']
    tgt = SWAP[cof]
    names = input_names(p)
    log = dict(target=t, pdb_id=p, ligand=r['inhibitor_ccd'], cofactor_Rplus=cof, cofactor_Rplus_redox=REDOX[cof],
               cofactor_Rplus_swap=tgt, cofactor_Rplus_swap_redox=REDOX[tgt])
    rp_lines = open(f'{P2}/receptors_pdbqt/{p}_Rplus.pdbqt').read().splitlines(True)
    rt, rh, cofH, ncof = ring_report(rp_lines, names, cof)
    log['Rplus_phase2_ring_types'] = rt
    log['Rplus_phase2_ring_hydrogens_in_pdbqt'] = rh
    log['Rplus_phase2_cofactor_hydrogens'] = cofH
    log['Rplus_cofactor_records'] = ncof

    # CCD reference hydrogen counts on the ring (chemistry, before PDBQT merging)
    log['ccd_ring_H_counts_Rplus_form'] = ccd_ring_hydrogens(cof)
    log['ccd_ring_H_counts_swap_form'] = ccd_ring_hydrogens(tgt)

    # chemistry of the original form with CCD bond orders (diagnostic for Phase 2 typing)
    m_same, chem_same = build_ccd_mol(p, cof)
    log['ccd_bond_order_ring_chemistry_Rplus_form'] = chem_same
    qt_same = type_with_obabel(m_same, f'{p}_{cof}_same_form_ccd')
    # chemistry of the swapped form
    m_sw, chem_sw = build_ccd_mol(p, tgt)
    log['ccd_bond_order_ring_chemistry_swap_form'] = chem_sw
    qt_sw = type_with_obabel(m_sw, f'{p}_{tgt}_swap_form_ccd')

    # name lookup for typed cofactor: heavy atoms by coordinate -> input names; H -> parent by distance
    typed_heavy = []
    for l in open(qt_sw):
        if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() not in ('H', 'HD'):
            typed_heavy.append((names.get(key(l)), xyz(l)))
    assert all(n is not None for n, _ in typed_heavy), p
    typed_ring = {}
    typed_ring_H = []
    typed_other_H = []
    for l in open(qt_sw):
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        if l[77:79].strip() in ('H', 'HD'):
            par, dd = parent_name(xyz(l), typed_heavy)
            (typed_ring_H if par in RING else typed_other_H).append((par, l[77:79].strip(), l))
        else:
            nm = names.get(key(l))
            if nm in RING:
                typed_ring[nm] = l
    same_ring = {}
    for l in open(qt_same):
        if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() not in ('H', 'HD'):
            nm = names.get(key(l))
            if nm in RING:
                same_ring[nm] = l[77:79].strip()
    log['ccd_typed_ring_types_Rplus_form'] = same_ring
    log['ccd_typed_ring_types_swap_form'] = {nm: l[77:79].strip() for nm, l in typed_ring.items()}
    log['ccd_typed_ring_hydrogens_swap_form_pdbqt'] = [(a, b) for a, b, _ in typed_ring_H]

    # assemble R+_swap: copy of R+ with ring heavy-atom types from the swapped typing
    out = []
    replaced = []
    for l in rp_lines:
        if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C':
            if l[77:79].strip() not in ('H', 'HD'):
                nm = names.get(key(l))
                if nm in RING:
                    new_type = typed_ring[nm][77:79].strip()
                    if new_type != l[77:79].strip():
                        replaced.append((nm, l[77:79].strip(), new_type))
                    l = l[:77] + f'{new_type:<2}' + l[79:]
            l = l[:17] + f'{tgt:>3}' + l[20:]
        out.append(l)
    # ring hydrogens present in swapped typing but absent in R+ (none expected: C-H are nonpolar and merged)
    extra = [x[2] for x in typed_ring_H]
    if extra:
        # insert before END if present
        out = out + extra
    swap_path = f'{OUT}/receptors_pdbqt/{p}_Rplus_swap.pdbqt'
    open(swap_path, 'w').writelines(out)
    log['ring_type_changes_Rplus_to_Rplus_swap'] = replaced
    log['ring_hydrogens_added_from_swap_typing'] = len(extra)

    sw_lines = open(swap_path).read().splitlines(True)
    rt2, rh2, cofH2, ncof2 = ring_report(sw_lines, names, tgt)
    log['Rplus_swap_ring_types'] = rt2
    log['Rplus_swap_ring_hydrogens_in_pdbqt'] = rh2
    log['Rplus_swap_cofactor_hydrogens'] = cofH2
    log['Rplus_swap_cofactor_records'] = ncof2

    # integrity checks
    def heavy_coords(lines, cofactor_only=None):
        res = []
        for l in lines:
            if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() not in ('H', 'HD'):
                if cofactor_only is True and l[21] != 'C':
                    continue
                if cofactor_only is False and l[21] == 'C':
                    continue
                res.append(key(l))
        return res
    log['protein_heavy_coords_identical'] = heavy_coords(rp_lines, False) == heavy_coords(sw_lines, False)
    log['cofactor_heavy_coords_identical'] = heavy_coords(rp_lines, True) == heavy_coords(sw_lines, True)
    prot_rp = [l for l in rp_lines if not (l.startswith(('ATOM', 'HETATM')) and l[21] == 'C')]
    prot_sw = [l for l in sw_lines if not (l.startswith(('ATOM', 'HETATM')) and l[21] == 'C')]
    log['protein_records_byte_identical'] = prot_rp == prot_sw
    # non-ring cofactor records identical apart from residue name
    def nonring(lines):
        res = []
        for l in lines:
            if l.startswith(('ATOM', 'HETATM')) and l[21] == 'C':
                if l[77:79].strip() in ('H', 'HD') or names.get(key(l)) not in RING:
                    res.append(l[:17] + l[20:30] + l[30:])
        return res
    log['non_ring_cofactor_records_identical_except_resname'] = nonring(rp_lines) == nonring(sw_lines)
    diffs = [(i, a, b) for i, (a, b) in enumerate(zip(rp_lines, sw_lines)) if a != b]
    log['n_records_differing_Rplus_vs_Rplus_swap'] = len(diffs)
    log['record_count_equal'] = len(rp_lines) == len(sw_lines)
    log['atom_records_identical_except_resname_and_ring_type'] = all(
        a[:17] + a[20:77] == b[:17] + b[20:77] for a, b in zip(rp_lines, sw_lines))
    logs.append(log)
    print(p, t, cof, '->', tgt, '| R+ ring', rt, 'H', rh, '| swap ring', rt2, 'H', rh2,
          '| changes', replaced, '| protein identical', log['protein_records_byte_identical'],
          '| cof coords', log['cofactor_heavy_coords_identical'], '| nonring same', log['non_ring_cofactor_records_identical_except_resname'],
          '| ccd H R+', log['ccd_ring_H_counts_Rplus_form'], 'swap', log['ccd_ring_H_counts_swap_form'], flush=True)

json.dump(logs, open(f'{OUT}/logs/redox_swap_receptor_preparation_log.json', 'w'), indent=2)
print('done', len(logs))
