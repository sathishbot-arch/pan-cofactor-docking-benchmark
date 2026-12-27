#!/usr/bin/env python
"""Prototype: build cofactor with CCD bond orders for a chosen redox form."""
import gemmi, sys, subprocess, os
from rdkit import Chem
from rdkit.Chem import AllChem

BASE = '/workspace/cofactor_pan_benchmark'
P2 = f'{BASE}/phase2_redocking'
OUT = f'{BASE}/phase2b_redox_swap'
OB = f'{BASE}/py_env/bin/obabel'

def ccd_bonds(code):
    blk = gemmi.cif.read(f'{OUT}/ccd/{code}.cif').sole_block()
    atoms = {r[0].strip(): (r[1], r[2]) for r in blk.find('_chem_comp_atom.', ['atom_id', 'type_symbol', 'charge'])}
    bonds = [(b[0].strip(), b[1].strip(), b[2].upper(), b[3]) for b in blk.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order', 'pdbx_aromatic_flag'])]
    return atoms, bonds

def cofactor_from_input(p):
    st = gemmi.read_structure(f'{P2}/receptors_pdb/{p}_Rplus_input.pdb')
    res = list(st[0]['C'])[0]
    return res

def build(p, target_ccd, add_hs=True):
    res = cofactor_from_input(p)
    atoms, bonds = ccd_bonds(target_ccd)
    rw = Chem.RWMol(); idx = {}
    names_present = [a.name.strip() for a in res if not a.is_hydrogen()]
    missing = [n for n in names_present if n not in atoms]
    assert not missing, missing
    conf_xyz = []
    for a in res:
        if a.is_hydrogen():
            continue
        sym, chg = atoms[a.name.strip()]
        at = Chem.Atom(sym.capitalize())
        at.SetFormalCharge(int(chg))
        at.SetProp('ccd_name', a.name.strip())
        at.SetNoImplicit(False)
        idx[a.name.strip()] = rw.AddAtom(at)
        conf_xyz.append((a.pos.x, a.pos.y, a.pos.z))
    bt = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    nb = 0
    for b in bonds:
        if b[0] in idx and b[1] in idx:
            rw.AddBond(idx[b[0]], idx[b[1]], bt[b[2]]); nb += 1
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, xyz in enumerate(conf_xyz):
        conf.SetAtomPosition(i, xyz)
    m.AddConformer(conf)
    Chem.SanitizeMol(m)
    return m, idx

if __name__ == '__main__':
    for p, src, tgt in [('28IQ', 'NAD', 'NAI'), ('28IQ', 'NAD', 'NAD'), ('1KMV', 'NDP', 'NAP'), ('1KMV', 'NDP', 'NDP'), ('8DAI', 'NAP', 'NDP'), ('8DAI', 'NAP', 'NAP')]:
        m, idx = build(p, tgt)
        print('==', p, src, '->', tgt, 'atoms', m.GetNumAtoms(), 'charge', Chem.GetFormalCharge(m))
        for nm in ['N1N', 'C2N', 'C3N', 'C4N', 'C5N', 'C6N']:
            a = m.GetAtomWithIdx(idx[nm])
            print('  ', nm, 'arom', a.GetIsAromatic(), 'chg', a.GetFormalCharge(), 'implH', a.GetNumImplicitHs(), 'totH', a.GetTotalNumHs(),
                  [(b.GetOtherAtom(a).GetProp('ccd_name'), str(b.GetBondType())) for b in a.GetBonds()])
        mh = Chem.AddHs(m, addCoords=True)
        sdf = f'{OUT}/test/{p}_{tgt}_ccd.sdf'
        w = Chem.SDWriter(sdf); w.write(mh); w.close()
        qt = f'{OUT}/test/{p}_{tgt}_ccd_rdkitH.pdbqt'
        pr = subprocess.run([OB, sdf, '-O', qt, '-xr'], capture_output=True, text=True)
        qt2 = f'{OUT}/test/{p}_{tgt}_ccd_obH.pdbqt'
        pr2 = subprocess.run([OB, sdf, '-O', qt2, '-xr', '-p', '7.4'], capture_output=True, text=True)
        for q in (qt, qt2):
            lines = [l for l in open(q) if l.startswith(('ATOM', 'HETATM'))]
            print('   ', os.path.basename(q), 'records', len(lines))
            for l in lines:
                x = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
                # ring atoms
                for nm in ['N1N', 'C2N', 'C3N', 'C4N', 'C5N', 'C6N', 'C7N', 'O7N', 'N7N']:
                    pos = m.GetConformer().GetAtomPosition(idx[nm])
                    if abs(pos.x - x[0]) < 0.01 and abs(pos.y - x[1]) < 0.01 and abs(pos.z - x[2]) < 0.01:
                        print('       ', nm, l[77:79].strip(), 'chg', l[70:76].strip())
            hs = [l for l in lines if l[77:79].strip() in ('H', 'HD')]
            print('        H records', len(hs), [l[77:79].strip() for l in hs])
