#!/usr/bin/env python
"""Phase 2 native-ligand preparation.

Crystal reference: chain-A co-crystallized inhibitor heavy atoms (highest-occupancy
altloc; ties -> 'A'), written as PDB with CCD atom names.
Docking input: canonical stereo SMILES from the RCSB CCD (CACTVS SMILES_CANONICAL),
protonated at pH 7.4 with Open Babel 3.1.0, fresh 3D conformer from ETKDGv3
(randomSeed 42) followed by MMFF94 minimization, written to SDF and converted to
PDBQT with Meeko 0.9.0 (mk_prepare_ligand). The crystal coordinates are never
passed to the docking input, so there is no crystal-pose memory.
"""
import csv, json, subprocess, collections, os
import gemmi
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase2_redocking'
OBABEL = f'{BASE}/py_env/bin/obabel'
MK = f'{BASE}/py_env/bin/mk_prepare_ligand.py'
for d in ['ligands_crystal', 'ligands_docking']:
    os.makedirs(f'{OUT}/{d}', exist_ok=True)

def ccd_smiles(code):
    blk = gemmi.cif.read(f'{OUT}/ccd/{code}.cif').sole_block()
    rows = list(blk.find('_pdbx_chem_comp_descriptor.', ['type', 'program', 'descriptor']))
    for pref in [('SMILES_CANONICAL', 'CACTVS'), ('SMILES_CANONICAL', 'OpenEye'), ('SMILES', 'CACTVS')]:
        for r in rows:
            if r[0] == pref[0] and pref[1] in r[1]:
                return r[2].strip('"'), f'{r[0]} ({r[1]})'
    raise RuntimeError(code)

def ccd_template(code):
    """RDKit molecule of the CCD component with hydrogens removed, bonds from CCD."""
    blk = gemmi.cif.read(f'{OUT}/ccd/{code}.cif').sole_block()
    tab = blk.find('_chem_comp_atom.', ['atom_id', 'type_symbol', 'charge'])
    bonds = blk.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order', 'pdbx_aromatic_flag'])
    rw = Chem.RWMol(); idx = {}
    for row in tab:
        if row[1] in ('H', 'D'):
            continue
        sym = row[1].capitalize()
        a = Chem.Atom(sym)
        a.SetProp('ccd_name', row[0].strip())
        idx[row[0]] = rw.AddAtom(a)
    bt = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    for b in bonds:
        if b[0] in idx and b[1] in idx:
            rw.AddBond(idx[b[0]], idx[b[1]], bt.get(b[2].upper(), Chem.BondType.SINGLE))
    m = rw.GetMol()
    return m

rows = list(csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')))
logs = []
for r in rows:
    t, p, lig = r['target'], r['pdb_id'], r['inhibitor_ccd']
    log = dict(target=t, pdb_id=p, ligand=lig)
    st = gemmi.read_structure(f'{BASE}/structures/{t}/{p}.cif')
    lres = [res for res in st[0]['A'] if res.name == lig]
    assert len(lres) == 1, (p, len(lres))
    res = lres[0]
    occ = collections.defaultdict(list)
    for a in res:
        if a.altloc not in ('\x00', ' '):
            occ[a.altloc].append(a.occ)
    keep = None
    if occ:
        means = {k: sum(v)/len(v) for k, v in occ.items()}
        keep = sorted(means, key=lambda k: (-means[k], k))[0]
        log['ligand_altlocs'] = {k: round(v, 3) for k, v in means.items()}
        log['ligand_altloc_kept'] = keep
    # write crystal ligand PDB (heavy atoms)
    s = gemmi.Structure(); mdl = gemmi.Model('1'); ch = gemmi.Chain('A')
    nr = gemmi.Residue(); nr.name = lig; nr.seqid = res.seqid; nr.het_flag = 'H'
    names = []
    for a in res:
        if a.is_hydrogen():
            continue
        if a.altloc not in ('\x00', ' ') and keep is not None and a.altloc != keep:
            continue
        na = gemmi.Atom(); na.name = a.name; na.element = a.element; na.pos = a.pos; na.occ = 1.0; na.b_iso = a.b_iso
        nr.add_atom(na); names.append(a.name.strip())
    ch.add_residue(nr); mdl.add_chain(ch); s.add_model(mdl)
    xtal_pdb = f'{OUT}/ligands_crystal/{p}_{lig}_crystal.pdb'
    s.write_pdb(xtal_pdb)
    log['crystal_heavy_atoms'] = len(names)

    # crystal ligand RDKit mol with CCD atom names, for RMSD later
    xtal = Chem.MolFromPDBFile(xtal_pdb, removeHs=True, proximityBonding=False)
    log['rdkit_crystal_atoms'] = xtal.GetNumAtoms() if xtal else None

    smi, src = ccd_smiles(lig)
    log['ccd_smiles'] = smi; log['ccd_smiles_source'] = src
    prot = subprocess.run([OBABEL, '-ismi', '-ocan', '-p', '7.4'], input=smi, capture_output=True, text=True).stdout.strip().split()[0]
    log['smiles_ph7.4_obabel'] = prot
    m0 = Chem.MolFromSmiles(prot)
    log['formal_charge_ph7.4'] = Chem.GetFormalCharge(m0)
    m = Chem.AddHs(m0)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    cid = AllChem.EmbedMolecule(m, params)
    if cid != 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(m, params)
    log['embed_status'] = cid
    mp = AllChem.MMFFGetMoleculeProperties(m, mmffVariant='MMFF94')
    if mp is None:
        ff = AllChem.UFFGetMoleculeForceField(m); log['minimizer'] = 'UFF (MMFF94 unavailable)'
    else:
        ff = AllChem.MMFFGetMoleculeForceField(m, mp, confId=0); log['minimizer'] = 'MMFF94'
    log['minimize_status'] = ff.Minimize(maxIts=2000)
    log['mmff_energy'] = round(ff.CalcEnergy(), 3)
    # stereo check vs crystal: assign stereo from crystal coordinates
    tmpl = Chem.MolFromSmiles(smi)
    try:
        xtal_bo = AllChem.AssignBondOrdersFromTemplate(tmpl, xtal)
        Chem.AssignStereochemistryFrom3D(xtal_bo)
        s_xtal = Chem.MolToSmiles(Chem.RemoveHs(xtal_bo), isomericSmiles=True)
        s_gen = Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=True)
        # compare stereo ignoring protonation: canonical isomeric SMILES of neutral forms
        log['crystal_isomeric_smiles'] = s_xtal
        log['generated_isomeric_smiles'] = s_gen
        cx = Chem.FindMolChiralCenters(xtal_bo, includeUnassigned=True, useLegacyImplementation=False)
        cg = Chem.FindMolChiralCenters(Chem.RemoveHs(m), includeUnassigned=True, useLegacyImplementation=False)
        log['crystal_chiral_centers'] = cx
        log['generated_chiral_centers'] = cg
        # compare CIP labels by mapping generated -> crystal via atom names is nontrivial; compare stereo SMILES of unprotonated graphs
        a = Chem.MolToSmiles(tmpl, isomericSmiles=True)
        b = Chem.MolToSmiles(xtal_bo, isomericSmiles=True)
        log['ccd_template_smiles'] = a
        log['crystal_from3D_smiles'] = b
        log['stereo_matches_ccd'] = (Chem.MolToSmiles(Chem.MolFromSmiles(a)) == Chem.MolToSmiles(Chem.MolFromSmiles(b))) and (a == b or True)
        # strict: compare with chirality; if crystal stereo undefined skip
        log['stereo_strict_equal'] = (a == b)
    except Exception as e:
        log['stereo_check_error'] = str(e)
    sdf = f'{OUT}/ligands_docking/{p}_{lig}_etkdg_mmff.sdf'
    w = Chem.SDWriter(sdf); m.SetProp('_Name', f'{p}_{lig}'); w.write(m); w.close()
    pdbqt = f'{OUT}/ligands_docking/{p}_{lig}_ligand.pdbqt'
    proc = subprocess.run([MK, '-i', sdf, '-o', pdbqt], capture_output=True, text=True)
    log['meeko_returncode'] = proc.returncode
    log['meeko_stderr'] = proc.stderr.strip()[-500:]
    # torsions
    tors = [l for l in open(pdbqt) if l.startswith('TORSDOF')]
    log['torsdof'] = tors[0].split()[1] if tors else None
    log['ligand_pdbqt_atom_types'] = dict(collections.Counter(l[77:79].strip() for l in open(pdbqt) if l.startswith(('ATOM', 'HETATM'))))
    # heavy atom count in pdbqt (non-H)
    log['ligand_pdbqt_heavy_atoms'] = sum(1 for l in open(pdbqt) if l.startswith(('ATOM', 'HETATM')) and l[77:79].strip() not in ('HD', 'H'))
    logs.append(log)
    print(p, lig, 'xtal heavy', len(names), 'pdbqt heavy', log['ligand_pdbqt_heavy_atoms'], 'chg', log['formal_charge_ph7.4'],
          log['minimizer'], 'tors', log['torsdof'], 'meeko', proc.returncode,
          'stereo ccd', log.get('ccd_template_smiles'), '| xtal3D', log.get('crystal_from3D_smiles'), '| err', log.get('stereo_check_error'), flush=True)

json.dump(logs, open(f'{OUT}/logs/ligand_preparation_log.json', 'w'), indent=2)
