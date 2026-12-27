#!/usr/bin/env python
"""Phase 2 receptor preparation (R+ cofactor-retained, R- cofactor-stripped).

Parsing: gemmi reads each mmCIF. Only author chain A is kept.
Altlocs: per residue, the altloc with the highest mean occupancy is kept
(ties -> alphabetically first); atoms with no altloc are always kept.
Crystal hydrogens are removed; waters, ions, buffers, and the co-crystallized
inhibitor are removed. The chain-A cofactor is kept for R+.
Tagging: cofactor -> chain 'C', everything else -> chain 'A', so the cofactor
can be identified after Open Babel (which renames HETATM residues to UNK/UNL).
Hydrogens: Open Babel 3.1.0 adds hydrogens at pH 7.4 (-p 7.4) and writes a rigid
PDBQT (-xr). R- is produced by deleting the cofactor heavy atoms (chain C) and
the polar hydrogens attached to cofactor O/N/S from the R+ PDBQT, so R+ and R-
share exactly the same protein heavy atoms, hydrogens and protonation.
"""
import csv, json, subprocess, collections, math, os, sys
import gemmi

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase2_redocking'
OBABEL = f'{BASE}/py_env/bin/obabel'
for d in ['receptors_pdb', 'receptors_pdbqt', 'logs']:
    os.makedirs(f'{OUT}/{d}', exist_ok=True)

def is_protein_res(res):
    info = gemmi.find_tabulated_residue(res.name)
    return bool(info and info.is_amino_acid())

def select_altlocs(residue):
    """Return (kept_altloc or None, log dict) for a residue."""
    occ = collections.defaultdict(list)
    for a in residue:
        if a.altloc not in ('\x00', ' '):
            occ[a.altloc].append(a.occ)
    if not occ:
        return None, None
    means = {k: sum(v) / len(v) for k, v in occ.items()}
    best = sorted(means, key=lambda k: (-means[k], k))[0]
    return best, {k: round(v, 3) for k, v in means.items()}

def clone_residue_selected(res, keep_alt, new_chain_label):
    nr = gemmi.Residue()
    nr.name = res.name
    nr.seqid = res.seqid
    nr.het_flag = res.het_flag
    for a in res:
        if a.is_hydrogen():
            continue
        if a.altloc not in ('\x00', ' ') and keep_alt is not None and a.altloc != keep_alt:
            continue
        na = gemmi.Atom()
        na.name = a.name
        na.element = a.element
        na.pos = a.pos
        na.occ = 1.0
        na.b_iso = a.b_iso
        na.altloc = '\x00'
        nr.add_atom(na)
    return nr

def write_pdb(residues_with_chain, path):
    st = gemmi.Structure()
    st.add_model(gemmi.Model('1'))
    chains = {}
    for ch_label, res in residues_with_chain:
        if ch_label not in chains:
            chains[ch_label] = gemmi.Chain(ch_label)
        chains[ch_label].add_residue(res)
    for k in sorted(chains):
        st[0].add_chain(chains[k])
    st.write_pdb(path)

def read_pdbqt(path):
    recs = []
    for line in open(path):
        if line.startswith(('ATOM', 'HETATM')):
            recs.append(dict(line=line.rstrip('\n'), name=line[12:16].strip(), res=line[17:20].strip(),
                             chain=line[21], num=line[22:26].strip(),
                             xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
                             type=line[77:79].strip()))
    return recs

def dist(a, b):
    return math.dist(a, b)

rows = list(csv.DictReader(open(f'{BASE}/structures/selected_structures.csv')))
prep_log = []
for r in rows:
    t, p, cof, lig = r['target'], r['pdb_id'], r['cofactor_ccd'], r['inhibitor_ccd']
    st = gemmi.read_structure(f'{BASE}/structures/{t}/{p}.cif')
    model = st[0]
    chain = model['A']
    log = dict(target=t, pdb_id=p, cofactor=cof, inhibitor=lig)
    protein, cofres = [], []
    removed = collections.Counter()
    altlog = {}
    crystal_H_removed = 0
    for res in chain:
        if res.name in ('HOH', 'DOD'):
            removed['HOH'] += 1
            continue
        if is_protein_res(res):
            keep, info = select_altlocs(res)
            if info:
                altlog[f'{res.name}{res.seqid}'] = dict(occ=info, kept=keep)
            crystal_H_removed += sum(a.is_hydrogen() for a in res)
            protein.append(clone_residue_selected(res, keep, 'A'))
        elif res.name == cof:
            keep, info = select_altlocs(res)
            if info:
                altlog[f'{res.name}{res.seqid}'] = dict(occ=info, kept=keep)
            crystal_H_removed += sum(a.is_hydrogen() for a in res)
            cofres.append(clone_residue_selected(res, keep, 'C'))
        else:
            removed[res.name] += 1
    assert len(cofres) == 1, (p, len(cofres))
    log['removed_nonpolymer_chainA'] = dict(removed)
    log['crystal_hydrogens_removed'] = crystal_H_removed
    log['altloc_decisions'] = altlog
    log['protein_residues_chainA'] = len(protein)
    log['modified_residues_kept'] = sorted({res.name for res in protein if res.name not in
        ('ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL')})
    cof_heavy_in = sum(1 for a in cofres[0] if not a.is_hydrogen())
    prot_heavy_in = sum(1 for res in protein for a in res if not a.is_hydrogen())
    log['cofactor_heavy_atoms_input'] = cof_heavy_in
    log['protein_heavy_atoms_input'] = prot_heavy_in

    tagged = [('A', res) for res in protein] + [('C', cofres[0])]
    pdb_in = f'{OUT}/receptors_pdb/{p}_Rplus_input.pdb'
    write_pdb(tagged, pdb_in)
    raw_qt = f'{OUT}/receptors_pdbqt/{p}_Rplus_obabel_raw.pdbqt'
    proc = subprocess.run([OBABEL, pdb_in, '-O', raw_qt, '-xr', '-p', '7.4'], capture_output=True, text=True)
    log['obabel_cmd'] = f'obabel {os.path.basename(pdb_in)} -O {os.path.basename(raw_qt)} -xr -p 7.4'
    log['obabel_stderr'] = proc.stderr.strip()

    # input heavy-atom coordinate map
    inp = {}
    for line in open(pdb_in):
        if line.startswith(('ATOM', 'HETATM')):
            k = (round(float(line[30:38]), 3), round(float(line[38:46]), 3), round(float(line[46:54]), 3))
            inp[k] = (line[21], line[17:20].strip(), line[22:26].strip(), line[12:16].strip())
    recs = read_pdbqt(raw_qt)
    cof_heavy_xyz = []
    prot_heavy_out = 0
    cof_heavy_out = 0
    unmatched_heavy = []
    for rc in recs:
        if rc['type'] in ('HD', 'H'):
            continue
        k = tuple(round(x, 3) for x in rc['xyz'])
        src = inp.get(k)
        if src is None:
            unmatched_heavy.append(rc['line'])
            continue
        if src[0] == 'C':
            cof_heavy_out += 1
            cof_heavy_xyz.append((rc, src))
        else:
            prot_heavy_out += 1
    log['unmatched_output_heavy_atoms'] = unmatched_heavy
    log['protein_heavy_atoms_pdbqt'] = prot_heavy_out
    log['cofactor_heavy_atoms_pdbqt'] = cof_heavy_out

    # classify hydrogens: cofactor H if nearest heavy atom (within 1.25 A) is a cofactor heavy atom
    heavy = [rc for rc in recs if rc['type'] not in ('HD', 'H')]
    heavy_src = []
    for rc in heavy:
        k = tuple(round(x, 3) for x in rc['xyz'])
        heavy_src.append(inp.get(k, (None,))[0])
    cof_H = set()
    hyd_unassigned = 0
    for i, rc in enumerate(recs):
        if rc['type'] in ('HD', 'H'):
            best, bd = None, 9e9
            for j, h in enumerate(heavy):
                d = dist(rc['xyz'], h['xyz'])
                if d < bd:
                    bd, best = d, j
            if bd <= 1.30:
                if heavy_src[best] == 'C':
                    cof_H.add(i)
            else:
                hyd_unassigned += 1
    log['hydrogens_total_pdbqt'] = sum(1 for rc in recs if rc['type'] in ('HD', 'H'))
    log['cofactor_hydrogens_pdbqt'] = len(cof_H)
    log['hydrogens_without_parent_within_1.30A'] = hyd_unassigned

    rp_lines, rm_lines = [], []
    cof_types = collections.Counter()
    fe_lines = []
    for i, rc in enumerate(recs):
        k = tuple(round(x, 3) for x in rc['xyz'])
        src = inp.get(k)
        is_cof = (i in cof_H) or (src is not None and src[0] == 'C' and rc['type'] not in ('HD', 'H'))
        line = rc['line']
        if is_cof:
            # restore cofactor residue name and chain for traceability (columns 18-22)
            line = line[:17] + f'{cof:>3}' + ' ' + 'C' + line[22:]
            if rc['type'] not in ('HD', 'H'):
                cof_types[rc['type']] += 1
            if rc['type'] == 'Fe':
                fe_lines.append(line)
        rp_lines.append(line)
        if not is_cof:
            rm_lines.append(line)
    rp = f'{OUT}/receptors_pdbqt/{p}_Rplus.pdbqt'
    rm = f'{OUT}/receptors_pdbqt/{p}_Rminus.pdbqt'
    open(rp, 'w').write('\n'.join(rp_lines) + '\n')
    open(rm, 'w').write('\n'.join(rm_lines) + '\n')
    log['cofactor_atom_types_pdbqt'] = dict(cof_types)
    log['heme_Fe_lines'] = fe_lines
    log['Rplus_atom_records'] = len(rp_lines)
    log['Rminus_atom_records'] = len(rm_lines)
    log['Rplus_atom_types'] = dict(collections.Counter(l[77:79].strip() for l in rp_lines))
    # verify R- protein identical to R+ protein
    rp_prot = [l for l in rp_lines if l[17:20].strip() != cof]
    log['Rminus_equals_Rplus_minus_cofactor'] = (rp_prot == rm_lines)
    # verify all output chains: count distinct chain ids
    log['obabel_chain_ids_in_raw_output'] = dict(collections.Counter(rc['chain'] for rc in recs))
    prep_log.append(log)
    print(p, t, 'prot_heavy in/out', prot_heavy_in, prot_heavy_out, 'cof_heavy in/out', cof_heavy_in, cof_heavy_out,
          'cofH', len(cof_H), 'types', dict(cof_types), 'R-', len(rm_lines), 'identical', log['Rminus_equals_Rplus_minus_cofactor'],
          'unmatched', len(unmatched_heavy), 'chains', log['obabel_chain_ids_in_raw_output'], flush=True)

json.dump(prep_log, open(f'{OUT}/logs/receptor_preparation_log.json', 'w'), indent=2)
