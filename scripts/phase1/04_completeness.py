import json, gemmi, requests
from collections import defaultdict
d=json.load(open('structures/pdb_candidates_live.json'))
COF={'mtb_inha':{'NAD','NAI'},'human_dhfr':{'NDP','NAP'},'ecoli_dhfr':{'NDP','NAP'},'human_ido1':{'HEM'}}
# CCD ideal heavy atom counts via RCSB
ccds=sorted({c for tk in d for x in d[tk] for c in x['ligs']})
ideal={}
for c in ccds:
    try:
        doc=gemmi.cif.read(f'/tmp/ccd_{c}.cif')
    except Exception:
        doc=None
    ideal[c]=None
out=[]
for tk in d:
  for x in d[tk]:
    p=x['pdb']
    doc=gemmi.cif.read(f'structures/candidates/{tk}/{p}.cif')
    blk=doc.sole_block()
    # unobserved atoms
    unobs=defaultdict(list)
    t=blk.find(['_pdbx_unobs_or_zero_occ_atoms.auth_asym_id','_pdbx_unobs_or_zero_occ_atoms.auth_comp_id','_pdbx_unobs_or_zero_occ_atoms.auth_seq_id','_pdbx_unobs_or_zero_occ_atoms.label_atom_id','_pdbx_unobs_or_zero_occ_atoms.auth_atom_id'])
    for row in t:
        unobs[(row[0],row[1],row[2])].append(row[4] or row[3])
    # covalent links to polymer
    links=[]
    t=blk.find(['_struct_conn.conn_type_id','_struct_conn.ptnr1_label_comp_id','_struct_conn.ptnr2_label_comp_id','_struct_conn.ptnr1_auth_asym_id','_struct_conn.ptnr2_auth_asym_id','_struct_conn.ptnr1_label_atom_id','_struct_conn.ptnr2_label_atom_id'])
    for row in t:
        if row[0] in ('covale','metalc'):
            links.append(tuple(row))
    st=gemmi.read_structure(f'structures/candidates/{tk}/{p}.cif')
    m=st[0]
    # polymer chains and entity
    chains=[]
    for ch in m:
        poly=[r for r in ch if r.het_flag=='A']
        if poly: chains.append((ch.name,len(poly)))
    liginfo=[]
    for ch in m:
        for res in ch:
            if res.name in x['inh'] or res.name in COF[tk]:
                heavy=[a for a in res if a.element.name!='H' and (a.altloc in ('\0',' ','','A'))]
                names={a.name for a in heavy}
                liginfo.append((res.name,ch.name,str(res.seqid),len(names)))
    prot_links=[l for l in links if (l[1] in x['inh'] or l[2] in x['inh'])]
    out.append(dict(target=tk,pdb=p,chains=chains,liginfo=liginfo,unobs={f'{k[0]}|{k[1]}|{k[2]}':v for k,v in unobs.items() if k[1] in x['inh'] or k[1] in COF[tk]},inh_links=prot_links))
json.dump(out,open('structures/candidate_completeness.json','w'),indent=1)
with open('structures/candidate_completeness.txt','w') as f:
  cur=None
  for o in out:
    if o['target']!=cur:
        cur=o['target']; f.write('===== '+cur+'\n')
    f.write(f"{o['pdb']} chains={o['chains']} lig={o['liginfo']} unobs={o['unobs']} links={o['inh_links']}\n")
print('ok')
