import json, gemmi, re, csv, shutil, os, hashlib
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
ccd={c['chem_comp']['id']:c for c in json.load(open('structures/ccd_descriptors.json'))}
cand=json.load(open('structures/pdb_candidates_live.json'))
SEL={
'mtb_inha':[('28IQ','A'),('5G0T','A'),('8OTM','A'),('4U0J','A'),('4D0S','A'),('4UVI','A')],
'human_dhfr':[('1KMV','A'),('1KMS','A'),('1U72','A'),('3GHW','A'),('4KEB','A'),('2W3A','A')],
'ecoli_dhfr':[('8DAI','A'),('3DAU','A'),('9KZ4','A'),('3QYL','A'),('6XG5','A'),('3QYO','A')],
'human_ido1':[('9F5R','A'),('9EW0','A'),('9ESC','A'),('7E0T','A'),('8U5I','A'),('5WHR','A')],
}
COF={'mtb_inha':{'NAD','NAI'},'human_dhfr':{'NDP','NAP'},'ecoli_dhfr':{'NDP','NAP'},'human_ido1':{'HEM'}}
NOTES={
'28IQ':'WT; diphenyl ether (4-hexyl-2-hydroxyphenoxy)benzaldehyde; NAD+',
'5G0T':'WT; DNA-encoded-library triazole carboxamide hit',
'8OTM':'WT; coumarin-triazole diphenyl ether; chain C VZI has alternate conformations, chain A single conformer',
'4U0J':'WT; pyrrolidinone carboxamide',
'4D0S':'WT; pyridazinone',
'4UVI':'WT; pyrimidine-isoxazole',
'1KMV':'WT; lipophilic pyrido[2,3-d]pyrimidine antifolate; NADPH modeled with altloc A (min occ 0.70), all 48 heavy atoms present',
'1KMS':'WT; pyrido[2,3-d]pyrimidine antifolate',
'1U72':'WT; methotrexate with NADPH',
'3GHW':'WT; thieno[2,3-d]pyrimidine antifolate',
'4KEB':'WT; propargyl-linked diaminopyrimidine; chain B has NDP only',
'2W3A':'WT; trimethoprim',
'8DAI':'WT; methopterin (10-methylfolate, folate analogue, antifolate) with NADP+; not folate or DHF itself',
'3DAU':'WT; methotrexate with NADPH',
'9KZ4':'WT; trimethoprim-tetramethylrhodamine conjugate (54 heavy atoms), included because E. coli DHFR has few distinct holo+inhibitor chemotypes',
'3QYL':'WT; 7-methyl-tetrahydroquinazoline-2,4-diamine fragment; ligand modeled in altlocs A/B (occ 0.50 each), both complete',
'6XG5':'WT; trimethoprim',
'3QYO':'WT; quinazoline-2,4-diamine fragment',
'9F5R':'WT; imidazo[1,5-a]pyrazine-triazole, Fe-coordinating (Fe-N 2.02 A)',
'9EW0':'WT; imidazo[1,5-a]pyridine, Fe-coordinating',
'9ESC':'WT; tetrahydroimidazothiazole, Fe-coordinating',
'7E0T':'WT; indazole, Fe-coordinating',
'8U5I':'WT; imidazo[5,1-a]isoindole, Fe-coordinating',
'5WHR':'WT; PF-06840003, apo-pocket/non-coordinating inhibitor (nearest heme atom 2.92 A, no Fe coordination); resolution 2.28 A (>2.2, <=2.5)',
}
def heavy_from_formula(f):
    n=0
    for el,cnt in re.findall(r'([A-Z][a-z]?)(\d*)',f):
        if el in ('H','D'): continue
        n+=int(cnt) if cnt else 1
    return n
rows=[]; verify=[]
for tk,lst in SEL.items():
    os.makedirs(f'structures/{tk}',exist_ok=True)
    for p,chain in lst:
        x=[c for c in cand[tk] if c['pdb']==p][0]
        for ext in ('cif','pdb'):
            src=f'structures/candidates/{tk}/{p}.{ext}'
            if os.path.exists(src): shutil.copy2(src,f'structures/{tk}/{p}.{ext}')
        doc=gemmi.cif.read(f'structures/{tk}/{p}.cif'); b=doc.sole_block()
        fm=dict(zip(b.find_values('_chem_comp.id'),b.find_values('_chem_comp.formula')))
        method=b.find_value('_exptl.method')
        st=gemmi.read_structure(f'structures/{tk}/{p}.cif'); m=st[0]
        inh=x['inh'][0]
        def res_on(name, ch):
            for c in m:
                if c.name!=ch: continue
                for r in c:
                    if r.name==name: return r
        ri=res_on(inh,chain)
        cof=[r.name for c in m if c.name==chain for r in c if r.name in COF[tk]]
        rc=res_on(cof[0],chain)
        def completeness(r):
            alts={}
            for a in r:
                if a.element.name in ('H','D'): continue
                k=a.altloc if a.altloc not in ('\0',' ') else ''
                alts.setdefault(k,set()).add(a.name)
            base=alts.get('',set())
            counts=[len(base|v) for k,v in alts.items() if k] or [len(base)]
            return counts, heavy_from_formula(fm[r.name]), min(a.occ for a in r if a.element.name not in ('H','D'))
        ci,ei,oi=completeness(ri); cc,ec,oc=completeness(rc)
        best=min(a.pos.dist(bb.pos) for a in ri if a.element.name!='H' for bb in rc if bb.element.name!='H')
        heavy_inh=ei
        smi=(ccd[inh].get('rcsb_chem_comp_descriptor') or {}).get('SMILES')
        mol=Chem.MolFromSmiles(smi) if smi else None
        murcko=MurckoScaffold.MurckoScaffoldSmiles(mol=mol) if mol else ''
        links=[]
        for row in b.find(['_struct_conn.conn_type_id','_struct_conn.ptnr1_label_comp_id','_struct_conn.ptnr2_label_comp_id']):
            if row[0] in ('covale',) and inh in (row[1],row[2]) and row[1]!=row[2]: links.append(tuple(row))
        metal=[tuple(row) for row in b.find(['_struct_conn.conn_type_id','_struct_conn.ptnr1_label_comp_id','_struct_conn.ptnr2_label_comp_id','_struct_conn.ptnr1_label_atom_id','_struct_conn.ptnr2_label_atom_id']) if row[0]=='metalc' and inh in (row[1],row[2])]
        mut=','.join(mm for mm in x['mut'] if mm) or 'none'
        rows.append(dict(target=tk,pdb_id=p,resolution_A=x['res'],cofactor_ccd=cof[0],inhibitor_ccd=inh,inhibitor_heavy_atoms=heavy_inh,chain=chain,
            method_notes=f"{method}; mutation: {mut}; inhibitor: {ccd[inh]['chem_comp']['name']}; Murcko scaffold: {murcko}; min inhibitor-cofactor distance {best:.2f} A; "+NOTES[p]))
        verify.append(dict(target=tk,pdb=p,inh=inh,inh_counts=ci,inh_expected=ei,inh_minocc=round(oi,2),cof=cof[0],cof_counts=cc,cof_expected=ec,cof_minocc=round(oc,2),
            min_dist=round(best,2),covale_links=links,metal_links_inh=len(metal),files=sorted(os.listdir(f'structures/{tk}')),murcko=murcko,
            complete=(all(c==ei for c in ci) and all(c==ec for c in cc))))
with open('structures/selected_structures.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['target','pdb_id','resolution_A','cofactor_ccd','inhibitor_ccd','inhibitor_heavy_atoms','chain','method_notes'])
    w.writeheader(); w.writerows(rows)
json.dump(verify,open('structures/selected_structures_verification.json','w'),indent=1)
for v in verify:
    print(v['target'],v['pdb'],v['inh'],'inh',v['inh_counts'],'/',v['inh_expected'],'occ',v['inh_minocc'],'| cof',v['cof'],v['cof_counts'],'/',v['cof_expected'],'occ',v['cof_minocc'],'| d',v['min_dist'],'| complete',v['complete'],'| covale',v['covale_links'],'| metal',v['metal_links_inh'],'|',v['murcko'])
for tk in SEL:
    print(tk, sorted(os.listdir(f'structures/{tk}')))
