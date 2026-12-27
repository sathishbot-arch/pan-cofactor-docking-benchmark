import json, gemmi, os, math
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from collections import defaultdict
d=json.load(open('structures/pdb_candidates_live.json'))
ccd={c['chem_comp']['id']:c for c in json.load(open('structures/ccd_descriptors.json'))}
def scaf(cid):
    desc=ccd[cid].get('rcsb_chem_comp_descriptor') or {}
    s=desc.get('SMILES')
    if not s: return None,None,None
    m=Chem.MolFromSmiles(s)
    if m is None: return s,None,None
    try:
        sc=MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    except Exception: sc=None
    return s, sc, Chem.MolToInchiKey(m)
COF={'mtb_inha':{'NAD','NAI'},'human_dhfr':{'NDP','NAP'},'ecoli_dhfr':{'NDP','NAP'},'human_ido1':{'HEM'}}
rows=[]
for tk in d:
  for x in d[tk]:
    p=x['pdb']
    st=gemmi.read_structure(f'structures/candidates/{tk}/{p}.cif')
    st.setup_entities()
    model=st[0]
    # covalent connections involving ligands
    cov=[]
    for c in st.connections:
        if c.type in (gemmi.ConnectionType.Covale, gemmi.ConnectionType.MetalC):
            a,b=c.partner1,c.partner2
            cov.append((c.type.name,a.chain_name,a.res_id.name,a.atom_name,b.chain_name,b.res_id.name,b.atom_name))
    # residues
    ligres=defaultdict(list)
    for ch in model:
        for res in ch:
            if res.het_flag=='H' or res.name in x['ligs']:
                if res.name in ('HOH','DOD'): continue
                ligres[res.name].append((ch.name,str(res.seqid),res))
    info={}
    for name,lst in ligres.items():
        comps=[]
        for chn,seq,res in lst:
            heavy=[a for a in res if a.element.name!='H']
            occ=[a.occ for a in heavy]
            comps.append(dict(chain=chn,seq=seq,n_heavy=len(heavy),min_occ=min(occ) if occ else None, altlocs=sorted({a.altloc for a in heavy if a.altloc})))
        info[name]=comps
    # expected heavy atoms from CCD
    exp={}
    for name in ligres:
        try:
            cc=gemmi.find_tabulated_residue(name)
        except Exception:
            cc=None
    # distance inhibitor to cofactor
    dists={}
    cofs=[n for n in ligres if n in COF[tk]]
    for inh in x['inh']:
        best=None
        for cn,cs,cres in ligres.get(inh,[]):
            for cofn in cofs:
                for fn,fs,fres in ligres[cofn]:
                    for a in cres:
                        if a.element.name=='H': continue
                        for b in fres:
                            if b.element.name=='H': continue
                            dd=a.pos.dist(b.pos)
                            if best is None or dd<best[0]:
                                best=(dd,cofn,fn.chain_name if hasattr(fn,'chain_name') else '', b.name, b.element.name, a.name)
        dists[inh]=best
    inhcov=[c for c in cov if c[2] in x['inh'] or c[5] in x['inh']]
    cofcov=[c for c in cov if c[2] in COF[tk] or c[5] in COF[tk]]
    rows.append(dict(target=tk,pdb=p,res=x['res'],inh=x['inh'],cofs=cofs,ligs=x['ligs'],mut=x['mut'],
        instances={n:info[n] for n in info},
        scaffolds={i:scaf(i) for i in x['inh']},
        min_dist={k:(round(v[0],2),v[1],v[3],v[4],v[5]) if v else None for k,v in dists.items()},
        inh_covalent=inhcov, cof_links=cofcov, title=x['title']))
json.dump(rows,open('structures/candidate_analysis.json','w'),indent=1,default=str)
print(len(rows))
