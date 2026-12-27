import json, requests, os
from concurrent.futures import ThreadPoolExecutor
d=json.load(open('structures/pdb_candidates_live.json'))
os.makedirs('structures/candidates',exist_ok=True)
ids=[(tk,x['pdb']) for tk in d for x in d[tk]]
def dl(t):
    tk,p=t
    os.makedirs(f'structures/candidates/{tk}',exist_ok=True)
    out={}
    for ext in ['cif','pdb']:
        fn=f'structures/candidates/{tk}/{p}.{ext}'
        if os.path.exists(fn) and os.path.getsize(fn)>1000:
            out[ext]='cached'; continue
        for k in range(4):
            try:
                r=requests.get(f'https://files.rcsb.org/download/{p}.{ext}',timeout=120)
                if r.status_code==200:
                    open(fn,'wb').write(r.content); out[ext]=len(r.content); break
                out[ext]=r.status_code
            except Exception as e:
                out[ext]=str(e)
    return tk,p,out
with ThreadPoolExecutor(8) as ex:
    res=list(ex.map(dl,ids))
bad=[r for r in res if not isinstance(r[2].get('cif'),int) and r[2].get('cif')!='cached']
print('downloaded',len(res),'bad cif',bad)
print('pdb missing',[ (r[0],r[1],r[2].get('pdb')) for r in res if not isinstance(r[2].get('pdb'),int) and r[2].get('pdb')!='cached'])
# ligand CCD descriptors
ccds=sorted({c for tk in d for x in d[tk] for c in x['ligs']})
g='''query($ids:[String!]!){ chem_comps(comp_ids:$ids){ chem_comp { id name formula formula_weight type } rcsb_chem_comp_descriptor { SMILES SMILES_stereo InChIKey } } }'''
r=requests.post('https://data.rcsb.org/graphql',json={'query':g,'variables':{'ids':ccds}},timeout=120).json()
json.dump(r['data']['chem_comps'],open('structures/ccd_descriptors.json','w'),indent=1)
print('ccds',len(ccds),len(r['data']['chem_comps']))
