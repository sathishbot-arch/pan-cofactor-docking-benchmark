import requests, json, time, os
from concurrent.futures import ThreadPoolExecutor
B='https://www.ebi.ac.uk/chembl/api/data'
S=requests.Session()
def get(url, params):
    for k in range(6):
        try:
            r=S.get(url,params=params,timeout=180)
            if r.status_code==200: return r.json()
            print('status',r.status_code,r.text[:200],flush=True)
        except Exception as ex:
            print('err',ex,flush=True)
        time.sleep(2*(k+1))
    raise RuntimeError('failed '+url)
def fetch_all(endpoint, params, key):
    p=dict(params); p['limit']=1000; p['offset']=0
    d=get(B+endpoint,p); acts=d[key]; total=d['page_meta']['total_count']
    offs=list(range(1000,total,1000))
    def one(o):
        q=dict(p); q['offset']=o; return get(B+endpoint,q)[key]
    with ThreadPoolExecutor(6) as ex:
        for a in ex.map(one, offs): acts+=a
    assert len(acts)==total,(len(acts),total)
    return acts
def batch(endpoint, key, field, ids, extra, chunk=40):
    ids=sorted(set(ids)); chunks=[ids[i:i+chunk] for i in range(0,len(ids),chunk)]
    def one(ch):
        p=dict(extra); p[field+'__in']=','.join(ch)
        return fetch_all(endpoint,p,key)
    out=[]
    with ThreadPoolExecutor(6) as ex:
        for a in ex.map(one,chunks): out+=a
    return out
status=get(B+'/status.json',{})
print(status,flush=True)
T={'mtb_inha':'CHEMBL1849','human_dhfr':'CHEMBL202','ecoli_dhfr':'CHEMBL1809','human_ido1':'CHEMBL4685'}
raw={'status':status}
t0=time.time()
for tk,cid in T.items():
    bio=fetch_all('/activity.json',{'target_chembl_id':cid,'standard_type__in':'IC50,Ki','standard_units':'nM'},'activities')
    raw[tk]={'chembl_id':cid,'biochem_all_assay_types':bio}
    parents=sorted({a['parent_molecule_chembl_id'] or a['molecule_chembl_id'] for a in bio if a['assay_type']=='B' and a['standard_value'] not in (None,'')})
    raw[tk]['biochem_parents']=parents
    print(tk,'bio records',len(bio),'parents',len(parents),round(time.time()-t0),flush=True)
    if tk in ('mtb_inha','ecoli_dhfr'):
        mic=batch('/activity.json','activities','parent_molecule_chembl_id',parents,{'standard_type':'MIC'})
        raw[tk]['mic_records']=mic
        print(tk,'MIC records',len(mic),round(time.time()-t0),flush=True)
    else:
        fa=batch('/activity.json','activities','parent_molecule_chembl_id',parents,{'assay_type':'F','standard_type__in':'IC50,GI50,EC50'})
        raw[tk]['functional_records']=fa
        print(tk,'functional records',len(fa),round(time.time()-t0),flush=True)
    tids=sorted({a['target_chembl_id'] for k in ('mic_records','functional_records') for a in raw[tk].get(k,[]) if a['target_chembl_id']})
    tg=batch('/target.json','targets','target_chembl_id',tids,{},chunk=40) if tids else []
    raw[tk]['paired_targets']=tg
    mols=batch('/molecule.json','molecules','molecule_chembl_id',parents,{},chunk=40)
    raw[tk]['molecules']=mols
    print(tk,'targets',len(tg),'molecules',len(mols),round(time.time()-t0),flush=True)
    json.dump(raw,open('datasets/raw/chembl37_raw.json','w'))
print('done',round(time.time()-t0))
