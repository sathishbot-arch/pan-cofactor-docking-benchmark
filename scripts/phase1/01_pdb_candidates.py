import json, requests
from collections import defaultdict
d=json.load(open('/workspace/cofactor_followup_scan/feasibility_scan.json'))
T={'mtb_inha':'Mtb_InhA','human_dhfr':'hDHFR','ecoli_dhfr':'Ecoli_DHFR','human_ido1':'IDO1'}
out={}
for tk,sk in T.items():
    p=d['targets'][sk]['pdb']
    ids=p['ids']['cofactor_plus_inhibitor']
    ents=[]
    g='''query($ids:[String!]!){ entries(entry_ids:$ids){ rcsb_id struct { title } exptl { method }
      rcsb_entry_info { resolution_combined polymer_entity_count_protein deposited_polymer_entity_instance_count }
      refine { ls_R_factor_R_free }
      nonpolymer_entities { nonpolymer_comp { chem_comp { id name formula_weight } } pdbx_entity_nonpoly { comp_id } }
      polymer_entities { rcsb_polymer_entity { pdbx_mutation } rcsb_polymer_entity_container_identifiers { reference_sequence_identifiers { database_name database_accession } } } } }'''
    r=requests.post('https://data.rcsb.org/graphql',json={'query':g,'variables':{'ids':ids}},timeout=120).json()
    if 'errors' in r: print(r['errors'])
    ents=r['data']['entries']
    rows=[]
    for e in ents:
        ligs=sorted({n['nonpolymer_comp']['chem_comp']['id'] for n in (e['nonpolymer_entities'] or [])})
        res=(e['rcsb_entry_info']['resolution_combined'] or [None])[0]
        ups=sorted({x['database_accession'] for pe in e['polymer_entities'] or [] for x in ((pe['rcsb_polymer_entity_container_identifiers'] or {}).get('reference_sequence_identifiers') or [])})
        mut=[(pe['rcsb_polymer_entity'] or {}).get('pdbx_mutation') for pe in e['polymer_entities'] or []]
        rows.append(dict(pdb=e['rcsb_id'],res=res,ligs=ligs,inh=p['per_entry'][e['rcsb_id']]['inhibitor_ligands'],title=e['struct']['title'],uniprot=ups,mut=mut,chains=e['rcsb_entry_info']['deposited_polymer_entity_instance_count']))
    rows.sort(key=lambda x:(x['res'] or 9))
    out[tk]=rows
    print('=====',tk,len(rows))
    for x in rows:
        print(x['pdb'],x['res'],'inh=',x['inh'],'all=',x['ligs'],'up=',x['uniprot'],'mut=',x['mut'],'|',x['title'][:90])
json.dump(out,open('/workspace/cofactor_pan_benchmark/structures/pdb_candidates_live.json','w'),indent=1)
