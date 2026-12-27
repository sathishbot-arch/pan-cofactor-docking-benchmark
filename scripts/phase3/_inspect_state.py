import json,collections,glob,os
os.chdir('/workspace/cofactor_pan_benchmark/phase3_benchmark')
L=json.load(open('logs/ligand_preparation_log.json'))
print('prep', collections.Counter(l['status'] for l in L))
for l in L:
  if l['status']!='ok' or l['key'] in ('TWAZFNIRSNDUNZ','IOVBTKAYZUMLGK'):
    print(json.dumps(l)[:800])
print('--- checkpoints ---')
for f in sorted(glob.glob('docking/raw/*.jsonl')):
    rows=[json.loads(l) for l in open(f)]
    keys=[r['key'] for r in rows]
    errs=[r for r in rows if r.get('status')!='ok']
    print(f, 'n', len(rows), 'unique', len(set(keys)), 'errors', len(errs))
    for e in errs:
        print('  ', json.dumps(e)[:500])
    for k in ('TWAZFNIRSNDUNZ','IOVBTKAYZUMLGK'):
        if k in keys:
            print('  present', k)
