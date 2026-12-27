import os, glob
os.chdir('/workspace/cofactor_pan_benchmark/phase3_benchmark')
for f in sorted(glob.glob('docking/raw/*.jsonl')):
    print(f, sum(1 for _ in open(f)))
for cond in ['Rplus','Rminus']:
    a=open(f'docking/raw/human_ido1_{cond}.jsonl').read().splitlines()
    b=open(f'docking/backup_before_selenium/human_ido1_{cond}.jsonl').read().splitlines()
    print(cond, 'prefix_identical', a[:len(b)]==b, 'n_before', len(b), 'n_after', len(a))
    print('  tail', a[len(b):])
for f in sorted(glob.glob('docking/poses/human_ido1_TWAZFNIRSNDUNZ_*')+glob.glob('docking/poses/human_ido1_IOVBTKAYZUMLGK_*')):
    lines=open(f).read().splitlines()
    se=[l for l in lines if l.startswith(('ATOM','HETATM')) and l[77:79].strip()=='Se']
    models=sum(1 for l in lines if l.startswith('MODEL'))
    remarks=[l for l in lines if l.startswith('REMARK VINA')]
    print(f, 'models', models, 'Se_atoms', len(se), 'remarks', remarks[:3])
