import pandas as pd
d=pd.read_csv('/workspace/cofactor_pan_benchmark/phase3_benchmark/phase3_docking_all.csv')
print('columns', list(d.columns))
for t,g in d.groupby('target'):
    bad=g[(g.status_Rplus!='ok')|(g.status_Rminus!='ok')]
    print(t, 'n', len(g), 'bad', len(bad))
    if len(bad):
        print(bad[['key','status_Rplus','status_Rminus']].to_string(index=False))
se=d[d.key.isin(['TWAZFNIRSNDUNZ','IOVBTKAYZUMLGK'])]
cols=[c for c in ['key','status_Rplus','status_Rminus','score_Rplus','score_Rminus','delta_score_cof','invasion_phase2_Rminus','invasion_lt2p0_Rminus','invasion_lt2p5_Rminus','min_dist_to_cofactor_Rminus','invasion_phase2_Rplus','min_dist_to_cofactor_Rplus'] if c in se.columns]
print(se[cols].to_string(index=False))
