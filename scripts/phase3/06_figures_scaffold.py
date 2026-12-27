#!/usr/bin/env python
"""Phase 3 figure: H3 scaffold-split benchmark and cross-barrier delta_pActivity."""
import json, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch

sys.path.insert(0, '/workspace/cofactor_pan_benchmark/phase3_benchmark/scripts')
from check_overlaps import check

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase3_benchmark'
S = json.load(open(f'{OUT}/phase3_summary.json'))
H3 = S['H3_scaffold_benchmark']
ROWS = ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1', 'human_dhfr_cancer']
ROWLAB = {'mtb_inha': 'Mtb InhA\n(MIC)', 'ecoli_dhfr': 'E. coli DHFR\n(MIC)', 'human_dhfr': 'Human DHFR\n(all cell lines)',
          'human_ido1': 'Human IDO1\n(cellular kynurenine)', 'human_dhfr_cancer': 'Human DHFR\n(cancer subset)'}
COL = {'mtb_inha': '#0072B2', 'ecoli_dhfr': '#E69F00', 'human_dhfr': '#009E73',
       'human_ido1': '#CC79A7', 'human_dhfr_cancer': '#56B4E9'}

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.titlesize': 12.5, 'axes.labelsize': 11.5,
    'xtick.labelsize': 10.5, 'ytick.labelsize': 10.5, 'legend.fontsize': 10,
    'axes.linewidth': 0.9, 'pdf.fonttype': 42,
})

def panel_label(ax, letter, x=-0.30):
    ax.text(x, 1.05, letter, transform=ax.transAxes, fontsize=17, fontweight='bold', va='bottom', ha='left')

def heat(ax, track, model, fsets, flabels, metric, title, letter, cmap_center=None):
    M = np.full((len(ROWS), len(fsets)), np.nan)
    for i, k in enumerate(ROWS):
        block = H3[k][track]
        models = block['models']
        mm = models[model] if model in models else models['CoxGB_XGB_survival_cox']
        for j, f in enumerate(fsets):
            if f in mm:
                M[i, j] = mm[f][metric]
    if metric == 'spearman':
        norm = TwoSlopeNorm(vmin=-0.4, vcenter=0.0, vmax=0.9)
        cmap = plt.get_cmap('RdBu_r')
    else:
        norm = TwoSlopeNorm(vmin=0.35, vcenter=0.5, vmax=0.9)
        cmap = plt.get_cmap('RdBu_r')
    im = ax.imshow(M, cmap=cmap, norm=norm, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            txt = '–' if not np.isfinite(v) else f'{v:.2f}'
            dark = np.isfinite(v) and (v > 0.72 or v < -0.28)
            ax.text(j, i, txt, ha='center', va='center', fontsize=10.5,
                    color='white' if dark else '#111111')
    ax.set_xticks(range(len(fsets)))
    ax.set_xticklabels(flabels, rotation=90, ha='center', va='top')
    ax.set_yticks(range(len(ROWS)))
    ax.set_yticklabels([ROWLAB[k] for k in ROWS])
    ax.set_xticks(np.arange(-0.5, len(fsets), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ROWS), 1), minor=True)
    ax.grid(which='minor', color='white', linewidth=2)
    ax.tick_params(which='minor', length=0)
    ax.tick_params(which='major', length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(title, pad=12)
    panel_label(ax, letter)
    return im

fig = plt.figure(figsize=(20.5, 15.6))
gs = fig.add_gridspec(2, 3, left=0.095, right=0.975, top=0.885, bottom=0.12, wspace=0.62, hspace=0.62)
axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(3)]
fig.suptitle('H3   Scaffold-split benchmark of biochemical and cellular potency, and $\\Delta$pActivity across biological barriers',
             fontsize=16.5, fontweight='bold', y=0.965)
fig.text(0.5, 0.928, '5-fold Bemis–Murcko scaffold splits; shared scaffolds between train and test = 0 in every split.   '
         'Track A: exact values only.   Track B: exact + right-censored, Cox gradient boosting.',
         ha='center', va='center', fontsize=11.5)

FS_BIO = ['Rminus_score', 'Rplus_score', '2D', '2D+Rminus', '2D+Rplus', '2D+Rplus+dScore']
FL_BIO = ['R$-$ score', 'R+ score', '2D', '2D + R$-$', '2D + R+', '2D + R+ + $\\Delta$Score']
FS_CELL = FS_BIO + ['pBiochem', '2D+pBiochem']
FL_CELL = FL_BIO + ['pBiochem', '2D + pBiochem']

heat(axes[0], 'trackA_pBiochem', 'HGB', FS_BIO, FL_BIO, 'spearman',
     'Track A: biochemical pActivity\nHistGradientBoosting, Spearman $\\rho$', 'A')
heat(axes[1], 'trackA_pCellular', 'HGB', FS_CELL, FL_CELL, 'spearman',
     'Track A: cellular / MIC pActivity\nHistGradientBoosting, Spearman $\\rho$', 'B')
heat(axes[2], 'trackA_pCellular', 'Ridge', FS_CELL, FL_CELL, 'spearman',
     'Track A: cellular / MIC pActivity\nRidge regression, Spearman $\\rho$', 'C')
heat(axes[3], 'trackB_biochem', 'CoxGB', FS_BIO, FL_BIO, 'harrell_c',
     'Track B: biochemical potency\nCoxGB, Harrell C-index', 'D')
heat(axes[4], 'trackB_cellular_or_MIC', 'CoxGB', FS_CELL, FL_CELL, 'harrell_c',
     'Track B: cellular / MIC potency\nCoxGB, Harrell C-index', 'E')

# ---------------- F delta pActivity
ax = axes[5]
def endpoint_frame(t, subset=None):
    d = pd.read_csv(f'{BASE}/datasets/{t}_paired.csv')
    if t == 'human_ido1':
        d = d[d['in_on_target_cellular_kynurenine_subset'] == True].copy()
        d['cell_status_'] = d['cell_kyn_status']; d['pCell_'] = d['pCell_kynurenine']
    elif t == 'human_dhfr':
        if subset == 'cancer':
            d = d[d['in_clean_human_cancer_subset'] == True].copy()
            d['cell_status_'] = d['clean_cell_status']
            d['pCell_'] = 9.0 - np.log10(d['clean_cell_median_nM'])
        else:
            d['cell_status_'] = d['cell_status']; d['pCell_'] = d['pCell']
    else:
        d['cell_status_'] = d['mic_status']; d['pCell_'] = d['pMIC']
    return d

series, labels, colors = [], [], []
for k in ROWS:
    t = 'human_dhfr' if k == 'human_dhfr_cancer' else k
    d = endpoint_frame(t, 'cancer' if k == 'human_dhfr_cancer' else None)
    ed = d[(d.cell_status_ == 'exact') & (d.biochem_status == 'exact')]
    dp = (ed['pBiochem'] - ed['pCell_']).values
    series.append(dp)
    n = S['delta_pActivity'][k]['n_both_exact']
    assert n == len(dp), (k, n, len(dp))
    labels.append({'mtb_inha': 'Mtb\nInhA', 'ecoli_dhfr': 'E. coli\nDHFR',
                   'human_dhfr': 'Human\nDHFR', 'human_ido1': 'Human\nIDO1',
                   'human_dhfr_cancer': 'Human DHFR\ncancer'}[k] + f'\nn = {len(dp)}')
    colors.append(COL[k])

bp = ax.boxplot(series, positions=np.arange(len(series)), widths=0.55, patch_artist=True, showfliers=False,
                medianprops=dict(color='black', linewidth=1.5), whiskerprops=dict(linewidth=0.9),
                capprops=dict(linewidth=0.9), boxprops=dict(linewidth=0.8))
for patch, c in zip(bp['boxes'], colors):
    patch.set_facecolor(c); patch.set_alpha(0.55)
rng = np.random.default_rng(3)
for i, (dd, c) in enumerate(zip(series, colors)):
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(dd)), dd, s=8, color=c, alpha=0.35, linewidths=0, zorder=3)
ax.axhline(0, color='#555555', lw=0.9, ls='--', zorder=1)
ax.axhline(1, color='#999999', lw=0.8, ls=':', zorder=1)
ax.set_xticks(range(len(series)))
ax.set_xticklabels(labels, fontsize=9.6)
ax.set_ylabel('$\\Delta$pActivity = pBiochem $-$ pCellular')
ax.set_title('$\\Delta$pActivity across biological barriers\n(compounds with both endpoints exact)', pad=12)
panel_label(ax, 'F', x=-0.16)
lo, hi = ax.get_ylim()
ax.set_ylim(lo, hi + 0.6)
# median labels placed above each box, clear of whiskers
for i, k in enumerate(ROWS):
    med = S['delta_pActivity'][k]['median']
    top = np.percentile(series[i], 75)
    # place median annotation near the median line, to the right of the box
    hi_w = np.percentile(series[i], 75) + 1.5 * (np.percentile(series[i], 75) - np.percentile(series[i], 25))
    top = min(series[i].max(), hi_w)
    ax.text(i, top + 0.25, f'median {med:.2f}', ha='center', va='bottom', fontsize=8.8, color='#111111')

probs = check(fig, name='scaffold')
fig.savefig(f'{OUT}/phase3_scaffold_benchmark.png', dpi=200)
print('saved scaffold', len(probs))
