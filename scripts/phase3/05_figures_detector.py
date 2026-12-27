#!/usr/bin/env python
"""Phase 3 figure: H4 delta_Score_cof cavity-invasion detector."""
import json, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from sklearn.metrics import roc_curve, precision_recall_curve

sys.path.insert(0, '/workspace/cofactor_pan_benchmark/phase3_benchmark/scripts')
from check_overlaps import check

BASE = '/workspace/cofactor_pan_benchmark'
OUT = f'{BASE}/phase3_benchmark'
S = json.load(open(f'{OUT}/phase3_summary.json'))
TARGETS = ['mtb_inha', 'ecoli_dhfr', 'human_dhfr', 'human_ido1']
LAB = {'mtb_inha': 'Mtb InhA', 'ecoli_dhfr': 'E. coli DHFR', 'human_dhfr': 'Human DHFR',
       'human_ido1': 'Human IDO1', 'pooled': 'Pooled'}
SHORT = {'mtb_inha': 'Mtb\nInhA', 'ecoli_dhfr': 'E. coli\nDHFR', 'human_dhfr': 'Human\nDHFR',
         'human_ido1': 'Human\nIDO1', 'pooled': 'Pooled'}
COL = {'mtb_inha': '#0072B2', 'ecoli_dhfr': '#E69F00', 'human_dhfr': '#009E73',
       'human_ido1': '#CC79A7', 'pooled': '#222222'}

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.titlesize': 12.5, 'axes.labelsize': 11.5,
    'xtick.labelsize': 10.5, 'ytick.labelsize': 10.5, 'legend.fontsize': 10,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.9,
    'pdf.fonttype': 42,
})

def panel_label(ax, letter):
    ax.text(-0.15, 1.04, letter, transform=ax.transAxes, fontsize=17, fontweight='bold', va='bottom', ha='left')

dock = pd.read_csv(f'{OUT}/phase3_docking_all.csv')
ok = dock[(dock.status_Rplus == 'ok') & (dock.status_Rminus == 'ok')].copy()
H4 = S['H4_detector']
P = H4['phase2_definition_primary']
groups = TARGETS + ['pooled']

fig = plt.figure(figsize=(20.0, 14.6))
gs = fig.add_gridspec(2, 3, left=0.06, right=0.975, top=0.90, bottom=0.125, wspace=0.40, hspace=0.50)
axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(3)]
fig.suptitle('H4   $\\Delta$Score$_{cof}$ as a detector of cofactor-cavity invasion in the cofactor-stripped receptor (R$-$)',
             fontsize=16.5, fontweight='bold', y=0.975)
fig.text(0.5, 0.945, '$\\Delta$Score$_{cof}$ = Score(R$-$) $-$ Score(R+).    Invasion (primary definition): $\\geq$1 ligand heavy atom < 2.0 Å, '
         'or $\\geq$2 ligand heavy atoms < 2.5 Å, from any crystal cofactor heavy atom.',
         ha='center', va='center', fontsize=11.5)

# ---------------- A invasion rates
ax = axes[0]
defs = [('phase2_definition_primary', 'Primary (Phase 2 definition)', '#3B6EA5'),
        ('ge1_atom_lt2p0', '$\\geq$1 atom < 2.0 Å', '#8FB8DE'),
        ('ge1_atom_lt2p5', '$\\geq$1 atom < 2.5 Å', '#D9D9D9')]
x = np.arange(len(groups)); w = 0.26
for j, (tag, name, c) in enumerate(defs):
    vals = [100 * H4[tag][g]['invasion_rate'] for g in groups]
    bars = ax.bar(x + (j - 1) * w, vals, w * 0.90, color=c, edgecolor='#333333', linewidth=0.6, label=name)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.2, f'{v:.0f}', ha='center', va='bottom', fontsize=8.4, rotation=90)
ax.set_xticks(x)
ax.set_xticklabels([SHORT[g] + f'\nn = {P[g]["n"]}' for g in groups])
ax.set_ylim(0, 122); ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel('R$-$ top-1 poses invading the cofactor cavity (%)')
ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.005), ncol=3, frameon=False, handlelength=1.3,
          columnspacing=1.0, fontsize=9.2)
ax.set_title('Cavity-invasion rates in R$-$', pad=30)
rp = H4['Rplus_top1_invasion_counts']

panel_label(ax, 'A')

# ---------------- B distributions
ax = axes[1]
INV, NON = '#C0504D', '#4F81BD'
positions, data, colors, tick_pos, tick_lab = [], [], [], [], []
pos = 0.0
for g in groups:
    d = ok if g == 'pooled' else ok[ok.target == g]
    inv = d.loc[d.invasion_phase2_Rminus == 1, 'delta_score_cof'].values
    non = d.loc[d.invasion_phase2_Rminus == 0, 'delta_score_cof'].values
    positions.append(pos); data.append(inv); colors.append(INV)
    if len(non):
        positions.append(pos + 0.78); data.append(non); colors.append(NON)
        tick_pos.append(pos + 0.39)
    else:
        tick_pos.append(pos)
    tick_lab.append(SHORT[g] + f'\nn = {len(d)}')
    pos += 2.15
bp = ax.boxplot(data, positions=positions, widths=0.60, patch_artist=True, showfliers=False,
                medianprops=dict(color='black', linewidth=1.4), whiskerprops=dict(linewidth=0.9),
                capprops=dict(linewidth=0.9), boxprops=dict(linewidth=0.8))
for patch, c in zip(bp['boxes'], colors):
    patch.set_facecolor(c); patch.set_alpha(0.72)
rng = np.random.default_rng(1)
for p, dd, c in zip(positions, data, colors):
    ax.scatter(p + rng.uniform(-0.19, 0.19, len(dd)), dd, s=7, color=c, alpha=0.32, linewidths=0, zorder=3)
ax.axhline(0, color='#777777', lw=0.8, ls='--', zorder=1)
ax.set_xticks(tick_pos); ax.set_xticklabels(tick_lab)
ax.set_xlim(-0.7, pos - 2.15 + 1.5)
ax.set_ylabel('$\\Delta$Score$_{cof}$ (kcal/mol)')
lo, hi = ax.get_ylim()
ax.set_ylim(lo - 0.2, hi + 0.3)
ax.legend(handles=[Patch(facecolor=INV, alpha=0.72, edgecolor='#333333', label='Invading'),
                   Patch(facecolor=NON, alpha=0.72, edgecolor='#333333', label='Non-invading')],
          loc='upper center', bbox_to_anchor=(0.5, 0.995), ncol=2, frameon=False)
ax.set_title('$\\Delta$Score$_{cof}$ by R$-$ invasion status', pad=14)
panel_label(ax, 'B')

def curve_data(g):
    d = ok if g == 'pooled' else ok[ok.target == g]
    return d.invasion_phase2_Rminus.astype(int).values, -d.delta_score_cof.values

# ---------------- C ROC
ax = axes[2]
for g in groups:
    y, s = curve_data(g)
    if y.sum() in (0, len(y)):
        continue
    fpr, tpr, _ = roc_curve(y, s)
    auc = P[g]['roc_auc_in_empirical_direction']; ci = P[g]['roc_auc_in_empirical_direction_scaffold_boot95CI']
    ax.plot(fpr, tpr, color=COL[g], lw=2.8 if g == 'pooled' else 2.0, ls='--' if g == 'pooled' else '-',
            label=f'{LAB[g]}   {auc:.3f}  [{ci[0]:.3f}–{ci[1]:.3f}]')
ax.plot([0, 1], [0, 1], color='#999999', lw=1, ls=':')
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_xlabel('False-positive rate'); ax.set_ylabel('True-positive rate')
ax.legend(loc='lower right', frameon=True, framealpha=0.95, edgecolor='#CCCCCC',
          title='ROC-AUC  [scaffold bootstrap 95% CI]', title_fontsize=9.6, fontsize=9.6,
          handlelength=2.2, borderpad=0.7, labelspacing=0.5)
ax.set_title('ROC curves, detector score = $-\\Delta$Score$_{cof}$', pad=14)
ax.text(0.30, 0.50, 'Mtb InhA: all 144 docked\ncompounds invade, so its\nROC-AUC is undefined',
        transform=ax.transAxes, ha='left', va='top', fontsize=9.6, color='#333333')
panel_label(ax, 'C')

# ---------------- D PR
ax = axes[3]
for g in groups:
    y, s = curve_data(g)
    if y.sum() in (0, len(y)):
        continue
    prec, rec, _ = precision_recall_curve(y, s)
    ap = P[g]['pr_auc_in_empirical_direction']; ci = P[g]['pr_auc_scaffold_boot95CI']
    ax.plot(rec, prec, color=COL[g], lw=2.8 if g == 'pooled' else 2.0, ls='--' if g == 'pooled' else '-',
            label=f'{LAB[g]}   {ap:.3f}  [{ci[0]:.3f}–{ci[1]:.3f}]')
ax.set_xlim(-0.02, 1.02); ax.set_ylim(0.50, 1.03)
ax.set_xlabel('Recall'); ax.set_ylabel('Precision')
ax.legend(loc='lower left', frameon=True, framealpha=0.95, edgecolor='#CCCCCC',
          title='Average precision  [scaffold bootstrap 95% CI]', title_fontsize=9.6, fontsize=9.6,
          handlelength=2.2, borderpad=0.7, labelspacing=0.5)
base_txt = 'No-skill precision (invasion prevalence):  ' + ',   '.join(
    f"{LAB[g]} {P[g]['pr_auc_baseline_prevalence']:.3f}" for g in ['ecoli_dhfr', 'human_dhfr', 'human_ido1', 'pooled'])
ax.set_title('Precision–recall curves, detector score = $-\\Delta$Score$_{cof}$', pad=14)
panel_label(ax, 'D')

# ---------------- E LOTO
ax = axes[4]
L = H4['LOTO_primary_label']
models = [('delta_only', '$\\Delta$Score$_{cof}$ only', '#3B6EA5'),
          ('2D_only', '2D descriptors only', '#BFBFBF'),
          ('delta_plus_2D', '$\\Delta$Score$_{cof}$ + 2D', '#E8A33D')]
x = np.arange(len(TARGETS)); w = 0.26
for j, (m, name, c) in enumerate(models):
    for xi, t in zip(x + (j - 1) * w, TARGETS):
        v = L[t][m]
        if v is None:
            pass
        else:
            ax.bar(xi, v, w * 0.90, color=c, edgecolor='#333333', linewidth=0.6)
            ax.text(xi, v + 0.015, f'{v:.2f}', ha='center', va='bottom', fontsize=9.2)
ax.axhline(0.5, color='#666666', lw=0.9, ls='--', zorder=0)
ax.text(-0.48, 0.515, 'chance', ha='left', va='bottom', fontsize=9, color='#444444')
ax.set_xticks(x); ax.set_xticklabels([SHORT[t] + f'\nn = {L[t]["n_test"]}' for t in TARGETS])
ax.set_xlim(-0.55, 3.55)
ax.set_xlabel('Held-out target')
ax.set_ylim(0, 1.10); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_ylabel('ROC-AUC on the held-out target')
ax.legend(handles=[Patch(facecolor=c, edgecolor='#333333', label=n) for _, n, c in models],
          loc='lower center', bbox_to_anchor=(0.5, 1.005), ncol=3, frameon=False, columnspacing=1.1,
          handlelength=1.3, fontsize=9.4)
ax.set_title('Leave-one-target-out transfer (logistic regression)', pad=30)
ax.text(0.0, 0.04, 'undefined\n(all invade)', transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=9.0, color='#444444')
panel_label(ax, 'E')

# ---------------- F transferred threshold
ax = axes[5]
w = 0.34
for j, (key, c) in enumerate([('transferred_sensitivity', '#C0504D'), ('transferred_specificity', '#4F81BD')]):
    for xi, t in zip(x + (j - 0.5) * w, TARGETS):
        v = L[t][key]
        if v is None:
            pass
        else:
            ax.bar(xi, v, w * 0.88, color=c, edgecolor='#333333', linewidth=0.6)
            ax.text(xi, v + 0.015, f'{v:.2f}', ha='center', va='bottom', fontsize=9.2)
ax.set_xticks(x)
ax.set_xticklabels([SHORT[t] + '\n' + L[t]['transferred_rule'].replace('delta_Score_cof <= ', '$\\leq$ ') + ('\nspecificity undefined' if L[t]['transferred_specificity'] is None else '')
                    for t in TARGETS], fontsize=10)
ax.set_xlabel('Held-out target and Youden threshold fitted on the other three', labelpad=10)
ax.set_ylim(0, 1.12); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_ylabel('Performance of the transferred threshold')
ax.legend(handles=[Patch(facecolor='#C0504D', edgecolor='#333333', label='Sensitivity'),
                   Patch(facecolor='#4F81BD', edgecolor='#333333', label='Specificity')],
          loc='lower center', bbox_to_anchor=(0.5, 1.005), ncol=2, frameon=False)
ax.set_title('Transferred Youden threshold', pad=30)
panel_label(ax, 'F')

fig.text(0.06, 0.025, base_txt + '.   Panel D vertical axis starts at 0.50.   R+ top-1 invasion: 0 of 1,211 poses.', ha='left', va='bottom', fontsize=10, color='#333333')

probs = check(fig, name='detector')
fig.savefig(f'{OUT}/phase3_dscore_detector.png', dpi=200)
print('saved detector', len(probs))
