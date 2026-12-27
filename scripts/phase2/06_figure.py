#!/usr/bin/env python
"""Phase 2 summary figure (3 panels), seed 42 primary results."""
import csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = '/workspace/cofactor_pan_benchmark/phase2_redocking'
rows = list(csv.DictReader(open(f'{OUT}/phase2_redocking_results.csv')))
S = json.load(open(f'{OUT}/phase2_summary.json'))
for r in rows:
    for k in list(r):
        if r[k] in ('True', 'False'):
            r[k] = r[k] == 'True'
        else:
            try:
                r[k] = float(r[k])
            except (ValueError, TypeError):
                pass

targets = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr', 'human_ido1']
labels = {'mtb_inha': 'Mtb InhA\n(NAD)', 'human_dhfr': 'Human DHFR\n(NADPH)',
          'ecoli_dhfr': 'E. coli DHFR\n(NADP(H))', 'human_ido1': 'Human IDO1\n(heme)'}
C_PLUS = '#1f5fa8'
C_MINUS = '#d1662a'

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'font.family': 'DejaVu Sans'})
fig = plt.figure(figsize=(15.5, 5.4), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 0.8, 1.05], wspace=0.32)

# ---------------- Panel A ----------------
ax = fig.add_subplot(gs[0])
xpos = {}
x = 0
ticks, ticklabels = [], []
for t in targets:
    grp = [r for r in rows if r['target'] == t]
    start = x
    for r in grp:
        xpos[r['pdb_id']] = x
        is_ctrl = r['pdb_id'] == '5WHR'
        ax.plot([x - 0.16, x + 0.16], [r['Rplus_top1_rmsd'], r['Rminus_top1_rmsd']], color='#9a9a9a', lw=0.9, zorder=1)
        ax.scatter([x - 0.16], [r['Rplus_top1_rmsd']], s=42, color=C_PLUS, zorder=3,
                   marker='D' if is_ctrl else 'o', edgecolor='black' if is_ctrl else 'none', linewidth=0.8)
        ax.scatter([x + 0.16], [r['Rminus_top1_rmsd']], s=42, color=C_MINUS, zorder=3,
                   marker='D' if is_ctrl else 'o', edgecolor='black' if is_ctrl else 'none', linewidth=0.8)
        ax.text(x, -0.075, r['pdb_id'], rotation=90, ha='center', va='top', fontsize=7,
                transform=ax.get_xaxis_transform(), fontweight='bold' if is_ctrl else 'normal')
        x += 1
    ticks.append((start + x - 1) / 2)
    ticklabels.append(labels[t])
    x += 0.8
    if t != targets[-1]:
        ax.axvline(x - 0.9, color='#dddddd', lw=0.8, zorder=0)
ax.axhline(2.0, color='black', ls='--', lw=1.0, zorder=2)
ax.text(x - 1.0, 2.15, '2.0 Å', ha='right', va='bottom', fontsize=8)
ax.set_xticks(ticks)
ax.set_xticklabels(ticklabels, fontsize=8.5)
ax.tick_params(axis='x', pad=34, length=0)
ax.set_xlim(-0.7, x - 1.1)
ax.set_ylabel('Top-1 pose RMSD to crystal ligand (Å)')
ax.set_ylim(0, max(max(r['Rplus_top1_rmsd'], r['Rminus_top1_rmsd']) for r in rows) + 1.2)
g = S['pooled']
ax.set_title(f"A   Native redocking, top-1 pose (seed 42)\npooled n=24: median {g['Rplus_top1_rmsd_median']:.2f} Å (R+) vs "
             f"{g['Rminus_top1_rmsd_median']:.2f} Å (R−); Wilcoxon p = {g['wilcoxon_top1_rmsd']['p_value']:.1e}",
             loc='left', fontsize=9.5)
handles = [Line2D([], [], marker='o', ls='', color=C_PLUS, label='R+ cofactor retained'),
           Line2D([], [], marker='o', ls='', color=C_MINUS, label='R− cofactor stripped'),
           Line2D([], [], marker='D', ls='', color='white', markeredgecolor='black', label='5WHR (non-Fe-coordinating control)')]
ax.legend(handles=handles, frameon=False, fontsize=7.5, loc='upper left')

# ---------------- Panel B ----------------
ax = fig.add_subplot(gs[1])
xs = np.arange(len(targets))
w = 0.36
rp_rates = [S['per_target'][t]['Rplus_top1_invasion_rate'] * 100 for t in targets]
rm_rates = [S['per_target'][t]['Rminus_top1_invasion_rate'] * 100 for t in targets]
b1 = ax.bar(xs - w / 2, rp_rates, w, color=C_PLUS, label='R+')
b2 = ax.bar(xs + w / 2, rm_rates, w, color=C_MINUS, label='R−')
for b, t in zip(b2, targets):
    g = S['per_target'][t]
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2, f"{g['Rminus_top1_invasion_count']}/{g['n']}", ha='center', va='bottom', fontsize=8)
for b, t in zip(b1, targets):
    g = S['per_target'][t]
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2, f"{g['Rplus_top1_invasion_count']}/{g['n']}", ha='center', va='bottom', fontsize=8)
ax.set_xticks(xs)
ax.set_xticklabels([labels[t] for t in targets], fontsize=8)
ax.set_ylim(0, 118)
ax.set_ylabel('Top-1 poses invading cofactor cavity (%)')
ax.set_title(f"B   Cofactor-cavity invasion (top-1)\npooled: R+ {S['pooled']['Rplus_top1_invasion_count']}/24, "
             f"R− {S['pooled']['Rminus_top1_invasion_count']}/24",
             loc='left', fontsize=9.5)
ax.legend(frameon=False, fontsize=8, loc='upper left', ncol=2)
ax.text(0.0, -0.2, 'Invasion: ≥1 ligand heavy atom < 2.0 Å or ≥2 < 2.5 Å\nfrom any crystal cofactor heavy atom',
        transform=ax.transAxes, fontsize=7, va='top', color='#444444')

# ---------------- Panel C ----------------
ax = fig.add_subplot(gs[2])
rng = np.random.default_rng(1)
for i, t in enumerate(targets):
    grp = [r for r in rows if r['target'] == t]
    for r in grp:
        jit = rng.uniform(-0.13, 0.13)
        if r['pdb_id'] == '5WHR':
            ax.scatter([i + jit], [r['delta_Score_cof_top1']], marker='D', s=60, color='#7b2d8e', edgecolor='black', lw=0.7, zorder=4)
            ax.annotate('5WHR', (i + jit, r['delta_Score_cof_top1']), xytext=(8, 2), textcoords='offset points', fontsize=7.5, color='#7b2d8e')
        else:
            ax.scatter([i + jit], [r['delta_Score_cof_top1']], s=38, color='#3b7a57' if t != 'human_ido1' else '#c0504d', zorder=3)
    med = S['per_target'][t]['delta_Score_cof_median']
    ax.plot([i - 0.28, i + 0.28], [med, med], color='black', lw=1.6, zorder=2)
    ax.text(i, ax.get_ylim()[1], '', fontsize=1)
ax.axhline(0, color='#666666', lw=0.9, ls=':')
ax.set_xticks(xs)
ax.set_xticklabels([labels[t] for t in targets], fontsize=8)
ax.set_ylabel('ΔScore_cof = Score(R−) − Score(R+)  (kcal/mol)')
g = S['pooled']
ax.set_title(f"C   Cofactor score shift (top-1 scores)\npooled median {g['delta_Score_cof_median']:+.2f} kcal/mol; "
             f"Wilcoxon p = {g['wilcoxon_scores_Rplus_vs_Rminus']['p_value']:.3f}", loc='left', fontsize=9.5)
vals = [r['delta_Score_cof_top1'] for r in rows]
ax.set_ylim(min(vals) - 0.5, max(vals) + 0.6)
ax.text(0.0, -0.2, 'Black bars: per-target median. Positive ΔScore_cof: R+ scores more\nfavourable than R−; negative: R− scores more favourable than R+',
        transform=ax.transAxes, fontsize=7, va='top', color='#444444')

fig.savefig(f'{OUT}/phase2_redocking_summary.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}/phase2_redocking_summary.pdf', bbox_inches='tight')
print('saved')
