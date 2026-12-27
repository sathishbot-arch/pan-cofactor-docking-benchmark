#!/usr/bin/env python
"""Phase 2b summary figure: R+ vs R+_swap vs R- (seed 42 primary)."""
import csv, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = '/workspace/cofactor_pan_benchmark/phase2b_redox_swap'
rows = list(csv.DictReader(open(f'{OUT}/phase2b_redox_swap_results.csv')))
S = json.load(open(f'{OUT}/phase2b_summary.json'))
for r in rows:
    for k in list(r):
        if r[k] in ('True', 'False'):
            r[k] = r[k] == 'True'
        else:
            try:
                r[k] = float(r[k])
            except (ValueError, TypeError):
                pass

targets = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr']
labels = {'mtb_inha': 'Mtb InhA\n(NAD+ → NADH)', 'human_dhfr': 'Human DHFR\n(NADPH → NADP+)',
          'ecoli_dhfr': 'E. coli DHFR\n(NADPH → NADP+; 8DAI NADP+ → NADPH)'}
CONDS = [('Rplus', 'R+', '#1f5fa8', -0.24), ('Rplus_swap', 'R+ swap', '#2e9e6b', 0.0), ('Rminus', 'R−', '#d1662a', 0.24)]

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'DejaVu Sans'})
fig = plt.figure(figsize=(16.5, 5.8), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.45, 0.85, 1.0], wspace=0.30)

# ---------- Panel A: top-1 RMSD ----------
ax = fig.add_subplot(gs[0])
x = 0; ticks = []; ticklabels = []; xpos = {}
for t in targets:
    grp = [r for r in rows if r['target'] == t]
    start = x
    for r in grp:
        xpos[r['pdb_id']] = x
        ys = [r[f'{c}_top1_rmsd'] for c, _, _, _ in CONDS]
        ax.plot([x - 0.24, x + 0.24], [ys[0], ys[2]], color='#b5b5b5', lw=0.9, zorder=1)
        for (c, lab, col, off), y in zip(CONDS, ys):
            if c == 'Rplus_swap':
                ax.scatter([x + off], [y], s=95, facecolor='none', edgecolor=col, linewidth=1.6, zorder=4)
            else:
                ax.scatter([x + off], [y], s=40, color=col, zorder=3, edgecolor='white', linewidth=0.4)
        star = '*' if r['pdb_id'] == '8DAI' else ''
        ax.text(x, -0.07, r['pdb_id'] + star, rotation=90, ha='center', va='top', fontsize=7.5, transform=ax.get_xaxis_transform())
        x += 1
    ticks.append((start + x - 1) / 2); ticklabels.append(labels[t])
    x += 0.8
    if t != targets[-1]:
        ax.axvline(x - 0.9, color='#dddddd', lw=0.8, zorder=0)
ax.axhline(2.0, color='black', ls='--', lw=1.0, zorder=2)
ax.text(x - 1.0, 2.12, '2.0 Å', ha='right', va='bottom', fontsize=8)
ax.set_xticks(ticks); ax.set_xticklabels(ticklabels, fontsize=8.5)
ax.tick_params(axis='x', pad=52)
ax.set_ylabel('Top-1 pose RMSD to crystal (Å)')
ax.set_ylim(0, max(r[f'{c}_top1_rmsd'] for r in rows for c, _, _, _ in CONDS) + 1.2)
g = S['pooled']
ax.set_title(f"A   Top-1 redocking RMSD, seed 42 (n = 18)\n"
             f"medians: R+ {g['Rplus']['top1_rmsd_median']:.2f} Å, R+ swap {g['Rplus_swap']['top1_rmsd_median']:.2f} Å, "
             f"R− {g['Rminus']['top1_rmsd_median']:.2f} Å", loc='left', fontsize=9.5)
handles = [Line2D([], [], marker='o', ls='', color=col, label=lab, markersize=7) for c, lab, col, _ in CONDS if c != 'Rplus_swap']
handles.insert(1, Line2D([], [], marker='o', ls='', markerfacecolor='none', markeredgecolor='#2e9e6b', markeredgewidth=1.6, label='R+ swap', markersize=9))
ax.legend(handles=handles, frameon=False, loc='upper left', ncol=3, fontsize=8.5)
ax.text(0.0, -0.30, 'Open green circles (R+ swap) are centred on the R+ points: identical poses in every structure.  *8DAI: NADP+ → NADPH.',
        transform=ax.transAxes, fontsize=7.3, va='top', color='#444444')

# ---------- Panel B: success and invasion ----------
ax = fig.add_subplot(gs[1])
groups = ['pooled'] + targets
glab = ['Pooled\n(n=18)', 'Mtb InhA\n(n=6)', 'Human DHFR\n(n=6)', 'E. coli DHFR\n(n=6)']
width = 0.26
for j, (c, lab, col, _) in enumerate(CONDS):
    xs = np.arange(len(groups)) + (j - 1) * width
    succ = []
    inv = []
    for gg in groups:
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        succ.append(s[c]['top1_success_2A'] / s['n'] * 100)
        inv.append(s[c]['top1_invasion'] / s['n'] * 100)
    ax.bar(xs, succ, width=width * 0.92, color=col, label=lab, zorder=3)
    ax.bar(xs, [-v for v in inv], width=width * 0.92, color=col, alpha=0.45, hatch='///', edgecolor=col, zorder=3)
    for xx, v, gg in zip(xs, succ, groups):
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        ax.text(xx, v + 2, f"{s[c]['top1_success_2A']}", ha='center', va='bottom', fontsize=7)
    for xx, v, gg in zip(xs, inv, groups):
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        ax.text(xx, -v - 2, f"{s[c]['top1_invasion']}", ha='center', va='top', fontsize=7)
ax.axhline(0, color='black', lw=0.8)
ax.set_xticks(np.arange(len(groups))); ax.set_xticklabels(glab, fontsize=8)
ax.set_ylim(-118, 118)
ax.set_yticks([-100, -75, -50, -25, 0, 25, 50, 75, 100])
ax.set_yticklabels(['100', '75', '50', '25', '0', '25', '50', '75', '100'])
ax.set_ylabel('Structures (%)')
ax.text(0.01, 0.985, '↑ top-1 success (RMSD ≤ 2.0 Å)', transform=ax.transAxes, fontsize=7.5, va='top')
ax.text(0.01, 0.015, '↓ top-1 cofactor-cavity invasion', transform=ax.transAxes, fontsize=7.5, va='bottom')
ax.set_title('B   Success and cavity invasion\n(numbers = structure counts)', loc='left', fontsize=9.5)
ax.legend(frameon=False, fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3, borderaxespad=0)

# ---------- Panel C: score shifts ----------
ax = fig.add_subplot(gs[2])
rng = np.random.default_rng(1)
for i, t in enumerate(targets):
    grp = [r for r in rows if r['target'] == t]
    for r in grp:
        j1 = rng.uniform(-0.08, 0.08); j2 = rng.uniform(-0.08, 0.08)
        ax.scatter([i - 0.17 + j1], [r['delta_Score_redox_top1']], s=42, color='#2e9e6b', marker='o', zorder=3)
        ax.scatter([i + 0.17 + j2], [r['delta_Score_cof_top1']], s=42, color='#d1662a', marker='s', zorder=3)
    med = S['per_target'][t]['delta_Score_cof_top1_median']
    ax.plot([i + 0.17 - 0.12, i + 0.17 + 0.12], [med, med], color='black', lw=1.6, zorder=4)
    med2 = S['per_target'][t]['delta_Score_redox_top1_median']
    ax.plot([i - 0.17 - 0.12, i - 0.17 + 0.12], [med2, med2], color='black', lw=1.6, zorder=4)
ax.axhline(0, color='#666666', lw=0.9, ls=':')
ax.set_xticks(range(len(targets)))
ax.set_xticklabels(['Mtb InhA', 'Human DHFR', 'E. coli DHFR'], fontsize=8.5)
vals = [r['delta_Score_cof_top1'] for r in rows] + [r['delta_Score_redox_top1'] for r in rows]
ax.set_ylim(min(vals) - 0.6, max(vals) + 0.8)
ax.set_ylabel('Score difference (kcal/mol)')
gp = S['pooled']
ax.set_title(f"C   Score shifts (top-1 scores)\n"
             f"pooled median ΔScore_redox {gp['delta_Score_redox_top1_median']:+.2f}; "
             f"ΔScore_cof {gp['delta_Score_cof_top1_median']:+.2f} kcal/mol", loc='left', fontsize=9.5)
h = [Line2D([], [], marker='o', ls='', color='#2e9e6b', label='ΔScore_redox = Score(R+ swap) − Score(R+)'),
     Line2D([], [], marker='s', ls='', color='#d1662a', label='ΔScore_cof = Score(R−) − Score(R+)')]
ax.legend(handles=h, frameon=False, fontsize=7.8, loc='upper left')
ax.text(0.0, -0.13, 'Black bars: per-target medians. All 18 ΔScore_redox values are 0.00.',
        transform=ax.transAxes, fontsize=7.3, va='top', color='#444444')

fig.savefig(f'{OUT}/phase2b_redox_swap_summary.png', dpi=300, bbox_inches='tight')
fig.savefig(f'{OUT}/phase2b_redox_swap_summary.pdf', bbox_inches='tight')
print('saved')
