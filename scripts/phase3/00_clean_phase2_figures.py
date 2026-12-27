#!/usr/bin/env python
"""Re-render Phase 2 and Phase 2b summary figures with a clean, non-overlapping layout.
Numbers are read unchanged from phase2_redocking_results.csv / phase2_summary.json and
phase2b_redox_swap_results.csv / phase2b_summary.json.
Layout changes vs the originals: wider canvas, PDB IDs as 45-degree tick labels with
extra spacing, target-group labels on a separate row well below the PDB IDs,
legends placed outside the axes, footnotes placed below all tick labels."""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, '/workspace/cofactor_pan_benchmark/phase3_benchmark/scripts')
from check_overlaps import check

BASE = '/workspace/cofactor_pan_benchmark'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'font.family': 'DejaVu Sans', 'axes.titlesize': 11})
C_PLUS, C_SWAP, C_MINUS = '#1f5fa8', '#2e9e6b', '#d1662a'

def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k in list(r):
            if r[k] in ('True', 'False'):
                r[k] = r[k] == 'True'
            else:
                try:
                    r[k] = float(r[k])
                except (ValueError, TypeError):
                    pass
    return rows

def group_positions(rows, targets, gap=1.2):
    xpos, spans, x = {}, [], 0.0
    for t in targets:
        grp = [r for r in rows if r['target'] == t]
        start = x
        for r in grp:
            xpos[r['pdb_id']] = x
            x += 1.0
        spans.append((t, start, x - 1.0))
        x += gap
    return xpos, spans, x - gap

def pdb_ticks_and_groups(ax, rows, xpos, spans, labels, suffix=None):
    ids = sorted(xpos, key=lambda p: xpos[p])
    ax.set_xticks([xpos[p] for p in ids])
    ax.set_xticklabels([p + ('*' if suffix and p in suffix else '') for p in ids], rotation=90, ha='center', va='top', fontsize=9)
    for p, lab in zip(ax.get_xticklabels(), ids):
        if p == '5WHR':
            lab.set_fontweight('bold')
    ax.tick_params(axis='x', length=3, pad=3)
    for i, (t, a, b) in enumerate(spans):
        xc = (xpos_center := (a + b) / 2)
        ax.text(xc, -0.20, labels[t], transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=10)
        if i < len(spans) - 1:
            ax.axvline(b + 0.6, color='#dddddd', lw=0.8, zorder=0)
    ax.set_xlim(min(xpos.values()) - 0.7, max(xpos.values()) + 0.7)

# =====================================================================
# Phase 2
# =====================================================================
OUT = f'{BASE}/phase2_redocking'
rows = load(f'{OUT}/phase2_redocking_results.csv')
S = json.load(open(f'{OUT}/phase2_summary.json'))
targets = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr', 'human_ido1']
labels = {'mtb_inha': 'Mtb InhA (NAD)', 'human_dhfr': 'Human DHFR (NADPH)',
          'ecoli_dhfr': 'E. coli DHFR (NADP(H))', 'human_ido1': 'Human IDO1 (heme)'}
short = {'mtb_inha': 'Mtb\nInhA\n(NAD)', 'human_dhfr': 'Human\nDHFR\n(NADPH)',
         'ecoli_dhfr': 'E. coli\nDHFR\n(NADP(H))', 'human_ido1': 'Human\nIDO1\n(heme)'}

fig = plt.figure(figsize=(20, 8.4), dpi=200)
gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 0.95, 1.05], wspace=0.30, left=0.05, right=0.985, top=0.80, bottom=0.27)

# Panel A
ax = fig.add_subplot(gs[0])
xpos, spans, _ = group_positions(rows, targets)
for r in rows:
    x = xpos[r['pdb_id']]; ctrl = r['pdb_id'] == '5WHR'
    ax.plot([x - 0.18, x + 0.18], [r['Rplus_top1_rmsd'], r['Rminus_top1_rmsd']], color='#9a9a9a', lw=0.9, zorder=1)
    for off, k, col in [(-0.18, 'Rplus_top1_rmsd', C_PLUS), (0.18, 'Rminus_top1_rmsd', C_MINUS)]:
        ax.scatter([x + off], [r[k]], s=48, color=col, zorder=3, marker='D' if ctrl else 'o',
                   edgecolor='black' if ctrl else 'none', linewidth=0.8)
pdb_ticks_and_groups(ax, rows, xpos, spans, labels)
ymax = max(max(r['Rplus_top1_rmsd'], r['Rminus_top1_rmsd']) for r in rows)
ax.set_ylim(0, ymax + 1.0)
ax.axhline(2.0, color='black', ls='--', lw=1.0, zorder=2)
ax.set_ylabel('Top-1 pose RMSD to crystal ligand (Å)')
g = S['pooled']
ax.set_title(f"A   Native redocking, top-1 pose (seed 42)\npooled n = 24: median {g['Rplus_top1_rmsd_median']:.2f} Å (R+) vs "
             f"{g['Rminus_top1_rmsd_median']:.2f} Å (R−); Wilcoxon p = {g['wilcoxon_top1_rmsd']['p_value']:.1e}", loc='left')
handles = [Line2D([], [], marker='o', ls='', color=C_PLUS, label='R+ cofactor retained'),
           Line2D([], [], marker='o', ls='', color=C_MINUS, label='R− cofactor stripped'),
           Line2D([], [], marker='D', ls='', color='white', markeredgecolor='black', label='5WHR (non-Fe-coordinating control)'),
           Line2D([], [], ls='--', color='black', label='dashed line: 2.0 Å success threshold')]
ax.legend(handles=handles, frameon=False, fontsize=9.5, loc='lower left', bbox_to_anchor=(0.0, 1.13), ncol=3, borderaxespad=0)

# Panel B
ax = fig.add_subplot(gs[1])
xs = np.arange(len(targets)); w = 0.36
rp = [S['per_target'][t]['Rplus_top1_invasion_rate'] * 100 for t in targets]
rm = [S['per_target'][t]['Rminus_top1_invasion_rate'] * 100 for t in targets]
b1 = ax.bar(xs - w / 2, rp, w, color=C_PLUS, label='R+')
b2 = ax.bar(xs + w / 2, rm, w, color=C_MINUS, label='R−')
for bars, key in [(b1, 'Rplus_top1_invasion_count'), (b2, 'Rminus_top1_invasion_count')]:
    for b, t in zip(bars, targets):
        gg = S['per_target'][t]
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 2.5, f"{gg[key]}/{gg['n']}", ha='center', va='bottom', fontsize=9)
ax.set_xticks(xs); ax.set_xticklabels([short[t] for t in targets], fontsize=9.5)
ax.set_ylim(0, 125); ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel('Top-1 poses invading cofactor cavity (%)')
ax.set_title(f"B   Cofactor-cavity invasion (top-1)\npooled: R+ {S['pooled']['Rplus_top1_invasion_count']}/24, "
             f"R− {S['pooled']['Rminus_top1_invasion_count']}/24", loc='left')
ax.legend(frameon=False, fontsize=9.5, loc='lower left', bbox_to_anchor=(0.0, 1.13), ncol=2, borderaxespad=0)
ax.text(0.0, -0.17, 'Invasion: ≥1 ligand heavy atom < 2.0 Å or\n≥2 ligand heavy atoms < 2.5 Å from any\ncrystal cofactor heavy atom',
        transform=ax.transAxes, fontsize=8.5, va='top', color='#444444')

# Panel C
ax = fig.add_subplot(gs[2])
rng = np.random.default_rng(1)
for i, t in enumerate(targets):
    for r in [r for r in rows if r['target'] == t]:
        jit = rng.uniform(-0.13, 0.13)
        if r['pdb_id'] == '5WHR':
            ax.scatter([i + jit], [r['delta_Score_cof_top1']], marker='D', s=64, color='#7b2d8e', edgecolor='black', lw=0.7, zorder=4)
            ax.annotate('5WHR', (i + jit, r['delta_Score_cof_top1']), xytext=(9, -3), textcoords='offset points', fontsize=9, color='#7b2d8e')
        else:
            ax.scatter([i + jit], [r['delta_Score_cof_top1']], s=42, color='#3b7a57' if t != 'human_ido1' else '#c0504d', zorder=3)
    med = S['per_target'][t]['delta_Score_cof_median']
    ax.plot([i - 0.28, i + 0.28], [med, med], color='black', lw=1.6, zorder=2)
ax.axhline(0, color='#666666', lw=0.9, ls=':')
ax.set_xticks(xs); ax.set_xticklabels([short[t] for t in targets], fontsize=9.5)
ax.set_xlim(-0.5, 3.75)
ax.set_ylabel('ΔScore_cof = Score(R−) − Score(R+)  (kcal/mol)')
ax.set_title(f"C   Cofactor score shift (top-1 scores)\npooled median {g['delta_Score_cof_median']:+.2f} kcal/mol; "
             f"Wilcoxon p = {g['wilcoxon_scores_Rplus_vs_Rminus']['p_value']:.3f}", loc='left')
vals = [r['delta_Score_cof_top1'] for r in rows]
ax.set_ylim(min(vals) - 0.5, max(vals) + 0.6)
ax.text(0.0, -0.17, 'Black bars: per-target medians.\nPositive ΔScore_cof: R+ scores more favourable than R−.\n'
        'Negative ΔScore_cof: R− scores more favourable than R+.', transform=ax.transAxes, fontsize=8.5, va='top', color='#444444')
check(fig, name='phase2')
fig.savefig(f'{OUT}/phase2_redocking_summary.png', dpi=300)
fig.savefig(f'{OUT}/phase2_redocking_summary.pdf')

# =====================================================================
# Phase 2b
# =====================================================================
OUT = f'{BASE}/phase2b_redox_swap'
rows = load(f'{OUT}/phase2b_redox_swap_results.csv')
S = json.load(open(f'{OUT}/phase2b_summary.json'))
targets = ['mtb_inha', 'human_dhfr', 'ecoli_dhfr']
labels = {'mtb_inha': 'Mtb InhA\n(NAD+ → NADH)', 'human_dhfr': 'Human DHFR\n(NADPH → NADP+)',
          'ecoli_dhfr': 'E. coli DHFR\n(NADPH → NADP+;\n*8DAI: NADP+ → NADPH)'}
CONDS = [('Rplus', 'R+', C_PLUS, -0.24), ('Rplus_swap', 'R+ swap', C_SWAP, 0.0), ('Rminus', 'R−', C_MINUS, 0.24)]

fig = plt.figure(figsize=(20, 8.8), dpi=200)
gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 0.95, 1.0], wspace=0.30, left=0.05, right=0.985, top=0.80, bottom=0.30)

ax = fig.add_subplot(gs[0])
xpos, spans, _ = group_positions(rows, targets)
for r in rows:
    x = xpos[r['pdb_id']]
    ys = [r[f'{c}_top1_rmsd'] for c, _, _, _ in CONDS]
    ax.plot([x - 0.24, x + 0.24], [ys[0], ys[2]], color='#b5b5b5', lw=0.9, zorder=1)
    for (c, lab, col, off), y in zip(CONDS, ys):
        if c == 'Rplus_swap':
            ax.scatter([x + off], [y], s=110, facecolor='none', edgecolor=col, linewidth=1.6, zorder=4)
        else:
            ax.scatter([x + off], [y], s=44, color=col, zorder=3, edgecolor='white', linewidth=0.4)
pdb_ticks_and_groups(ax, rows, xpos, spans, labels, suffix={'8DAI'})
ymax = max(r[f'{c}_top1_rmsd'] for r in rows for c, _, _, _ in CONDS)
ax.set_ylim(0, ymax + 1.0)
ax.axhline(2.0, color='black', ls='--', lw=1.0, zorder=2)
ax.set_ylabel('Top-1 pose RMSD to crystal (Å)')
g = S['pooled']
ax.set_title(f"A   Top-1 redocking RMSD, seed 42 (n = 18)\nmedians: R+ {g['Rplus']['top1_rmsd_median']:.2f} Å, "
             f"R+ swap {g['Rplus_swap']['top1_rmsd_median']:.2f} Å, R− {g['Rminus']['top1_rmsd_median']:.2f} Å", loc='left')
handles = [Line2D([], [], marker='o', ls='', color=C_PLUS, label='R+', markersize=7),
           Line2D([], [], marker='o', ls='', markerfacecolor='none', markeredgecolor=C_SWAP, markeredgewidth=1.6, label='R+ swap', markersize=9),
           Line2D([], [], marker='o', ls='', color=C_MINUS, label='R−', markersize=7),
           Line2D([], [], ls='--', color='black', label='dashed line: 2.0 Å success threshold')]
ax.legend(handles=handles, frameon=False, loc='lower left', bbox_to_anchor=(0.0, 1.13), ncol=3, fontsize=9.5, borderaxespad=0)
ax.text(0.0, -0.36, 'Open green circles (R+ swap) are centred on the R+ points:\nidentical poses in every structure.  *8DAI: NADP+ → NADPH.',
        transform=ax.transAxes, fontsize=8.5, va='top', color='#444444')

# Panel B: grouped bars, success (solid) and invasion (hatched) side by side per condition -> simpler: two stacked rows
ax = fig.add_subplot(gs[1])
groups = ['pooled'] + targets
glab = ['Pooled\n(n = 18)', 'Mtb InhA\n(n = 6)', 'Human DHFR\n(n = 6)', 'E. coli DHFR\n(n = 6)']
width = 0.26
for j, (c, lab, col, _) in enumerate(CONDS):
    xs = np.arange(len(groups)) + (j - 1) * width
    succ, inv = [], []
    for gg in groups:
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        succ.append(s[c]['top1_success_2A'] / s['n'] * 100)
        inv.append(s[c]['top1_invasion'] / s['n'] * 100)
    ax.bar(xs, succ, width=width * 0.9, color=col, label=lab, zorder=3)
    ax.bar(xs, [-v for v in inv], width=width * 0.9, color=col, alpha=0.45, hatch='///', edgecolor=col, zorder=3)
    for xx, v, gg in zip(xs, succ, groups):
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        ax.text(xx, v + 3, f"{s[c]['top1_success_2A']}", ha='center', va='bottom', fontsize=8.5)
    for xx, v, gg in zip(xs, inv, groups):
        s = S['pooled'] if gg == 'pooled' else S['per_target'][gg]
        ax.text(xx, -v - 3, f"{s[c]['top1_invasion']}", ha='center', va='top', fontsize=8.5)
ax.axhline(0, color='black', lw=0.8)
ax.set_xticks(np.arange(len(groups))); ax.set_xticklabels(glab, fontsize=9.5)
ax.set_ylim(-135, 135)
ax.set_yticks([-100, -75, -50, -25, 0, 25, 50, 75, 100])
ax.set_yticklabels(['100', '75', '50', '25', '0', '25', '50', '75', '100'])
ax.set_ylabel('Structures (%)')
ax.text(0.02, 0.975, '↑ top-1 success (RMSD ≤ 2.0 Å)', transform=ax.transAxes, fontsize=9, va='top')
ax.text(0.02, 0.025, '↓ top-1 cofactor-cavity invasion', transform=ax.transAxes, fontsize=9, va='bottom')
ax.set_title('B   Success and cavity invasion\n(numbers = structure counts)', loc='left')
ax.legend(frameon=False, fontsize=9.5, loc='lower left', bbox_to_anchor=(0.0, 1.13), ncol=3, borderaxespad=0)

ax = fig.add_subplot(gs[2])
rng = np.random.default_rng(1)
for i, t in enumerate(targets):
    for r in [r for r in rows if r['target'] == t]:
        j1 = rng.uniform(-0.08, 0.08); j2 = rng.uniform(-0.08, 0.08)
        ax.scatter([i - 0.17 + j1], [r['delta_Score_redox_top1']], s=46, color=C_SWAP, marker='o', zorder=3)
        ax.scatter([i + 0.17 + j2], [r['delta_Score_cof_top1']], s=46, color=C_MINUS, marker='s', zorder=3)
    med = S['per_target'][t]['delta_Score_cof_top1_median']
    ax.plot([i + 0.17 - 0.12, i + 0.17 + 0.12], [med, med], color='black', lw=1.6, zorder=4)
    med2 = S['per_target'][t]['delta_Score_redox_top1_median']
    ax.plot([i - 0.17 - 0.12, i - 0.17 + 0.12], [med2, med2], color='black', lw=1.6, zorder=4)
ax.axhline(0, color='#666666', lw=0.9, ls=':')
ax.set_xticks(range(len(targets))); ax.set_xticklabels(['Mtb InhA', 'Human DHFR', 'E. coli DHFR'], fontsize=9.5)
vals = [r['delta_Score_cof_top1'] for r in rows] + [r['delta_Score_redox_top1'] for r in rows]
ax.set_ylim(min(vals) - 0.6, max(vals) + 0.6)
ax.set_ylabel('Score difference (kcal/mol)')
gp = S['pooled']
ax.set_title(f"C   Score shifts (top-1 scores)\npooled median ΔScore_redox {gp['delta_Score_redox_top1_median']:+.2f};\nΔScore_cof {gp['delta_Score_cof_top1_median']:+.2f} kcal/mol", loc='left')
h = [Line2D([], [], marker='o', ls='', color=C_SWAP, label='ΔScore_redox = Score(R+ swap) − Score(R+)'),
     Line2D([], [], marker='s', ls='', color=C_MINUS, label='ΔScore_cof = Score(R−) − Score(R+)')]
ax.legend(handles=h, frameon=False, fontsize=9, loc='lower left', bbox_to_anchor=(0.0, 1.13), borderaxespad=0)
ax.text(0.0, -0.12, 'Black bars: per-target medians.\nAll 18 ΔScore_redox values are 0.00.',
        transform=ax.transAxes, fontsize=8.5, va='top', color='#444444')
check(fig, name='phase2b')
fig.savefig(f'{OUT}/phase2b_redox_swap_summary.png', dpi=300)
fig.savefig(f'{OUT}/phase2b_redox_swap_summary.pdf')
print('saved')
