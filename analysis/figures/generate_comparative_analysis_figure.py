#!/usr/bin/env python3
"""
Figure 4: comparative interaction analysis across octylbenzene and the reference
ligands, plus a docking-score-vs-size panel illustrating Vina size-bias.

The five data points are the verified values from the master comparison table;
regenerate that table (analysis/comparative/build_comparison_table.py) first if
docking was re-run. Output: figures/Figure_4/figure4_comparative.png
"""
import os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REPO = Path(os.environ.get('LUXR_REPO', Path(__file__).resolve().parents[2]))
FIG = REPO / 'figures'
TABLE = REPO / 'results' / 'tables' / 'master_comparison.csv'

# Read the verified master comparison table (regenerate it with
# analysis/comparative/build_comparison_table.py if docking is re-run).
import csv
role_short = {'Test compound (activity unknown)': 'Test',
              'Synthetic antagonist (pure)': 'Antagonist',
              'Native agonist (full)': 'Agonist',
              'Partial agonist / partial antagonist': 'Partial agonist',
              'Weak partial agonist / antagonist': 'Weak agonist/antag.'}
data = []
with open(TABLE) as f:
    for r in csv.DictReader(f):
        data.append((r['name'], role_short.get(r['role'], 'Test'),
                     int(r['hbonds']), int(r['hydrophobic']), int(r['pistacking']),
                     float(r['score']), int(r['HA'])))
names = [d[0] for d in data]
hb = np.array([d[2] for d in data]); hy = np.array([d[3] for d in data])
pi = np.array([d[4] for d in data]); score = np.array([d[5] for d in data])
ha = np.array([d[6] for d in data]); roles = [d[1] for d in data]
role_colors = {'Test': '#e08214', 'Antagonist': '#1f78b4', 'Agonist': '#33a02c',
               'Partial agonist': '#6a3d9a', 'Weak agonist/antag.': '#a6cee3'}
colors = [role_colors[r] for r in roles]

from matplotlib.patches import Patch
fig, axes = plt.subplots(1, 2, figsize=(13, 7.6), dpi=300)
fig.subplots_adjust(left=0.062, right=0.985, top=0.85, bottom=0.28, wspace=0.30)
ax = axes[0]
x = np.arange(len(names)); w = 0.26
ax.bar(x - w, hb, w, label='H-bonds', color='#2166ac')
ax.bar(x, hy, w, label='Hydrophobic contacts', color='#999999')
ax.bar(x + w, pi, w, label='\u03C0-stacking', color='#762a83')
ax.set_ylim(0, 14)  # headroom for the '0 H-bonds' annotation
ax.set_xlim(-1.3, 4.6)  # left margin so the '0 H-bonds' note clears the y-axis and bars
ax.set_xticks(x)
ax.set_xticklabels(names, rotation=40, ha='right', fontsize=9)
ax.tick_params(axis='x', pad=2)
ax.set_ylabel('Count (PLIP)', fontsize=11)
ax.set_title('A. Interaction-type composition', fontsize=12, fontweight='bold')
# '0 H-bonds' annotation placed inward and upward, in the empty left margin above the
# (empty) H-bond slot; arrow points down to the slot. Clear of the y-axis, bars,
# x-labels and legends.
ax.annotate('0 H-bonds', xy=(x[0] - w, 0.05), xytext=(x[0] - w - 0.30, 3.0),
            ha='center', fontsize=8.5, color='#b2182b', fontweight='bold',
            arrowprops=dict(arrowstyle='->', color='#b2182b', lw=0.8))
ax.spines[['top', 'right']].set_visible(False)
# Interaction-type legend below Panel A (describes the bar colours).
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.26), ncol=3, frameon=False,
          fontsize=8.3, title='Interaction type', title_fontsize=8.6,
          columnspacing=1.1, handlelength=1.3)

ax2 = axes[1]
for i, n in enumerate(names):
    ax2.scatter(ha[i], score[i], s=140, color=colors[i], zorder=3, edgecolor='k', linewidth=0.6)
    ax2.annotate(n, (ha[i], score[i]), textcoords='offset points', xytext=(6, 6),
                 fontsize=8.5, color=colors[i], fontweight='bold')
ax2.set_xlabel('Heavy-atom count', fontsize=11)
ax2.set_ylabel('Vina score (kcal/mol)', fontsize=11)
ax2.set_title('B. Docking score vs size (exploratory)', fontsize=12, fontweight='bold')
ax2.spines[['top', 'right']].set_visible(False)
# Exploratory only: n=5, with size and hydrophobicity confounded. NO regression and
# NO claim of a statistically established relationship or of activity prediction.
ax2.text(0.03, 0.03, 'Exploratory only (n=5).\nScore tracks size/hydrophobicity; it does\n'
         'NOT distinguish functional activity.\nNo fitted relationship is implied.',
         transform=ax2.transAxes, fontsize=8.3, color='#b2182b', style='italic', va='bottom')
# Functional-class legend below Panel B (describes the scatter-point colours).
ax2.legend(handles=[Patch(facecolor=role_colors[k], label=k) for k in role_colors],
           loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False,
           fontsize=8.3, title='Functional class', title_fontsize=8.8,
           columnspacing=1.1, handlelength=1.3)
fig.suptitle('Comparative docking and interaction analysis', fontsize=13, y=1.0)
fig.tight_layout(rect=[0, 0, 1, 0.96])
(FIG / 'Figure_4').mkdir(parents=True, exist_ok=True)
out = FIG / 'Figure_4' / 'figure4_comparative'
fig.savefig(str(out) + '.png', bbox_inches='tight', dpi=300)
fig.savefig(str(out) + '.tiff', bbox_inches='tight', dpi=300)
print('Figure 4 written (PNG + TIFF)')
