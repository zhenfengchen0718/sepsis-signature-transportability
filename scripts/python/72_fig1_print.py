# -*- coding: utf-8 -*-
# Project root: set the environment variable SEPSIS_PROJ_ROOT, or run from the repo root.
import os
PROJ_ROOT = os.environ.get("SEPSIS_PROJ_ROOT", os.getcwd())

# -*- coding: utf-8 -*-
"""Figure 1: designed at final print size (170 mm) for BMC."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams['font.family'] = 'DejaVu Sans'
plt.rcParams['pdf.fonttype'] = 42

W, H = 6.69, 5.0            # inches (170 mm wide)
fig, ax = plt.subplots(figsize=(W, H))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')

C_DATA, C_METHOD, C_RESULT, C_HI = '#DCE9F5', '#FBE3D0', '#EDEDED', '#F6D5D5'
EDGE = '#3A3A3A'
FS = 6.2                     # base font size in points

def box(x, y, w, h, text, fc, fs=FS, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.5,rounding_size=1.0',
                                linewidth=0.7, edgecolor=EDGE, facecolor=fc, zorder=2))
    ax.text(x + w/2, y + h/2, text, ha='center', va='center', fontsize=fs,
            fontweight='bold' if bold else 'normal', zorder=3, linespacing=1.45)

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                                 mutation_scale=8, linewidth=0.7, color='#4A4A4A',
                                 zorder=1, shrinkA=1, shrinkB=1))

# Row 1 — cohorts
y1, h1, w1 = 82.5, 10.5, 29
box(2, y1, w1, h1, 'GSE65682 (MARS)\n479 patients\n28-day mortality', C_DATA)
box(35.5, y1, w1, h1, 'GSE95233\n51 patients\n28-day mortality', C_DATA)
box(69, y1, w1, h1, 'GSE57065\n28 patients\nSAPS II only', C_DATA)

# Row 2 — subtypes
box(2, 71, 96, 9.5,
    'Consensus clustering, discovery subset (n = 263)  →  C1–C4\n'
    'C3 = poorest prognosis (38.2% mortality; HR 2.83 vs C1)', C_METHOD)

# Row 3 — score
box(2, 59, 96, 8,
    '11-gene score for C3 versus the other subtypes\n'
    '(lasso regression → Firth penalized logistic regression)', C_METHOD)

# Row 4 — four strategies
y4, h4, w4 = 33, 17, 22
xs = [2, 26, 50, 74]
box(xs[0], y4, w4, h4,
    '1. Locked external\nvalidation\n(no refitting)\n\nAUC 0.690\nAUC 0.638', C_RESULT)
box(xs[1], y4, w4, h4,
    '2. Logistic\nrecalibration\n\nBrier ↓ 26%\nAUC unchanged\nslope 0.246', C_RESULT)
box(xs[2], y4, w4, h4,
    '3. Leave-one-\ndataset-out\n(outcome target)\n\nAUC\n0.53–0.64', C_RESULT)
box(xs[3], y4, w4, h4,
    '4. Panel expansion\n(subtype target)\n\n10 → 60 genes\nAUC 0.65 → 0.63\nno improvement', C_RESULT)

# Row 5 — conclusions
y5, h5 = 13, 14
box(2, y5, 46, h5,
    'SURVIVES EXTERNAL TRANSFER\nsevere-subgroup identification\nAUC 0.776 (GSE95233)\nAUC 0.873 (GSE57065)',
    C_HI, fs=6.6, bold=True)
box(52, y5, 46, h5,
    'DOES NOT SURVIVE\nindividual-level prediction\ninternal 0.990 → external 0.69\noutcome-derived ≈ chance',
    C_HI, fs=6.6, bold=True)

# Arrows
for x in (2, 35.5, 69):
    arrow(x + w1/2, y1, x + w1/2, 80.3)
arrow(50, 71, 50, 67)
for x in xs:
    arrow(50, 59, x + w4/2, y4 + h4)
arrow(xs[0] + w4/2, y4, 25, y5 + h5)
arrow(xs[1] + w4/2, y4, 25, y5 + h5)
arrow(xs[2] + w4/2, y4, 75, y5 + h5)
arrow(xs[3] + w4/2, y4, 75, y5 + h5)

ax.text(50, 98.8, 'Study design and analytical workflow', ha='center', va='top',
        fontsize=8.6, fontweight='bold')
ax.text(50, 5.0, 'Three independent public datasets; no new samples were collected.',
        ha='center', va='bottom', fontsize=5.6, color='#555555')

plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
out = os.path.join(PROJ_ROOT, '08_BMC_submission', 'Figures', 'Fig1')
fig.savefig(out + '.pdf', bbox_inches='tight', pad_inches=0.02)
fig.savefig(out + '.tif', dpi=600, bbox_inches='tight', pad_inches=0.02,
            pil_kwargs={'compression': 'tiff_lzw'})
print('saved Fig1 pdf + tif')
