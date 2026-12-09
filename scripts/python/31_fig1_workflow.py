# -*- coding: utf-8 -*-
# Project root: set the environment variable SEPSIS_PROJ_ROOT, or run from the repo root.
import os, sys
PROJ_ROOT = os.environ.get("SEPSIS_PROJ_ROOT", os.getcwd())

# -*- coding: utf-8 -*-
"""Figure 1: study design and analytical workflow"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(15, 10.5))
ax.set_xlim(0, 100); ax.set_ylim(4, 100); ax.axis('off')

C_DATA   = '#DCE9F5'
C_METHOD = '#FBE3D0'
C_RESULT = '#EDEDED'
C_HI     = '#F6D5D5'
EDGE     = '#4A4A4A'

def box(x, y, w, h, text, fc, fs=11, bold=False, lw=1.4):
    p = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.6,rounding_size=1.2',
                       linewidth=lw, edgecolor=EDGE, facecolor=fc, zorder=2)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, text, ha='center', va='center', fontsize=fs,
            fontweight='bold' if bold else 'normal', zorder=3, linespacing=1.5)
    return (x, y, w, h)

def arrow(x1, y1, x2, y2):
    a = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=18,
                        linewidth=1.5, color='#555555', zorder=1,
                        shrinkA=2, shrinkB=2)
    ax.add_patch(a)

# ---------- Row 1: data ----------
y1, h1, w1 = 84, 11, 27
b1 = box(3,  y1, w1, h1, 'GSE65682 (MARS consortium)\n479 patients with 28-day mortality\n263 discovery | 216 validation\nAffymetrix HG-U219', C_DATA, 10.5)
b2 = box(36, y1, w1, h1, 'GSE95233\n51 patients with septic shock\n28-day mortality (17/51)\n102 samples, 2 timepoints\nHG-U133 Plus 2.0', C_DATA, 10.5)
b3 = box(69, y1, w1, h1, 'GSE57065\n28 patients with septic shock\nno mortality data (SAPS II only)\n82 samples, 3 timepoints\nHG-U133 Plus 2.0', C_DATA, 10.5)

# ---------- Row 2: subtype derivation ----------
y2, h2 = 68, 10
box(3, y2, 93, h2,
    'Consensus clustering in the discovery subset (n = 263): 2,000 most variable genes, 500 resamples  →  four subtypes C1–C4\n'
    'C3 = poorest prognosis (28-day mortality 38.2%; HR 2.83 vs C1, 95% CI 1.51–5.32)', C_METHOD, 11)

# ---------- Row 3: score ----------
y3, h3 = 55, 9
box(3, y3, 93, h3,
    '11-gene score for C3 versus all other subtypes   (lasso regression → Firth penalized logistic regression)\n'
    'TYROBP, H3-3B, ITM2B, XPO7, AREL1, MCL1, UROD, SELL, MAU2, PTPRC, BICRAL', C_METHOD, 11)

# ---------- Row 4: four strategies ----------
y4, h4, w4 = 33, 15, 21.5
xs = [3, 26.5, 50, 73.5]
box(xs[0], y4, w4, h4,
    '1. Locked external validation\n(no refitting)\n\n'
    'Individual discrimination\nAUC 0.690 (GSE95233)\nAUC 0.638 (GSE57065)', C_RESULT, 10)
box(xs[1], y4, w4, h4,
    '2. Logistic recalibration\n(intercept + slope)\n\n'
    'Brier 0.360 → 0.207\nAUC unchanged\ncalibration slope 0.056', C_RESULT, 10)
box(xs[2], y4, w4, h4,
    '3. Leave-one-dataset-out\nre-selection\n(outcome as target)\n\n'
    'AUC 0.53–0.64\nacross 10–50 genes', C_RESULT, 10)
box(xs[3], y4, w4, h4,
    '4. Panel expansion\n(subtype as target)\n\n'
    '10 → 60 genes\nAUC 0.65 → 0.63\nno improvement', C_RESULT, 10)

# ---------- Row 5: conclusions ----------
y5, h5 = 17, 13
box(3, y5, 45, h5,
    'Survives external transfer\nsevere-subgroup identification\nAUC 0.776 (GSE95233, E4)\nAUC 0.873 (GSE57065, G1)', C_HI, 11, bold=True)
box(52, y5, 44, h5,
    'Does not survive\nindividual-level prediction\ninternal AUC 0.991 → external 0.69\noutcome-derived signature ≈ chance', C_HI, 11, bold=True)

# ---------- arrows ----------
for b in (b1, b2, b3):
    arrow(b[0] + b[2]/2, b[1], b[0] + b[2]/2, y2 + h2)
arrow(49.5, y2, 49.5, y3 + h3)
for x in xs:
    arrow(49.5, y3, x + w4/2, y4 + h4)

# strategy -> conclusion
arrow(xs[0] + w4/2, y4, 25, y5 + h5)
arrow(xs[1] + w4/2, y4, 25, y5 + h5)
arrow(xs[2] + w4/2, y4, 74, y5 + h5)
arrow(xs[3] + w4/2, y4, 74, y5 + h5)

# ---------- title ----------
ax.text(50, 99, 'Study design and analytical workflow', ha='center', va='top',
        fontsize=16, fontweight='bold')
ax.text(50, 6, 'Cohorts are independent public datasets; no new samples were collected.',
        ha='center', va='bottom', fontsize=9.5, color='#666666')

plt.tight_layout()
plt.savefig(os.path.join(PROJ_ROOT, 'figures', 'Fig1_workflow.png'), dpi=300, bbox_inches='tight',
            facecolor='white')
print('saved Fig1_workflow.png')
