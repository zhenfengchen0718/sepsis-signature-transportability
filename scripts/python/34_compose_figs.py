# -*- coding: utf-8 -*-
# Project root: set the environment variable SEPSIS_PROJ_ROOT, or run from the repo root.
import os, sys
PROJ_ROOT = os.environ.get("SEPSIS_PROJ_ROOT", os.getcwd())

# -*- coding: utf-8 -*-
"""Compose multi-panel Figures 3, 4, 6 from English-labelled panels."""
from PIL import Image, ImageDraw, ImageFont
import os

FIG = os.path.join(PROJ_ROOT, 'figures')
FONT = ImageFont.truetype(r'C:\Windows\Fonts\arialbd.ttf', 64)
GAP = 70
MARGIN = 40

def load(name, target_w=None, target_h=None):
    im = Image.open(os.path.join(FIG, name)).convert('RGB')
    if target_w:
        im = im.resize((target_w, int(im.height * target_w / im.width)), Image.LANCZOS)
    elif target_h:
        im = im.resize((int(im.width * target_h / im.height), target_h), Image.LANCZOS)
    return im

def compose_h(items, out, labels):
    ims = [load(n, target_h=900) for n in items]
    W = sum(i.width for i in ims) + GAP * (len(ims) - 1) + 2 * MARGIN
    H = max(i.height for i in ims) + 2 * MARGIN + 90
    canvas = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(canvas)
    x = MARGIN
    for im, lab in zip(ims, labels):
        d.text((x, MARGIN), lab, fill='black', font=FONT)
        canvas.paste(im, (x, MARGIN + 90))
        x += im.width + GAP
    canvas.save(out, dpi=(300, 300))
    print('saved', os.path.basename(out), canvas.size)

def compose_v(items, out, labels, width=2000):
    ims = [load(n, target_w=width) for n in items]
    W = width + 2 * MARGIN
    H = sum(i.height for i in ims) + GAP * (len(ims) - 1) + 2 * MARGIN + 90 * len(ims)
    canvas = Image.new('RGB', (W, H), 'white')
    d = ImageDraw.Draw(canvas)
    y = MARGIN
    for im, lab in zip(ims, labels):
        d.text((MARGIN, y), lab, fill='black', font=FONT)
        y += 90
        canvas.paste(im, (MARGIN, y))
        y += im.height + GAP
    canvas.save(out, dpi=(300, 300))
    print('saved', os.path.basename(out), canvas.size)

compose_v(['gse65682_KM_cluster.png', 'F3B_immune_heatmap.png'],
          os.path.join(FIG, 'Fig3_subtype_prognosis_immune.png'), ['A', 'B'])

compose_h(['F4A_internal_ROC.png', 'F4B_panel_heatmap.png', 'F4C_external_ROC.png'],
          os.path.join(FIG, 'Fig4_panel_validation.png'), ['A', 'B', 'C'])

compose_h(['F6A_calibration.png', 'F6B_LODO.png', 'F6C_expansion.png'],
          os.path.join(FIG, 'Fig6_failed_strategies.png'), ['A', 'B', 'C'])
