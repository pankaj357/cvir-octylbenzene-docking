#!/usr/bin/env python3
"""
Figure 2: superposition of docked octylbenzene, redocked HLC and crystallographic HLC
in the common receptor frame.

Design: minimal, uncluttered receptor (light-grey cartoon), the three ligand poses
prominent in their original colours, a PIL-drawn legend, and the receptor-frame RMSD
(1.198 A) annotation. No coordinates or RMSD values are changed.

Run from repo root:  pymol -c analysis/figures/generate_ligand_superposition_figure.py
"""
import os
from pathlib import Path
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont


def _find_repo():
    cands = []
    if '__file__' in globals():
        p = Path(__file__).resolve()
        cands += [p.parents[i] for i in range(1, min(6, len(p.parents)))]
    cands += [Path.cwd(), Path.cwd().parent]
    for c in cands:
        if (c / 'data' / 'structures' / 'receptor').is_dir():
            return c
    raise SystemExit('repo root not found; set LUXR_REPO')


REPO = Path(os.environ.get('LUXR_REPO', _find_repo()))
DATA_REC = REPO / 'data' / 'structures' / 'receptor'
DATA_LIG = REPO / 'data' / 'structures' / 'ligands'
DOCK_OUT = REPO / 'docking' / 'output'
SUPP = REPO / 'results' / 'supplementary'
FIGDIR = REPO / 'figures' / 'Figure_2'
FIGDIR.mkdir(parents=True, exist_ok=True)

REDOCK_RMSD = "1.198"
CENTROID = "2.45"
W, H = 2600, 2000


def font(sz):
    for c in ('/System/Library/Fonts/Helvetica.ttc',
              '/System/Library/Fonts/Helvetica.dfont',
              '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'):
        if os.path.exists(c):
            try:
                return ImageFont.truetype(c, sz)
            except Exception:
                pass
    return ImageFont.load_default()


cmd.reinitialize()
cmd.bg_color('white')
cmd.set('ray_opaque_background', 'on')
cmd.set('ray_trace_mode', 1)
cmd.set('cartoon_fancy_helices', 1)
cmd.set('cartoon_side_chain_helper', 1)
cmd.set('ray_shadows', 0)

cmd.load(str(DATA_REC / '3qp5_chainA.pdb'), 'rec')
cmd.load(str(DOCK_OUT / 'docked_luxr_octylbenzene.pdbqt'), 'oct')
cmd.load(str(DOCK_OUT / 'docked_luxr_hlc.pdbqt'), 'hlc_redock')
cmd.load(str(DATA_LIG / 'hlc_chainA.pdb'), 'hlc_xtal')
cmd.hide('everything', 'all')
# minimal receptor context
cmd.show('cartoon', 'rec')
cmd.color('grey88', 'rec')
# three ligand poses, prominent, original colours
for obj, col, rad in [('oct', 'orange', 0.46), ('hlc_redock', 'green', 0.38), ('hlc_xtal', 'magenta', 0.30)]:
    cmd.select(f't_{obj}', f'{obj} and state 1')
    cmd.show('sticks', f't_{obj}')
    cmd.show('spheres', f't_{obj}')
    cmd.color(col, f't_{obj}')
    cmd.set('stick_radius', rad, f't_{obj}')
    cmd.set('sphere_scale', 0.30, f't_{obj}')
cmd.set('stick_ball', 'off')
cmd.zoom('oct and state 1', 10)
cmd.turn('x', -15)
cmd.turn('y', 30)

out = FIGDIR / 'figure2_superposition'
cmd.png(str(out) + '.png', width=W, height=H, dpi=300, ray=1)
cmd.save(str(SUPP / 'figure2_superposition.pse'))

# ---- annotate legend + RMSD ----
img = Image.open(str(out) + '.png').convert('RGB')
d = ImageDraw.Draw(img)
f = font(40); fs = font(34)
entries = [('Octylbenzene (docked)', 'orange'),
           ('HLC redocked (Vina)', 'green'),
           ('HLC crystallographic (3QP5)', 'magenta')]
pad, bx, by = 28, 40, 40
bw = 720
bh = pad * 2 + 54 * len(entries) + 8
d.rectangle([bx, by, bx + bw, by + bh], fill=(255, 255, 255), outline=(0, 0, 0), width=3)
for i, (txt, col) in enumerate(entries):
    yy = by + pad + i * 54
    d.rectangle([bx + pad, yy, bx + pad + 38, yy + 38], fill=col, outline=(0, 0, 0))
    d.text((bx + pad + 52, yy - 2), txt, font=f, fill=(0, 0, 0))
txt1 = f'Redock HLC receptor-frame RMSD = {REDOCK_RMSD} \u00C5 (20 heavy atoms)'
txt2 = f'Octylbenzene\u2013HLC centroid = {CENTROID} \u00C5'
tb = d.textbbox((0, 0), txt1, font=fs)
tw, th = tb[2] - tb[0], tb[3] - tb[1]
ax0 = W - tw - 60; ay0 = H - 2 * th - 90
d.rectangle([ax0 - 22, ay0 - 18, W - 28, H - 28], fill=(255, 255, 255), outline=(0, 0, 0), width=2)
d.text((ax0, ay0), txt1, font=fs, fill=(0, 0, 0))
d.text((ax0, ay0 + th + 14), txt2, font=fs, fill=(0, 0, 0))

img.save(str(out) + '.png', dpi=(300, 300))
img.save(str(out) + '.tiff', dpi=(300, 300))
print('Figure 2 written (PNG + TIFF):', out)
