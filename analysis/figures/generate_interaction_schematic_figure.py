#!/usr/bin/env python3
"""
Figure 3: comparative ligand structural and interaction schematic (PLIP-derived).

Two balanced panels (octylbenzene vs the native agonist C6-HSL). Molecule drawings are
auto-cropped to their content so they fill each panel, reducing wasted white space; the
strength-qualified polar-contact descriptions are retained (Ser155 favourable, Tyr80
moderate/weak-marginal for HLC, Asp97 variable). This is explicitly a comparative
schematic, not an atom-level protein-ligand interaction diagram.

Output: figures/Figure_3/figure3_2d_interaction.png / .tiff  (300 dpi)
"""
import os
import tempfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit import RDLogger
from PIL import Image
RDLogger.DisableLog('rdApp.*')


def _find_repo():
    cands = []
    if '__file__' in globals():
        p = Path(__file__).resolve()
        cands += [p.parents[i] for i in range(1, min(6, len(p.parents)))]
    cands += [Path.cwd(), Path.cwd().parent]
    for c in cands:
        if (c / 'data' / 'structures' / 'receptor').is_dir() and (c / 'figures').is_dir():
            return c
    raise SystemExit('repo root not found; set LUXR_REPO')


REPO = Path(os.environ.get('LUXR_REPO', _find_repo()))
FIG = REPO / 'figures'
TMP = Path(tempfile.mkdtemp())


def trim(im, pad=18, bg=(255, 255, 255)):
    """Crop an image to the bounding box of non-background pixels, with padding."""
    a = np.asarray(im.convert('RGB'))
    mask = (np.abs(a.astype(int) - np.array(bg)).sum(axis=2) > 30)
    ys, xs = np.nonzero(mask)
    if len(xs) == 0:
        return im
    x0, x1 = max(xs.min() - pad, 0), min(xs.max() + pad, im.width)
    y0, y1 = max(ys.min() - pad, 0), min(ys.max() + pad, im.height)
    return im.crop((x0, y0, x1, y1))


def draw_mol(smiles, highlight, colmap, size=(760, 560)):
    import io
    m = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(size[0], size[1])
    d.drawOptions().bondLineWidth = 2.4
    d.drawOptions().padding = 0.06
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=highlight,
                                       highlightAtomColors=colmap, highlightBonds=[])
    d.FinishDrawing()
    return trim(Image.open(io.BytesIO(d.GetDrawingText())).convert('RGB'))


# --- octylbenzene drawing ---
oct_smiles = "CCCCCCCCc1ccccc1"
mo = Chem.MolFromSmiles(oct_smiles)
ring = [a.GetIdx() for a in mo.GetAtoms() if a.GetIsAromatic()]
alkyl = [a.GetIdx() for a in mo.GetAtoms() if not a.GetIsAromatic()]
colmap_oct = {**{a: (0.62, 0.35, 0.85) for a in ring}, **{a: (0.50, 0.50, 0.56) for a in alkyl}}
img_oct = draw_mol(oct_smiles, ring + alkyl, colmap_oct)

# --- C6-HSL drawing ---
c6 = Chem.MolFromSmiles("CCCCCC(=O)N[C@H]1CCOC1=O")
AllChem.Compute2DCoords(c6)
hsl_atoms = [6, 5, 9, 8]
img_c6 = draw_mol("CCCCCC(=O)N[C@H]1CCOC1=O", hsl_atoms, {a: (0.10, 0.50, 0.80) for a in hsl_atoms})

# --- figure with two balanced panels (text top / molecule centre / text bottom) ---
def fit_extent(img, cx, cy, max_w, max_h):
    """Return an imshow extent (x0,x1,y0,y1) centring img at (cx,cy) within a box,
    preserving the image aspect ratio. Assumes 0-1 data limits with aspect 'auto'."""
    ar = img.height / img.width
    w = max_w; h = w * ar
    if h > max_h:
        h = max_h; w = h / ar
    return [cx - w/2, cx + w/2, cy - h/2, cy + h/2]


fig = plt.figure(figsize=(13, 6.4), dpi=300)
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.10,
                      left=0.03, right=0.97, top=0.80, bottom=0.05)

axA = fig.add_subplot(gs[0, 0]); axA.set_xlim(0, 1); axA.set_ylim(0, 1)
axA.set_aspect('auto'); axA.axis('off')
axA.set_title('A. Octylbenzene (test compound)', fontsize=13, fontweight='bold', pad=8)
axA.imshow(img_oct, extent=fit_extent(img_oct, 0.5, 0.40, 0.82, 0.44))
# In-figure text kept minimal (residue lists / explanations are in the caption).
axA.text(0.03, 0.90, 'phenyl \u03C0-stacking: Trp111', transform=axA.transAxes,
         fontsize=10.5, color=(0.42, 0.18, 0.68), fontweight='bold', va='top')
axA.text(0.03, 0.08, 'C8 alkyl tail: hydrophobic', transform=axA.transAxes,
         fontsize=10.5, color=(0.30, 0.30, 0.36), va='bottom', fontweight='bold')
axA.text(0.97, 0.08, 'no H-bond donors/acceptors', transform=axA.transAxes,
         fontsize=10.5, color=(0.72, 0.08, 0.08), ha='right', va='bottom', fontweight='bold')

axB = fig.add_subplot(gs[0, 1]); axB.set_xlim(0, 1); axB.set_ylim(0, 1)
axB.set_aspect('auto'); axB.axis('off')
axB.set_title('B. C6-HSL (native agonist) \u2014 contrast', fontsize=13, fontweight='bold', pad=8)
axB.imshow(img_c6, extent=fit_extent(img_c6, 0.5, 0.38, 0.72, 0.46))
axB.text(0.03, 0.88, 'homoserine-lactone headgroup', transform=axB.transAxes,
         fontsize=10.5, color=(0.04, 0.32, 0.62), fontweight='bold', va='top')
# strength-qualified contacts (retained); residue lists moved to the caption
axB.text(0.05, 0.76, 'Ser155 \u2013 favourable (robust)', transform=axB.transAxes,
         fontsize=10, color=(0.08, 0.45, 0.18), fontweight='bold', va='top')
axB.text(0.05, 0.68, 'Tyr80 \u2013 moderate (weak/marginal for HLC)', transform=axB.transAxes,
         fontsize=10, color=(0.72, 0.42, 0.04), va='top')
axB.text(0.05, 0.60, 'Asp97 \u2013 variable', transform=axB.transAxes,
         fontsize=10, color=(0.38, 0.38, 0.38), va='top')
axB.text(0.03, 0.08, 'hexanoyl tail: hydrophobic', transform=axB.transAxes,
         fontsize=10.5, color=(0.30, 0.30, 0.36), va='bottom', fontweight='bold')

fig.suptitle('Comparative ligand structural and interaction schematic (PLIP-derived)',
             fontsize=13.5, y=0.97)
(FIG / 'Figure_3').mkdir(parents=True, exist_ok=True)
out = FIG / 'Figure_3' / 'figure3_2d_interaction'
fig.savefig(str(out) + '.png', bbox_inches='tight', dpi=300)
fig.savefig(str(out) + '.tiff', bbox_inches='tight', dpi=300)
print('Figure 3 written (PNG + TIFF):', out)
