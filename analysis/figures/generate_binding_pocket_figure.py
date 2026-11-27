#!/usr/bin/env python3
"""
Figure 1 (redesigned): octylbenzene in the CviR binding pocket.

Design goals (publication quality, scientifically faithful):
  * clean receptor cartoon (light grey), only binding-pocket residues as sticks,
    octylbenzene orange and prominent, NO obscuring molecular surface;
  * residue labels (Tyr80, Ser155, Trp111) placed OUTSIDE the structure as callouts
    with thin leader lines, fully visible and correctly connected;
  * a magnified inset of the pocket for readability at column width.

Method: render a clean scene and a second "fiducial" scene (small, uniquely-coloured
marker spheres on the three CA atoms) with an IDENTICAL camera; detect the marker
centroids in the fiducial image to obtain exact 2D anchor points; draw callouts on the
clean image. No coordinates, residue identities, or interaction data are changed.

Run from repo root:  pymol -c analysis/figures/generate_binding_pocket_figure.py
"""
import os
import numpy as np
from pathlib import Path
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont

# ---------------- paths / repo ----------------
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
DOCK_OUT = REPO / 'docking' / 'output'
SUPP = REPO / 'results' / 'supplementary'
FIGDIR = REPO / 'figures' / 'Figure_1'
FIGDIR.mkdir(parents=True, exist_ok=True)
TMPD = SUPP / '_fig1_tmp'
TMPD.mkdir(parents=True, exist_ok=True)

KEY_RES = '80+111+155'          # the three labelled polar/key residues shown as sticks
LABELS = [('80', 'Tyr80'), ('111', 'Trp111'), ('155', 'Ser155')]
MARKER_COLORS = {'Tyr80': (1.0, 0.0, 0.0), 'Trp111': (0.0, 0.85, 0.0), 'Ser155': (0.0, 0.25, 1.0)}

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


def style_scene():
    cmd.hide('everything', 'all')
    cmd.show('cartoon', 'rec')
    cmd.color('grey85', 'rec')
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('cartoon_side_chain_helper', 1)
    # only the three key labelled residues as sticks (distinct teal), to keep the
    # view uncluttered and make each labelled residue clearly identifiable.
    cmd.set_color('keyteal', [0.10, 0.55, 0.50])
    cmd.select('keyres', f'rec and resi {KEY_RES}')
    cmd.show('sticks', 'keyres')
    cmd.color('keyteal', 'keyres')
    cmd.set('stick_radius', 0.28, 'keyres')
    # ligand orange + prominent
    cmd.select('pose1', 'lig and state 1')
    cmd.show('sticks', 'pose1')
    cmd.color('orange', 'pose1')
    cmd.set('stick_radius', 0.30, 'pose1')
    cmd.show('spheres', 'pose1')
    cmd.set('sphere_scale', 0.36, 'pose1')
    cmd.set('sphere_quality', 2)
    cmd.set('stick_ball', 'off')
    # styling
    cmd.bg_color('white')
    cmd.set('ray_opaque_background', 'on')
    cmd.set('ray_trace_mode', 1)
    cmd.set('ray_shadows', 0)
    cmd.set('antialias', 2)


def set_camera():
    # Wider, ligand-centred view with enough margin around the protein for callouts.
    cmd.zoom('pose1', buffer=13)
    cmd.turn('x', -20)
    cmd.turn('y', 26)
    cmd.turn('z', 6)


def render(path):
    cmd.png(str(path), width=W, height=H, dpi=300, ray=1)


def build(load_markers):
    cmd.reinitialize()
    cmd.load(str(DATA_REC / '3qp5_chainA.pdb'), 'rec')
    cmd.load(str(DOCK_OUT / 'docked_luxr_octylbenzene.pdbqt'), 'lig')
    style_scene()
    set_camera()
    if load_markers:
        for resi, name in LABELS:
            c = cmd.get_atom_coords(f'rec and resi {resi} and name CA')
            cname = 'mk_' + name
            cmd.set_color(cname, list(MARKER_COLORS[name]))
            cmd.pseudoatom(cname, pos=tuple(c))   # object named mk_<res>
            cmd.color(cname, cname)
            cmd.set('sphere_scale', '2.2', cname)
        # Show ONLY the markers so none are occluded; the camera was already fixed
        # with the full scene, so these 2D anchors match the clean render exactly.
        cmd.hide('everything', 'rec')
        cmd.hide('everything', 'lig')
        cmd.show('spheres', ' or '.join('mk_' + n for _, n in LABELS))
    render(TMPD / ('markers.png' if load_markers else 'base.png'))


# ---------------- build both scenes ----------------
build(load_markers=False)
build(load_markers=True)
cmd.save(str(SUPP / 'figure1_binding_pocket.pse'))

# ---------------- detect marker centroids ----------------
def detect(img_path, color, tol=60):
    im = np.asarray(Image.open(img_path).convert('RGB')).astype(int)
    target = np.array(color) * 255
    mask = (np.abs(im - target).sum(axis=2) < tol * 3)
    ys, xs = np.nonzero(mask)
    if len(xs) < 20:
        return None
    return float(xs.mean()), float(ys.mean())


mk = Image.open(TMPD / 'markers.png').convert('RGB')
anchors = {}
for resi, name in LABELS:
    p = detect(TMPD / 'markers.png', MARKER_COLORS[name])
    anchors[name] = p
    print(f'anchor {name}: {p}')

base = Image.open(TMPD / 'base.png').convert('RGB')

# ---------------- callout labels + leader lines (edge-based) ----------------
d = ImageDraw.Draw(base)
f = font(48)
pts = np.array([v for v in anchors.values() if v])

# Assign each residue to its NEAREST edge but cap two labels per edge (spread along the
# edge), which keeps every leader line short and avoids forcing a very long connection.
def edge_dists(a):
    return {'left': a[0], 'right': W - a[0], 'top': a[1], 'bottom': H - a[1]}

edges = ['top', 'bottom', 'left', 'right']
edge_count = {e: 0 for e in edges}
order = sorted((anchors[n] and min(edge_dists(anchors[n]).values()), n)
               for n in anchors if anchors[n] is not None)
assigned = {}
for _, name in order:
    dsort = sorted(edges, key=lambda e: edge_dists(anchors[name])[e])
    for e in dsort:
        if edge_count[e] < 2:
            assigned[name] = e; edge_count[e] += 1; break

def edge_pos(a, e):
    # generous margins so no label sits at / is clipped by the image boundary
    if e == 'top':    return (min(max(a[0], 180), W - 180), 165)
    if e == 'bottom': return (min(max(a[0], 180), W - 180), H - 165)
    if e == 'left':   return (270, min(max(a[1], 170), H - 170))
    return (W - 300, min(max(a[1], 170), H - 170))

# De-collide labels that share an edge (spread along that edge).
by_edge = {}
for n, e in assigned.items():
    by_edge.setdefault(e, []).append(n)
final_pos = {}
for e, names in by_edge.items():
    names.sort(key=lambda n: anchors[n][0] if e in ('top', 'bottom') else anchors[n][1])
    for i, n in enumerate(names):
        a = anchors[n]
        if e in ('top', 'bottom'):
            x = min(max(a[0], 210), W - 210)
            if len(names) > 1:
                x = min(max(340 + i * (W - 820) / (len(names) - 1), 210), W - 210)
            final_pos[n] = (x, 165 if e == 'top' else H - 165)
        else:
            y = min(max(a[1], 180), H - 180)
            if len(names) > 1:
                y = min(max(280 + i * (H - 560) / (len(names) - 1), 180), H - 180)
            final_pos[n] = (270 if e == 'left' else W - 300, y)

# Occupancy mask of the clean structure, used to route leader lines through the
# least-crowded region (elbowed paths are compared and the clearest is chosen).
arr = np.asarray(base).astype(int)
occ = arr.sum(axis=2) < 715

def _seg_occ(p0, p1, n=240):
    xs = np.clip(np.linspace(p0[0], p1[0], n).astype(int), 0, W - 1)
    ys = np.clip(np.linspace(p0[1], p1[1], n).astype(int), 0, H - 1)
    return int(occ[ys, xs].sum())

def best_path(anchor, label):
    cands = [[anchor, label],
             [anchor, (label[0], anchor[1]), label],
             [anchor, (anchor[0], label[1]), label]]
    best, bestscore = cands[0], 10**9
    for path in cands:
        s = sum(_seg_occ(path[i], path[i + 1]) for i in range(len(path) - 1))
        if s < bestscore:
            bestscore, best = s, path
    return best

txt_col = {'Tyr80': (0.02, 0.22, 0.52), 'Ser155': (0.02, 0.22, 0.52), 'Trp111': (0.36, 0.10, 0.55)}
for name, a in anchors.items():
    if a is None or name not in assigned:
        continue
    e = assigned[name]
    lp = final_pos[name]
    path = best_path(a, lp)
    d.line([tuple(p) for p in path], fill=(45, 45, 45), width=3, joint='curve')
    # CA endpoint marker - larger / outlined so it stays visible at reduced size
    r = 9
    d.ellipse([a[0]-r, a[1]-r, a[0]+r, a[1]+r], outline=(20, 20, 20), fill=(255, 255, 255), width=3)
    tb = d.textbbox((0, 0), name, font=f)
    tw, th = tb[2]-tb[0], tb[3]-tb[1]
    if e in ('top', 'bottom'):
        lx, ly = lp[0]-tw/2, lp[1]-th/2
    elif e == 'left':
        lx, ly = lp[0]-tw+60, lp[1]-th/2
    else:
        lx, ly = lp[0]-60, lp[1]-th/2
    d.text((lx, ly), name, font=f, fill=tuple(int(c*255) for c in txt_col[name]))

# ---------------- save PNG + TIFF ----------------
out = FIGDIR / 'figure1_binding_pocket'
base.save(str(out) + '.png', dpi=(300, 300))
base.save(str(out) + '.tiff', dpi=(300, 300))
print('Figure 1 written (PNG + TIFF):', out)
