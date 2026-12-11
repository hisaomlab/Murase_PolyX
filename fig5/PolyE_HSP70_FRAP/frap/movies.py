"""Grid movie of every analysed cell (mScarlet channel), for browsing the FRAP movies side by side.

  movies/FRAP_all_cells.mp4      background-subtracted and corrected for photobleaching with the
                                 whole-cell intensity (as panel A and the curves)
  movies/FRAP_all_cells_raw.mp4  background-subtracted only

Each tile is the same 100 x 100-px (8.4 um) square centred on the bleached cell; cells are in acquisition
order within each group, and only cells kept by bleach_qc.py are shown. The thin dotted ring is the
bleached-spot ROI (moved with the aggregate, as measured), the coarser dotted line the cell outline.
Frames are averaged in non-overlapping groups of 3 (0.106 s) and played at 30 fps (3.2x real time); the
pre-bleach image (mean of the 3 pre-bleach frames) is held for 1 s. Time 0 = first post-bleach image, as in
panel B. Display range per cell from its pre-bleach image (as in panel A), fixed over time.
Panels A/B = paper_style/fig_FRAP_A/B_paper_style.png. The mp4 files use the H.264 ('avc1') codec.
Usage: python frap/movies.py
"""
import os, sys
import numpy as np
import pandas as pd
import cv2
from scipy import ndimage as ndi
from skimage import measure
from PIL import Image, ImageDraw, ImageFont
from matplotlib import font_manager

sys.path.insert(0, os.path.dirname(__file__))
from oir_reader import read_oir
from bleach_qc import included_names
from paths import ROOT, RAW
from paper_figures import N_PRE, GROUPS, LUT_FLOOR, SCALE_UM

OUT = os.path.join(ROOT, 'movies')
CROP = 100              # px, square crop (largest analysed cell is 93 px across)
TILE = 150              # displayed tile size (1.5x)
COLS, GUT = 8, 6
W, H = 1280, 720
TOP, GHEAD, GAP = 46, 24, 14
X0 = (W - COLS * TILE - (COLS - 1) * GUT) // 2
BIN, FPS, HOLD = 3, 30, 30
SPOT_R = 4              # as extract.py
RING_W, RING_DASH, RING_ALPHA = 0.6, 1.5, 0.75   # ROI ring: hairline (px), dash = gap length (px), opacity
SS = 4                  # supersampling for the static overlay
FONT = font_manager.findfont(font_manager.FontProperties(family=['Arial', 'DejaVu Sans']))
FONT_B = font_manager.findfont(font_manager.FontProperties(family=['Arial', 'DejaVu Sans'], weight='bold'))
SCALE = TILE / CROP


def load(name, seg):
    d = read_oir(os.path.join(RAW, name + '_LSM.oir'))
    ch = [c for c in d['channels'] if d['dyes'][c].startswith('mSca')][0]
    rfp = d['stack'][:, d['channels'].index(ch)].astype(np.float32)
    tr = pd.read_csv(os.path.join(ROOT, 'traces', name + '.csv'))
    z = np.load(os.path.join(ROOT, 'masks', name + '.npz'))
    cell = z['cells'] == z['cell_id']
    T, h, w = rfp.shape
    ys, xs = np.where(cell)
    y0 = int(round((ys.min() + ys.max()) / 2)) - CROP // 2
    x0 = int(round((xs.min() + xs.max()) / 2)) - CROP // 2
    a, b, c, e = max(y0, 0), min(y0 + CROP, h), max(x0, 0), min(x0 + CROP, w)
    stack = np.full((T, CROP, CROP), np.nan, np.float32)        # NaN = outside the imaged field
    stack[:, a - y0:b - y0, c - x0:e - x0] = rfp[:, a:b, c:e]
    cellc = np.zeros((CROP, CROP), bool)
    cellc[a - y0:b - y0, c - x0:e - x0] = cell[a:b, c:e]

    bg = tr.bg.to_numpy(float)
    C = (tr.cell - tr.bg).to_numpy(float)
    shifts = z['shifts']
    t = (d['t_ms'] - d['t_ms'][N_PRE]) / 1000
    bins = [slice(0, N_PRE)] + [slice(s, s + BIN) for s in range(N_PRE, T - BIN + 1, BIN)]
    imgs = np.stack([stack[s].mean(0) - bg[s].mean() for s in bins])
    factor = C[:N_PRE].mean() / np.array([C[s].mean() for s in bins])
    factor[1:] = ndi.uniform_filter1d(factor[1:], 3, mode='nearest')
    spot = np.array([(seg.stim_y - y0 + shifts[s, 0].mean(), seg.stim_x - x0 + shifts[s, 1].mean()) for s in bins])
    return dict(imgs=imgs, factor=factor, spot=spot, cell=cellc, t=np.array([t[s].mean() for s in bins[1:]]),
                hi=np.nanpercentile(imgs[0][cellc], 99.7), px_um=d['pixel_um'])


def tile_origin(g, k):
    r, c = divmod(k, COLS)
    y = TOP + GHEAD + r * (TILE + GUT) + (GROUPS.index(g)) * (GHEAD + 2 * TILE + GUT + GAP)
    return X0 + c * (TILE + GUT), y


def disp(p):
    """data px (centre-based) -> tile px"""
    return (np.asarray(p, float) + 0.5) * SCALE - 0.5


def dotted(draw, pts, color, on=2, off=2, width=1.2):
    """pts in output px; drawn on the supersampled canvas"""
    seg = np.hypot(*np.diff(pts, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    u = np.arange(0, s[-1], 0.25)
    xy = np.c_[np.interp(u, s, pts[:, 0]), np.interp(u, s, pts[:, 1])] * SS
    keep = (u % (on + off)) < on
    for i in range(len(u) - 1):
        if keep[i] and keep[i + 1]:
            draw.line([tuple(xy[i]), tuple(xy[i + 1])], fill=color, width=int(round(width * SS)))


def static_overlay(cells, label):
    im = Image.new('RGBA', (W * SS, H * SS), (0, 0, 0, 0))
    dr = ImageDraw.Draw(im)
    f_id, f_g, f_s = (ImageFont.truetype(FONT, 11 * SS), ImageFont.truetype(FONT_B, 15 * SS),
                      ImageFont.truetype(FONT, 12 * SS))
    dr.text(((W - X0) * SS, 17 * SS), label, font=f_s, fill=(90, 90, 90, 255), anchor='ra')
    for g in GROUPS:
        names = [n for n in cells if n.startswith(g)]
        x, y = tile_origin(g, 0)
        dr.text((x * SS, (y - GHEAD + 3) * SS), f'{g}  (n = {len(names)})', font=f_g, fill=(0, 0, 0, 255))
        for k, n in enumerate(names):
            x, y = tile_origin(g, k)
            for cc in measure.find_contours(ndi.gaussian_filter(cells[n]['cell'].astype(float), 1.5), 0.5):
                dotted(dr, disp(cc[:, ::-1]) + (x, y), (255, 255, 255, 230))
            dr.text(((x + 5) * SS, (y + 4) * SS), n.split('_')[1], font=f_id, fill=(255, 255, 255, 255))
    # legend in the first free slot
    g = GROUPS[-1]
    x, y = tile_origin(g, sum(n.startswith(g) for n in cells))
    if x + TILE <= W:
        k = (SPOT_R + 0.5) * SCALE
        cy = y + 30
        a = np.linspace(0, 2 * np.pi, 200)
        dotted(dr, np.c_[x + 14 + k * np.cos(a), cy + k * np.sin(a)], (0, 0, 0, int(255 * RING_ALPHA)),
               on=RING_DASH, off=RING_DASH, width=RING_W)
        dr.text(((x + 30) * SS, cy * SS), 'Bleached spot', font=f_s, fill=(0, 0, 0, 255), anchor='lm')
        cy += 26
        dotted(dr, np.array([[x + 4, cy], [x + 24, cy]], float), (0, 0, 0, 255))
        dr.text(((x + 30) * SS, cy * SS), 'Cell outline', font=f_s, fill=(0, 0, 0, 255), anchor='lm')
        cy += 26
        n = SCALE_UM / next(iter(cells.values()))['px_um'] * SCALE
        dr.rectangle([(x + 4) * SS, (cy - 1) * SS, (x + 4 + n) * SS, (cy + 1) * SS], fill=(0, 0, 0, 255))
        dr.text(((x + 10 + n) * SS, cy * SS), f'{SCALE_UM:g} µm', font=f_s, fill=(0, 0, 0, 255), anchor='lm')
    im = np.asarray(im.resize((W, H), Image.LANCZOS), float) / 255
    return im[..., :3], im[..., 3:]


def render_tile(c, i, corrected):
    img = c['imgs'][i] * (c['factor'][i] if corrected else 1.0)
    v = LUT_FLOOR + (1 - LUT_FLOOR) * np.clip(np.nan_to_num(img / c['hi'], nan=0.0), 0, 1)
    rgb = (np.dstack([v, np.zeros_like(v), v]) * 255).astype(np.uint8)
    rgb = cv2.resize(rgb, (TILE, TILE), interpolation=cv2.INTER_LINEAR)
    ring(rgb, *disp(c['spot'][i]))
    return rgb


def ring(rgb, cy, cx):
    """Anti-aliased hairline dotted circle (the spot ROI), blended in white."""
    r = (SPOT_R + 0.5) * SCALE
    yy, xx = np.mgrid[int(cy - r) - 3:int(cy + r) + 4, int(cx - r) - 3:int(cx + r) + 4]
    ok = (yy >= 0) & (yy < TILE) & (xx >= 0) & (xx < TILE)
    yy, xx = yy[ok], xx[ok]
    n = max(int(round(np.pi * r / RING_DASH)), 2)            # dashes around the ring, equal on/off
    L = 2 * np.pi * r / n
    ph = (np.arctan2(yy - cy, xx - cx) / (2 * np.pi) * n) % 1
    a = (np.clip(RING_W / 2 + 0.5 - np.abs(np.hypot(yy - cy, xx - cx) - r), 0, 1)
         * np.clip(0.5 + L / 4 - np.abs(ph - 0.25) * L, 0, 1) * RING_ALPHA)[:, None]
    rgb[yy, xx] = (rgb[yy, xx] * (1 - a) + 255 * a).round().astype(np.uint8)


def write(cells, corrected, path, gap):
    label = ('Hsp70-mScarlet  ·  photobleaching-corrected' if corrected
             else 'Hsp70-mScarlet  ·  no photobleaching correction') + '  ·  3.2× speed'
    ov_rgb, ov_a = static_overlay(cells, label)
    f_t, f_s = ImageFont.truetype(FONT_B, 20), ImageFont.truetype(FONT, 13)
    t = next(iter(cells.values()))['t']
    n_bins = min(len(c['imgs']) for c in cells.values())
    seq = [0] * HOLD + list(range(1, n_bins)) + [n_bins - 1] * HOLD
    vw = cv2.VideoWriter(path, cv2.VideoWriter_fourcc(*'avc1'), FPS, (W, H))
    if not vw.isOpened():
        raise RuntimeError('OpenCV cannot write H.264 (avc1) video on this system')
    for i in seq:
        fr = np.full((H, W, 3), 255, np.uint8)
        for g in GROUPS:
            for k, n in enumerate([n for n in cells if n.startswith(g)]):
                x, y = tile_origin(g, k)
                fr[y:y + TILE, x:x + TILE] = render_tile(cells[n], i, corrected)
        fr = (fr * (1 - ov_a) + ov_rgb * 255 * ov_a).round().astype(np.uint8)
        im = Image.fromarray(fr)
        dr = ImageDraw.Draw(im)
        if i == 0:
            dr.text((X0, 12), 'Pre-bleach', font=f_t, fill=(0, 0, 0))
        else:
            s = f'{t[i - 1]:.1f} s'
            dr.text((X0, 12), s, font=f_t, fill=(0, 0, 0))
            dr.text((X0 + dr.textlength(s, font=f_t) + 8, 17), f'after the first post-bleach image  ({t[i - 1] + gap:.1f} s after the bleach)',
                    font=f_s, fill=(90, 90, 90))
        vw.write(cv2.cvtColor(np.asarray(im), cv2.COLOR_RGB2BGR))
    vw.release()
    return len(seq)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    seg = pd.read_csv(os.path.join(ROOT, 'segmentation_summary.csv')).set_index('name')
    names = [n for g in GROUPS for n in sorted(included_names()) if n.startswith(g)]
    cells = {}
    for n in names:
        cells[n] = load(n, seg.loc[n])
        print(n, flush=True)
    gap = float((seg.first_post_s - seg.sti_end_s).median())
    for corrected, stem in [(True, 'FRAP_all_cells'), (False, 'FRAP_all_cells_raw')]:
        k = write(cells, corrected, os.path.join(OUT, stem + '.mp4'), gap)
        print(stem, k, 'frames')
