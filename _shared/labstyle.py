"""Shared figure style for every skill. Rules: _shared/FIGURES.md.

    # in a skill script (works through symlinked skill folders):
    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', '..', '..', '_shared'))
    import labstyle
    labstyle.setup()
    fig, ax = labstyle.figure('single')     # or 'double', 'triple', 'full'; nrows=, ncols=
    ... plot with labstyle.COLORS / labstyle.STAGES ...
    labstyle.save(fig, 'out/efficiency', caption='Step 2 = 160/(160+90), molar, top strand.')

save() writes <stem>.pdf (vector master, editable text) and <stem>.png (preview for Notion/Slack),
writes the caption to <stem>.caption.txt, and runs check(). Problems are printed; with
strict=True (or LABSTYLE_STRICT=1) they raise.
"""
import io
import itertools
import math
import os
import secrets
import stat
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors as mcolors, font_manager
from matplotlib.image import AxesImage
from matplotlib.text import Text

# ---------------------------------------------------------------- palette
# Stage / magnitude family (dark = furthest along / most). Same meaning in every figure.
STAGES = ['#0b3d91', '#2a78d6', '#8fb8ea', '#cfe0f6']
# The full okabe-ito set, in the order OSI records it.
OKABE_ITO = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000']
# Categorical, fixed order: the six okabe-ito colours FigSmith uses. Every pair passes FIG-004; yellow is
# left out because it is too close to orange for deuteranopes. Assign by entity, never by rank; a filter
# must not repaint survivors.
COLORS = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00']
BLUE, ORANGE, GREEN, PURPLE, SKY, VERMILION = COLORS
GREY = '#6b6b6b'             # neutral: no-signal points, fit lines
INK, MUTED, RULE = '#222222', '#666666', '#dddddd'
TARGET = '#888888'           # reference / target lines (dashed)

# ---------------------------------------------------------------- sizes (inches)
SIZES = {
    'single': (3.5, 2.6),    # one panel
    'double': (7.0, 2.6),    # two panels in a row
    'triple': (7.0, 2.4),    # three panels in a row
    'full':   (7.0, 4.8),    # 2 x 2 or a tall panel
    'image':  (3.5, 3.0),    # gel / micrograph with labels
}
MAX_W, MAX_H = 7.2, 9.0
MIN_FONT = 7.0
MIN_DELTA_E = 12.0           # FIG-004: smallest CIEDE2000 between two colours, protan and deutan
FONTS = ['Arimo', 'Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans']   # same widths except DejaVu
SYMBOLS = ['STIX Two Math', 'DejaVu Sans']                                  # glyphs the text font lacks
_ALLOWED_FONTS_LOWER = {f.lower() for f in (FONTS + SYMBOLS)}
_NEUTRAL_HEX = {mcolors.to_hex(c) for c in (INK, GREY, MUTED, TARGET, RULE, '#ffffff', '#000000')}


def _families():
    installed = {f.name for f in font_manager.fontManager.ttflist}
    text = next(f for f in FONTS if f in installed or f == 'DejaVu Sans')
    return text, list(dict.fromkeys([text] + [f for f in SYMBOLS if f in installed]))


def setup():
    text, families = _families()
    plt.rcParams.update({
        'font.family': families,
        'mathtext.fontset': 'custom', 'mathtext.rm': text, 'mathtext.it': f'{text}:italic',
        'mathtext.bf': f'{text}:bold', 'mathtext.fallback': 'stix',
        'font.size': 7, 'axes.titlesize': 8, 'axes.labelsize': 7,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
        'axes.titleweight': 'normal', 'axes.titlelocation': 'left',
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
        'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': INK, 'ytick.color': INK,
        'axes.grid': False, 'grid.color': RULE, 'grid.linewidth': 0.4,
        'lines.linewidth': 1.0, 'lines.markersize': 4, 'errorbar.capsize': 2,
        'legend.frameon': False, 'legend.handlelength': 1.2, 'legend.borderaxespad': 0.2,
        'axes.prop_cycle': matplotlib.cycler(color=COLORS),
        'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
        'figure.facecolor': 'white', 'savefig.facecolor': 'white',
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',   # editable text in Illustrator
    })


def figure(kind='single', nrows=1, ncols=None, size=None, **kw):
    """Fixed-size figure with constrained layout. kind sets the size; 'double'/'triple' default to 2/3
    panels in a row unless ncols is given (ncols=1 gives one wide panel)."""
    setup()
    w, h = size or SIZES[kind]
    if ncols is None:
        ncols = {'double': 2, 'triple': 3}.get(kind, 1)
    return plt.subplots(nrows, ncols, figsize=(w, h), layout='constrained', **kw)


def panel_label(ax, letter):
    ax.text(-0.02, 1.02, letter, transform=ax.transAxes, ha='right', va='bottom', fontsize=8, fontweight='bold')


def empty(ax, msg='not in export'):
    """Mark a panel whose data is missing instead of drawing blank axes."""
    ax.set_xticks([]); ax.set_yticks([])
    [sp.set_visible(False) for sp in ax.spines.values()]
    ax.text(0.5, 0.5, msg, transform=ax.transAxes, ha='center', va='center', fontsize=7, color=MUTED)


def target_line(ax, y, label=None):
    ax.axhline(y, ls=(0, (3, 2)), lw=0.7, color=TARGET, zorder=0)
    if label:
        ax.annotate(label, (1, y), xycoords=('axes fraction', 'data'), xytext=(0, 2), textcoords='offset points',
                    ha='right', va='bottom', fontsize=7, color=MUTED)


def bar_labels(ax, bars, fmt='{:.0f}', prefix=None, inside=True):
    """Value labels on bars: inside the top when the bar is tall enough, else just above."""
    ymax = ax.get_ylim()[1]
    for i, b in enumerate(bars):
        v = b.get_height()
        if v != v:
            continue
        txt = (prefix[i] if prefix else '') + fmt.format(v)
        x = b.get_x() + b.get_width() / 2
        if inside and v > 0.12 * ymax:
            ax.text(x, v - 0.02 * ymax, txt, ha='center', va='top', fontsize=7, fontweight='bold',
                    color='white' if np.dot(mcolors.to_rgb(b.get_facecolor()), (0.3, 0.59, 0.11)) < 0.6 else INK)
        else:
            ax.text(x, v + 0.01 * ymax, txt, ha='center', va='bottom', fontsize=7, color=INK)


def group_axis(ax, positions, labels, groups, y=-0.16):
    """Tick labels per bar plus a bold group label underneath. groups: [(label, [positions])]."""
    ax.set_xticks(positions)
    ax.set_xticklabels(labels)
    ax.tick_params(axis='x', length=0)
    for lab, xs in groups:
        ax.text(sum(xs) / len(xs), y, lab, transform=ax.get_xaxis_transform(), ha='center', va='top',
                fontsize=7, fontweight='bold')


# ---------------------------------------------------------------- colour vision (same math as FigSmith FIG-004)
_CVD = {'protan': [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
        'deutan': [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]]}
_XYZ = [[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750], [0.0193339, 0.1191920, 0.9503041]]


def _lab(color, mode):
    c = np.array(mcolors.to_rgb(color))
    lin = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    t = np.array(_XYZ) @ np.clip(np.array(_CVD[mode]) @ lin, 0, 1) / [0.95047, 1.0, 1.08883]
    d = 6 / 29
    f = np.where(t > d ** 3, np.cbrt(t), t / (3 * d * d) + 4 / 29)
    return 116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])


def ciede2000(lab1, lab2):
    """CIEDE2000 colour difference, unit weights (Sharma, Wu and Dalal 2005)."""
    (l1, a1, b1), (l2, a2, b2) = lab1, lab2
    c7 = ((math.hypot(a1, b1) + math.hypot(a2, b2)) / 2) ** 7
    g = 1.5 - 0.5 * math.sqrt(c7 / (c7 + 25 ** 7))
    a1, a2 = a1 * g, a2 * g
    c1, c2 = math.hypot(a1, b1), math.hypot(a2, b2)
    h1, h2 = math.degrees(math.atan2(b1, a1)) % 360, math.degrees(math.atan2(b2, a2)) % 360
    grey = c1 * c2 == 0
    dh = 0 if grey else (h2 - h1 + 180) % 360 - 180
    hue = math.radians(h1 + h2 if grey else (h1 + dh / 2) % 360)
    dl, dc, dhh = l2 - l1, c2 - c1, 2 * math.sqrt(c1 * c2) * math.sin(math.radians(dh / 2))
    lm, cm = (l1 + l2) / 2 - 50, (c1 + c2) / 2
    t = (1 - 0.17 * math.cos(hue - math.radians(30)) + 0.24 * math.cos(2 * hue)
         + 0.32 * math.cos(3 * hue + math.radians(6)) - 0.20 * math.cos(4 * hue - math.radians(63)))
    sl, sc, sh = 1 + 0.015 * lm ** 2 / math.sqrt(20 + lm ** 2), 1 + 0.045 * cm, 1 + 0.015 * cm * t
    turn = math.radians(60 * math.exp(-((math.degrees(hue) - 275) / 25) ** 2))
    rt = -math.sin(turn) * 2 * math.sqrt(cm ** 7 / (cm ** 7 + 25 ** 7))
    return math.sqrt((dl / sl) ** 2 + (dc / sc) ** 2 + (dhh / sh) ** 2 + rt * (dc / sc) * (dhh / sh))


def cvd_conflicts(colors):
    """Pairs of different colours that a protan or deutan reader cannot tell apart: [(a, b, delta E)]."""
    out = []
    for a, b in itertools.combinations(dict.fromkeys(mcolors.to_hex(c) for c in colors), 2):
        de = min(ciede2000(_lab(a, m), _lab(b, m)) for m in _CVD)
        if de < MIN_DELTA_E:
            out.append((a, b, round(de, 1)))
    return out


def _extract_rgba(c):
    if c is None:
        return None
    try:
        arr = mcolors.to_rgba_array(c)
    except ValueError:
        return None
    if len(arr) and arr[0][3] > 0:
        return arr[0][:3]
    return None


def _legend_colors(legend):
    out = []
    for h in getattr(legend, 'legend_handles', None) or getattr(legend, 'legendHandles', []):
        candidates = []
        if hasattr(h, 'get_color'):
            candidates.append(h.get_color())
        if hasattr(h, 'get_markerfacecolor'):
            candidates.append(h.get_markerfacecolor())
        if hasattr(h, 'get_facecolor'):
            candidates.append(h.get_facecolor())
        if hasattr(h, 'get_markeredgecolor'):
            candidates.append(h.get_markeredgecolor())
        if hasattr(h, 'get_edgecolor'):
            candidates.append(h.get_edgecolor())
        for cand in candidates:
            rgb = _extract_rgba(cand)
            if rgb is not None:
                out.append(rgb)
                break
    return out


def _direct_series_colors(ax):
    """Collect categorical artist colours on an axis (excluding neutral ink/grey/white/rules)."""
    found = []
    for ln in ax.get_lines():
        if not ln.get_visible():
            continue
        for cand in (ln.get_color(), ln.get_markerfacecolor(), ln.get_markeredgecolor()):
            rgb = _extract_rgba(cand)
            if rgb is not None:
                hx = mcolors.to_hex(rgb)
                if hx not in _NEUTRAL_HEX:
                    found.append(hx)
                break
    patch_colors = []
    for p in ax.patches:
        if not p.get_visible():
            continue
        rgb = _extract_rgba(p.get_facecolor())
        if rgb is not None:
            hx = mcolors.to_hex(rgb)
            if hx not in _NEUTRAL_HEX and hx not in patch_colors:
                patch_colors.append(hx)
    if len(patch_colors) <= 12:
        found.extend(patch_colors)
    for col in ax.collections:
        if not col.get_visible() or isinstance(col, AxesImage) or getattr(col, 'cmap', None) is not None and col.get_array() is not None:
            continue
        fc = col.get_facecolor()
        if len(fc) == 1 and fc[0][3] > 0:
            hx = mcolors.to_hex(fc[0][:3])
            if hx not in _NEUTRAL_HEX:
                found.append(hx)
    return list(dict.fromkeys(found))


def _data_panel_count(fig):
    """Count distinct data panels, ignoring colorbars and twin axes sharing a bounding box."""
    panels = set()
    for ax in fig.axes:
        if getattr(ax, '_colorbar', None) is not None or ax.get_label() == '<colorbar>':
            continue
        b = ax.get_position().bounds
        panels.add(tuple(round(v, 2) for v in b))
    return len(panels)


def _check_text_font(t):
    """Verify text uses an approved font family from FONTS + SYMBOLS (FIG-003)."""
    fams = [f for f in t.get_fontfamily() if f]
    generic = {'sans-serif', 'sans'}
    explicit = [f for f in fams if f.lower() not in generic]
    if explicit and not any(f.lower() in _ALLOWED_FONTS_LOWER for f in explicit):
        return f'disallowed font family {explicit[0]!r}; use {", ".join(FONTS)}'
    try:
        fp = font_manager.findfont(t.get_fontproperties(), fallback_to_default=True)
        resolved = font_manager.get_font(fp).family_name
        if resolved and resolved.lower() not in _ALLOWED_FONTS_LOWER:
            return f'disallowed resolved font {resolved!r}; use {", ".join(FONTS)}'
    except Exception:
        pass
    return None


def _obb_overlap(bb_i, rot_i, fs_i, bb_j, rot_j, fs_j, dpi):
    """2D Separating-Axis test for oriented text bounding boxes (handles any rotation angle 0..180)."""
    def obb(bb, deg, fs):
        cx, cy = 0.5 * (bb.x0 + bb.x1), 0.5 * (bb.y0 + bb.y1)
        th = math.radians(deg % 180)
        ux, uy = math.cos(th), math.sin(th)
        vx, vy = -uy, ux
        half_h = max(1.0, 0.45 * fs * dpi / 72.0)
        # Reconstruct half-length from axis-aligned bounding box width/height
        ca, sa = abs(ux), abs(uy)
        est_l1 = (bb.width * 0.98 - 2.0 * half_h * sa) / ca if ca > 0.35 else 0.0
        est_l2 = (bb.height * 0.98 - 2.0 * half_h * ca) / sa if sa > 0.35 else 0.0
        half_l = max(half_h, 0.5 * max(est_l1, est_l2))
        return cx, cy, (ux, uy), (vx, vy), half_l, half_h

    cxi, cyi, ui, vi, li, hi = obb(bb_i, rot_i, fs_i)
    cxj, cyj, uj, vj, lj, hj = obb(bb_j, rot_j, fs_j)
    dx, dy = cxj - cxi, cyj - cyi
    for ax_x, ax_y in (ui, vi, uj, vj):
        dist = abs(dx * ax_x + dy * ax_y)
        ri_proj = li * abs(ui[0] * ax_x + ui[1] * ax_y) + hi * abs(vi[0] * ax_x + vi[1] * ax_y)
        rj_proj = lj * abs(uj[0] * ax_x + uj[1] * ax_y) + hj * abs(vj[0] * ax_x + vj[1] * ax_y)
        if dist >= ri_proj + rj_proj:
            return False
    return True


# ---------------------------------------------------------------- checks
def _texts(fig):
    """Visible, non-empty texts that are actually drawn (tick labels outside the view limits are skipped)."""
    ticklabels, drawn = set(), []
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                for lab in (tick.label1, tick.label2):
                    ticklabels.add(id(lab))
                    loc = tick.get_loc()
                    if (lab.get_visible() and lab.get_text().strip() and loc is not None
                            and lo - 1e-9 * abs(hi - lo) <= loc <= hi + 1e-9 * abs(hi - lo)):
                        drawn.append(lab)
    for t in fig.findobj(Text):
        if id(t) in ticklabels:
            continue
        if t.get_visible() and t.get_text().strip() and t.get_alpha() != 0:
            drawn.append(t)
    return drawn


def check(fig):
    """Return a list of rule violations (see FIGURES.md)."""
    issues = []
    w, h = fig.get_size_inches()
    if w > MAX_W + 0.01 or h > MAX_H + 0.01:
        issues.append(f'figure is {w:.1f} x {h:.1f} in; max {MAX_W} x {MAX_H}')
    if plt.rcParams.get('pdf.fonttype') != 42:
        issues.append(f"pdf.fonttype is {plt.rcParams.get('pdf.fonttype')!r}; must be 42 (editable TrueType)")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    tb = fig.get_tightbbox(r)
    if tb is not None and plt.rcParams.get('savefig.bbox') == 'tight':
        pad = float(plt.rcParams.get('savefig.pad_inches', 0.03) or 0.0)
        tw, th = tb.width + 2 * pad, tb.height + 2 * pad
        if tw > MAX_W + 0.05 or th > MAX_H + 0.05:
            issues.append(f'tight exported figure is {tw:.1f} x {th:.1f} in; max {MAX_W} x {MAX_H}')

    texts = _texts(fig)
    fig_bb = fig.bbox
    clip_tol = 3.0 * fig.dpi / 72.0

    for t in texts:
        if t.get_fontsize() < MIN_FONT - 0.01:
            issues.append(f'font {t.get_fontsize():.1f} pt < {MIN_FONT} pt: "{t.get_text()[:30]}"')
        font_issue = _check_text_font(t)
        if font_issue:
            issues.append(font_issue)
        bb = t.get_window_extent(r)
        if (bb.x0 < fig_bb.x0 - clip_tol or bb.x1 > fig_bb.x1 + clip_tol
                or bb.y0 < fig_bb.y0 - clip_tol or bb.y1 > fig_bb.y1 + clip_tol):
            issues.append(f'text clipped by figure bounds: "{t.get_text()[:30]}"')

    figtexts = [t for t in fig.texts if t.get_text().strip()]
    for t in figtexts:
        if '\n' in t.get_text() or len(t.get_text()) > 120:
            issues.append(f'caption-like text inside the figure ("{t.get_text()[:40]}..."); put it in the caption')
    if fig._suptitle is not None and fig._suptitle.get_text().strip() and _data_panel_count(fig) <= 1:
        issues.append('figure-wide title on a single panel; use the axis title or the caption')

    boxes = [(t, t.get_window_extent(r), t.get_window_extent(r).expanded(0.98, 0.9)) for t in texts]
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            ti, raw_i, a = boxes[i]
            tj, raw_j, b = boxes[j]
            ri, rj = ti.get_rotation() % 180, tj.get_rotation() % 180
            ov = max(0, min(a.x1, b.x1) - max(a.x0, b.x0)) * max(0, min(a.y1, b.y1) - max(a.y0, b.y0))
            if ov <= 4:
                continue
            if (ri not in (0, 90) or rj not in (0, 90)) and not _obb_overlap(
                raw_i, ri, ti.get_fontsize(), raw_j, rj, tj.get_fontsize(), fig.dpi
            ):
                continue
            issues.append(f'text overlap: "{ti.get_text()[:20]}" / "{tj.get_text()[:20]}"')

    # text on top of data markers + axes-clipped text
    for ax in fig.axes:
        ax_bb = ax.get_window_extent(r)
        pts = []
        for ln in ax.get_lines():
            if not ln.get_visible():
                continue
            xy = np.asarray(ln.get_xydata(), dtype=float)
            if not len(xy):
                continue
            has_marker = ln.get_marker() not in (None, '', 'None', ' ')
            if has_marker or len(xy) > 20:
                pts += list(ln.get_transform().transform(xy))
            elif len(xy) >= 3 and ln.get_clip_on():
                rgb = _extract_rgba(ln.get_color())
                if rgb is not None and mcolors.to_hex(rgb) not in _NEUTRAL_HEX:
                    t_xy = ln.get_transform().transform(xy)
                    for k in range(len(t_xy) - 1):
                        p0, p1 = t_xy[k], t_xy[k + 1]
                        if np.all(np.isfinite(p0)) and np.all(np.isfinite(p1)):
                            alphas = np.linspace(0.0, 1.0, 9)[:, None]
                            pts.extend(p0 * (1.0 - alphas) + p1 * alphas)
        for c in ax.collections:
            try:
                off = c.get_offsets()
                if len(off) and c.get_visible():
                    pts += list(c.get_offset_transform().transform(off))
            except Exception:
                pass
        for t in ax.texts:
            if not t.get_text().strip():
                continue
            bb = t.get_window_extent(r)
            ann_clip = getattr(t, 'get_annotation_clip', lambda: True)()
            if t.get_clip_on() and ann_clip is not False and (
                bb.x0 < ax_bb.x0 - clip_tol or bb.x1 > ax_bb.x1 + clip_tol
                or bb.y0 < ax_bb.y0 - clip_tol or bb.y1 > ax_bb.y1 + clip_tol
            ):
                issues.append(f'text clipped by axes bounds: "{t.get_text()[:30]}"')
            pad = 2.0 * fig.dpi / 72          # about a marker radius
            for x, y in pts:
                if bb.x0 - pad < x < bb.x1 + pad and bb.y0 - pad < y < bb.y1 + pad:
                    issues.append(f'text on a data point: "{t.get_text()[:20]}"')
                    break

    seen_leg_ids = set()
    all_legends = []
    for leg in [ax.get_legend() for ax in fig.axes if ax.get_legend()] + list(getattr(fig, 'legends', []) or []):
        if id(leg) not in seen_leg_ids:
            seen_leg_ids.add(id(leg))
            all_legends.append(leg)

    n_legend_entries = sum(len(leg.get_texts()) for leg in all_legends)
    if n_legend_entries > 6:
        issues.append(f'{n_legend_entries} legend entries; split the figure or label directly')
    for leg in all_legends:
        issues += [f'legend colours {a} and {b} look alike to colour-blind readers (delta E {de} < {MIN_DELTA_E:g})'
                   for a, b, de in cvd_conflicts(_legend_colors(leg))]
    for ax in fig.axes:
        if not ax.get_legend() and not getattr(fig, 'legends', None):
            issues += [f'series colours {a} and {b} look alike to colour-blind readers (delta E {de} < {MIN_DELTA_E:g})'
                       for a, b, de in cvd_conflicts(_direct_series_colors(ax))]
    return sorted(set(issues))


_SAVED = {}      # absolute stem -> record, for the run summary (osi_run.py)


def saved(outdir):
    """Records of the figures saved into outdir since forget(outdir)."""
    return [r for stem, r in _SAVED.items() if os.path.dirname(stem) == os.path.abspath(outdir)]


def forget(outdir):
    for stem in [s for s in _SAVED if os.path.dirname(s) == os.path.abspath(outdir)]:
        del _SAVED[stem]


_MACOS_ROOT_SYMLINKS = frozenset({
    ('/var', 'private/var'),
    ('/tmp', 'private/tmp'),
    ('/etc', 'private/etc'),
})


def _check_no_symlink_ancestors(path):
    p = os.path.abspath(os.fspath(path))
    parts = [seg for seg in p.split(os.sep) if seg]
    cur = os.sep
    for idx, seg in enumerate(parts):
        cur = os.path.join(cur, seg)
        if os.path.islink(cur):
            if idx == 0:
                try:
                    if (cur, os.readlink(cur)) in _MACOS_ROOT_SYMLINKS:
                        continue
                except OSError:
                    pass
            raise ValueError(f'refusing to write figure output through symlink: {os.path.basename(cur)}')
    return p


def _atomic_write_file(path, payload, mode=0o600):
    target = _check_no_symlink_ancestors(path)
    parent = os.path.dirname(target)
    if os.path.lexists(target) and not stat.S_ISREG(os.lstat(target).st_mode):
        raise ValueError(f'refusing to overwrite non-regular figure output: {os.path.basename(target)}')
    if parent:
        os.makedirs(parent, exist_ok=True)
        _check_no_symlink_ancestors(parent)
    tmp_path = os.path.join(parent, f'.{os.path.basename(target)}.tmp.{os.getpid()}.{secrets.token_hex(6)}')
    fd = os.open(tmp_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, 'O_NOFOLLOW', 0), mode)
    try:
        try:
            os.fchmod(fd, mode)
        except OSError:
            pass
        with os.fdopen(fd, 'wb') as fh:
            fh.write(payload)
            fh.flush()
            os.fsync(fh.fileno())
        if os.path.lexists(target) and (os.path.islink(target) or not stat.S_ISREG(os.lstat(target).st_mode)):
            raise ValueError(f'refusing to overwrite non-regular figure output: {os.path.basename(target)}')
        os.replace(tmp_path, target)
    except BaseException:
        try:
            if os.path.lexists(tmp_path):
                os.unlink(tmp_path)
        except OSError:
            pass
        raise


def save(fig, stem, caption=None, png=True, strict=None, quiet=False, require_caption=None):
    """Write <stem>.pdf (+ .png, + .caption.txt) after checking the figure against FIGURES.md."""
    stem_str = os.fspath(stem)
    env_strict = os.environ.get('LABSTYLE_STRICT', '').strip() == '1'
    strict = True if env_strict else (bool(strict) if strict is not None else False)
    must_have_caption = True if env_strict else (strict if require_caption is None else bool(require_caption))
    issues = check(fig)
    cleaned_caption = textwrap.dedent(caption).strip() if isinstance(caption, str) else ''
    if must_have_caption and not cleaned_caption:
        issues = sorted(set(issues + [f'missing caption sidecar: pass caption=... to write {os.path.basename(stem_str)}.caption.txt']))
    if issues:
        msg = f'{os.path.basename(stem_str)}: ' + '; '.join(issues)
        if strict:
            plt.close(fig)
            raise ValueError('figure rules: ' + msg)
        if not quiet:
            print('FIGURE WARNING', msg)
    pdf_buf = io.BytesIO()
    fig.savefig(pdf_buf, format='pdf')
    _atomic_write_file(stem_str + '.pdf', pdf_buf.getvalue())
    if png:
        png_buf = io.BytesIO()
        fig.savefig(png_buf, format='png', dpi=300)
        _atomic_write_file(stem_str + '.png', png_buf.getvalue())
    if cleaned_caption:
        _atomic_write_file(stem_str + '.caption.txt', (cleaned_caption + '\n').encode('utf-8'))
    plt.close(fig)
    name = os.path.basename(stem_str)
    _SAVED[os.path.abspath(stem_str)] = dict(pdf=name + '.pdf', png=name + '.png' if png else None,
                                             captionFile=name + '.caption.txt' if cleaned_caption else None,
                                             styleAudit=dict(status='flagged' if issues else 'pass', issues=issues))
    return issues
