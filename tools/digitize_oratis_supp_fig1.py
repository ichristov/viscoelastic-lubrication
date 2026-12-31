#!/usr/bin/env python3
"""Digitize Fig. 1 of the Supplementary information of Oratis et al. (2025), EPL 149, 63002: tau and N_1 against shear rate.

Panel (a) is the shear stress tau against the shear rate on linear axes, panel (b) the first normal-stress
difference N_1 against the shear rate on logarithmic axes, for six PAM concentrations, whose legend in (a) reads,
from top to bottom, c = 0, 0.010, 0.025, 0.050, 0.075 and 0.100 %. The figure is vector graphics, so nothing is
read from pixels: page 9 of the PDF (the Supplementary information is appended to the article) is converted to
SVG by pdftocairo, and every marker is a filled circle whose outline is given exactly. A data point is the
center of its circle (merged where circles coincide); its series is its fill color, matched to the legend.

Each axis is calibrated by a linear fit of the positions of its major ticks, which are also exact, to the printed
tick values (to their logarithms in (b)); in (b) the minor ticks, at the multiples of 5 s^-1 and at 2, 3, ..., 9
times each decade of N_1, are a check. The largest deviation is written to the CSV. The script also prints, for
each series, the viscosity as the least-squares slope of tau against shear rate through the origin, and psi_1 from
the least-squares fit of N_1 = psi_1 (shear rate)^2, the quadratic fit that the Supplementary information describes.

The article is open access, but its PDF is not redistributed with this repository. Download it from
https://doi.org/10.1209/0295-5075/adbcd2 and pass its path:

    python3 tools/digitize_oratis_supp_fig1.py path/to/Oratis_2025_EPL_149_63002.pdf [--overlay DIR]

With --overlay, the page is also rendered at 600 dpi by pdftoppm and the points read are drawn over it, one
PNG per panel in DIR, as a visual check (keep DIR outside the repository). Needs pdftocairo and pdftoppm
(poppler) and NumPy; Pillow for --overlay. Writes tools/oratis_supp_fig1_digitized.csv.
"""
import glob
import re
import subprocess
import sys
import tempfile

import numpy as np

PDF = sys.argv[1] if len(sys.argv) > 1 else 'Oratis_2025_EPL_149_63002.pdf'
OVERLAY = sys.argv[sys.argv.index('--overlay') + 1] if '--overlay' in sys.argv else None
OUT = 'tools/oratis_supp_fig1_digitized.csv'
PAGE = 9

LEGEND = ['c = 0 %', 'c = 0.010 %', 'c = 0.025 %', 'c = 0.050 %', 'c = 0.075 %', 'c = 0.100 %']   # panel (a), as printed
# the panels, in the coordinates of the figure (the page places it by a translation): the frame, the region of
# the legend (excluded), whether the axes are logarithmic, the major tick values along each axis, and the
# minor tick values used as a check
PANELS = {
    'a': {'box': (24.9, 3.6, 179.2, 118.6), 'legend': (26, 5, 70, 60), 'log': False,
          'x_ticks': [0, 20, 40, 60, 80], 'y_ticks': [70, 60, 50, 40, 30, 20, 10], 'x_minor': [], 'y_minor': [],
          'names': ('shear_rate', 'tau')},
    'b': {'box': (228.6, 3.6, 383.1, 118.8), 'legend': None, 'log': True,
          'x_ticks': [20, 40, 60, 80, 100, 120, 140], 'y_ticks': [1000, 100, 10],
          'x_minor': [25, 30, 35, 45, 50, 55, 65, 70, 75, 85, 90, 95, 105, 110, 115, 125, 130, 135, 145, 150],
          'y_minor': [k*10**m for m in (1, 2, 3) for k in range(1, 10)], 'names': ('shear_rate', 'N1')},
}
TICK_WIDTH, MAJOR, MINOR = 1.00063, 1.5, 0.8        # stroke width and lengths of the ticks
TOUCH = 0.02                                        # points closer than this coincide


def parse_paths(svg):
    """Every <path> of the SVG: fill and stroke colors, stroke width, and its vertices in page coordinates."""
    paths = []
    for tag in re.findall(r'<path[^>]*>', svg):
        d = re.search(r' d="([^"]*)"', tag).group(1)
        matrix = re.search(r'transform="matrix\(([^)]*)\)"', tag)
        a, b, c, dd, e, f = [float(v) for v in matrix.group(1).split(',')] if matrix else [1, 0, 0, 1, 0, 0]
        points, curved = [], False
        for command, numbers in re.findall(r'([MLCZ])([^MLCZ]*)', d):
            values = [float(v) for v in numbers.split()]
            if command == 'C':                          # keep the end point of each Bezier segment
                curved = True
                values = [v for k in range(0, len(values), 6) for v in values[k + 4:k + 6]]
            points += [(values[k], values[k + 1]) for k in range(0, len(values) - 1, 2)]
        points = np.array([(a*x + c*y + e, b*x + dd*y + f) for x, y in points]).reshape(-1, 2)
        fill = re.search(r'fill="(rgb\([^)]*\))"', tag)
        stroke = re.search(r'stroke="(rgb\([^)]*\))"', tag)
        width = re.search(r'stroke-width="([^"]*)"', tag)
        paths.append({'fill': fill.group(1) if fill else None, 'stroke': stroke.group(1) if stroke else None,
                      'width': float(width.group(1)) if width else None, 'points': points, 'curved': curved})
    return paths


def inside(point, box):
    """True if the point lies in the box (x0, y0, x1, y1)."""
    return box is not None and box[0] <= point[0] <= box[2] and box[1] <= point[1] <= box[3]


def segments(paths, width):
    """Straight two-point stroked segments of the given width: (color, first point, second point)."""
    return [(p['stroke'], p['points'][0], p['points'][1]) for p in paths
            if p['stroke'] and p['width'] == width and len(p['points']) == 2 and not p['curved']]


def merge(values):
    """Sorted values, those closer than TOUCH merged into their mean (the ticks on opposite sides of a frame)."""
    groups = []
    for v in sorted(values):
        if groups and v - groups[-1][-1] < TOUCH:
            groups[-1].append(v)
        else:
            groups.append([v])
    return [float(np.mean(g)) for g in groups]


def ticks(paths, panel, length):
    """Positions of the ticks of the given length in the panel: (columns of x ticks, rows of y ticks)."""
    found = [(p['points'][0], p['points'][1]) for p in paths if p['stroke'] and p['width'] == TICK_WIDTH
             and len(p['points']) == 2 and not p['curved'] and abs(np.hypot(*np.ptp(p['points'], axis=0)) - length) < 0.1
             and inside(p['points'][0], panel['box'])]
    return (merge([p[0] for p, q in found if abs(p[0] - q[0]) < TOUCH]),
            merge([p[1] for p, q in found if abs(p[1] - q[1]) < TOUCH]))


def calibrate(paths, panel):
    """Linear maps from figure coordinates to the data (to its log10 in (b)), and the largest deviation of the ticks."""
    (major_x, major_y), (minor_x, minor_y) = ticks(paths, panel, MAJOR), ticks(paths, panel, MINOR)
    f = np.log10 if panel['log'] else np.asarray
    maps = []
    for major, minor, values, minor_values in [(major_x, minor_x, panel['x_ticks'], panel['x_minor']),
                                               (sorted(major_y), sorted(minor_y), panel['y_ticks'], panel['y_minor'])]:
        # a tick on the frame edge may or may not be drawn: keep the major ticks that fit the printed values
        assert len(major) >= len(values), (major, values)
        major = major[:len(values)] if len(major) > len(values) else major
        slope, intercept = np.polyfit(major, f(np.array(values, dtype=float)), 1)
        deviation = np.abs(slope*np.array(major) + intercept - f(np.array(values, dtype=float))).max()
        if minor_values:
            mapped = slope*np.array(minor) + intercept
            targets = f(np.array(sorted(set(minor_values) | set(values)), dtype=float))   # a minor-length tick may sit at a major value
            nearest = np.abs(mapped[:, None] - targets[None, :]).min(axis=1)
            deviation = max(deviation, nearest.max())
        maps.append((slope, intercept, deviation, len(minor)))
    return maps


def markers(paths, panel, colors):
    """Centers of the filled circles of the series' colors in the panel, outside the legend: [(series, center)]."""
    found = []
    for p in paths:
        if p['fill'] in colors and p['curved'] and max(np.ptp(p['points'], axis=0)) < 4:
            center = (p['points'].min(axis=0) + p['points'].max(axis=0))/2
            if inside(center, panel['box']) and not inside(center, panel['legend']):
                k = colors.index(p['fill'])
                if not any(e[0] == k and np.hypot(*(e[1] - center)) < TOUCH for e in found):
                    found.append((k, center))
    return found


def legend_colors(paths, box):
    """The fill colors of the legend markers of panel (a), from top to bottom."""
    rows = {}
    for p in paths:
        if p['fill'] and p['fill'] != 'rgb(0%, 0%, 0%)' and p['curved'] and max(np.ptp(p['points'], axis=0)) < 4:
            center = (p['points'].min(axis=0) + p['points'].max(axis=0))/2
            if inside(center, box):
                rows.setdefault(p['fill'], center[1])
    return sorted(rows, key=rows.get)


def main():
    tmp = tempfile.mkdtemp()
    subprocess.run(['pdftocairo', '-svg', '-f', str(PAGE), '-l', str(PAGE), PDF, tmp + '/page.svg'], check=True)
    svg = open(tmp + '/page.svg').read()
    paths = parse_paths(svg)
    colors = legend_colors(paths, PANELS['a']['legend'])
    assert len(colors) == len(LEGEND), colors

    lines = ['panel,series,legend,shear_rate,value',  # the header first, for numpy.genfromtxt(names=True)
             '# Supplementary Fig. 1 of Oratis et al. (2025), EPL 149, 63002: shear rate in 1/s; value = tau in Pa (a), N1 in Pa (b)',
             f'# page {PAGE} converted to SVG by pdftocairo; marker centers and ticks read from the vector paths; series = legend',
             '# entry of (a), top to bottom, matched by fill color; each axis calibrated on its major ticks (log10 in (b)),',
             '# largest deviation:']
    rows, read = [], {}
    for name, panel in PANELS.items():
        (sx, ix, dx, nx), (sy, iy, dy, ny) = calibrate(paths, panel)
        unit = 'decades' if panel['log'] else 'data units'
        lines.append(f'#   ({name}): x -> {sx:.8f}*x + {ix:.6f}, y -> {sy:.8f}*y + {iy:.6f} ({"log10" if panel["log"] else "linear"}); '
                     f'deviation {max(dx, dy):.1e} {unit} ({nx} + {ny} minor ticks checked)')
        found = markers(paths, panel, colors)
        counts = []
        for k in range(len(colors)):
            centers = sorted([c for kk, c in found if kk == k], key=lambda c: c[0])
            counts.append(len(centers))
            x = np.array([sx*c[0] + ix for c in centers])
            y = np.array([sy*c[1] + iy for c in centers])
            for xi, yi in zip(x, y):
                gx, gy = (10**xi, 10**yi) if panel['log'] else (xi, yi)
                rows.append(f'{name},{k + 1},{LEGEND[k]},{gx:.4f},{gy:.4f}')
            if not panel['log'] and len(x) > 1:
                print(f'({name}) {LEGEND[k]}: {len(x)} points, viscosity (slope through the origin) {np.sum(x*y)/np.sum(x*x):.4f} Pa s')
            if panel['log'] and len(x) > 1:
                g, n = 10**x, 10**y
                print(f'({name}) {LEGEND[k]}: {len(x)} points, psi1 from N1 = psi1 (shear rate)^2, least squares, {np.sum(n*g**2)/np.sum(g**4):.4f} Pa s^2')
            read.setdefault(name, []).extend(centers)
        lines.append(f'#   ({name}): points per series ' + ', '.join(f'{k + 1}: {n}' for k, n in enumerate(counts)))
    open(OUT, 'w').write('\n'.join(lines + rows) + '\n')
    print('\n'.join(lines))
    print(f'{len(rows)} points written to {OUT}')

    if OVERLAY:
        from PIL import Image, ImageDraw
        tx, ty = [float(v) for v in re.search(r'<use xlink:href="#source-[^"]*" transform="matrix\(1, 0, 0, 1, ([^,]*), ([^)]*)\)"', svg).groups()]
        subprocess.run(['pdftoppm', '-f', str(PAGE), '-l', str(PAGE), '-r', '600', '-png', PDF, tmp + '/page'], check=True)
        page = Image.open(sorted(glob.glob(tmp + '/page*.png'))[0]).convert('RGB')
        scale = 600/72
        for name, panel in PANELS.items():
            x0, y0, x1, y1 = panel['box']
            crop = page.crop((int((x0 + tx - 5)*scale), int((y0 + ty - 5)*scale), int((x1 + tx + 5)*scale), int((y1 + ty + 5)*scale)))
            draw = ImageDraw.Draw(crop)
            for cx, cy in read.get(name, []):
                u, v = (cx - x0 + 5)*scale, (cy - y0 + 5)*scale
                draw.line([(u - 20, v), (u + 20, v)], fill=(255, 0, 0), width=3)
                draw.line([(u, v - 20), (u, v + 20)], fill=(255, 0, 0), width=3)
            crop.save(f'{OVERLAY}/oratis_supp_fig1{name}_overlay.png')
        print(f'overlays written to {OVERLAY}')


if __name__ == '__main__':
    main()
