#!/usr/bin/env python3
"""Digitize Fig. 3(a) and 3(b) of Oratis et al. (2025), EPL 149, 63002: U against U_St and against U_th, cylinders.

The figure is vector graphics, so nothing is read from pixels: page 6 of the PDF is converted to SVG by
pdftocairo, and every marker is a filled path whose vertices are given exactly. A data point is the center of
the bounding box of its marker (merged where markers coincide). Its shape (square, circle, or a triangle
pointing down, up, left or right) is read from the vertices, and its fill color from the path; the colors are
matched to the legend of panel (b), whose three rows read, from top to bottom, psi_1 = 0.07, 0.13 and
0.13 Pa s^2, and the shapes to the legend of panel (a): down, Aluminum (R = 0.6 cm); left, Aluminum
(R = 1.0 cm); right, Aluminum (R = 1.6 cm); circle, Brass (R = 0.5 cm); square, Steel (R = 0.7 cm). Panel (a)
also has triangles pointing up, which its legend does not list; they are written with that shape and no name.

Both axes of both panels are logarithmic. Each is calibrated by a linear fit of the positions of its major
(decade) ticks, which are also exact, to the logarithm of the printed tick values; the minor ticks, at
2, 3, ..., 9 times each decade, are then a check, and the largest deviation of either is written to the CSV,
in decades. The red line of panel (b), U = U_th, is a second check.

The article is open access, but its PDF is not redistributed with this repository. Download it from
https://doi.org/10.1209/0295-5075/adbcd2 and pass its path:

    python3 tools/digitize_oratis_fig3.py path/to/Oratis_2025_EPL_149_63002.pdf [--overlay DIR]

With --overlay, the page is also rendered at 600 dpi by pdftoppm and the points read are drawn over it, one
PNG per panel in DIR, as a visual check (keep DIR outside the repository). Needs pdftocairo and pdftoppm
(poppler) and NumPy; Pillow for --overlay. Writes tools/oratis_fig3_digitized.csv.
"""
import glob
import re
import subprocess
import sys
import tempfile

import numpy as np

PDF = sys.argv[1] if len(sys.argv) > 1 else 'Oratis_2025_EPL_149_63002.pdf'
OVERLAY = sys.argv[sys.argv.index('--overlay') + 1] if '--overlay' in sys.argv else None
OUT = 'tools/oratis_fig3_digitized.csv'
PAGE = 6

COLOR_LEGEND = ['psi1 = 0.07', 'psi1 = 0.13', 'psi1 = 0.13']            # panel (b), top to bottom, as printed
SHAPE_LEGEND = {'down': 'Aluminum (R = 0.6 cm)', 'left': 'Aluminum (R = 1.0 cm)', 'right': 'Aluminum (R = 1.6 cm)',
                'circle': 'Brass (R = 0.5 cm)', 'square': 'Steel (R = 0.7 cm)', 'up': ''}   # panel (a), as printed
# the panels, in PDF points with y downward: the frame, the region of the legend (excluded), and the decades of
# the major ticks along each axis
PANELS = {
    'a': {'box': (86.8, 89.7, 208.1, 172.6), 'legend': (88, 91, 142, 121), 'x_decades': [1, 2], 'y_decades': [1, 0, -1],
          'x_name': 'U_St'},
    'b': {'box': (248.8, 89.8, 368.2, 170.6), 'legend': (294, 147, 368, 168), 'x_decades': [-1, 0, 1, 2],
          'y_decades': [1, 0, -1], 'x_name': 'U_th'},
}
TICK_WIDTH, MAJOR, MINOR = 0.557, 1.2, 0.6         # stroke width and lengths of the ticks, in pt
RED = 'rgb(93.022156%, 11.964417%, 13.954163%)'     # the line U = U_th of panel (b)
EDGE = 'rgb(6.459045%, 5.915833%, 5.220032%)'       # marker edges and text, not data
TOUCH = 0.02                                        # points closer than this (in pt) coincide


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
             and len(p['points']) == 2 and not p['curved'] and abs(np.hypot(*np.ptp(p['points'], axis=0)) - length) < 0.05
             and inside(p['points'][0], panel['box'])]
    return (merge([p[0] for p, q in found if abs(p[0] - q[0]) < TOUCH]),
            merge([p[1] for p, q in found if abs(p[1] - q[1]) < TOUCH]))


def calibrate(paths, panel):
    """log10 of the data as linear maps of page coordinates, from the decade ticks; deviations of all ticks, in decades."""
    (major_x, major_y), (minor_x, minor_y) = ticks(paths, panel, MAJOR), ticks(paths, panel, MINOR)
    maps = []
    for major, minor, decades in [(major_x, minor_x, panel['x_decades']), (major_y, minor_y, panel['y_decades'])]:
        decades = sorted(decades) if major == sorted(major) and decades[0] < decades[-1] else decades
        assert len(major) == len(decades), (major, decades)
        slope, intercept = np.polyfit(major, decades, 1)
        logs = slope*np.array(minor) + intercept
        nearest = np.log10(np.round(10**(logs - np.floor(logs)))) + np.floor(logs)   # 2, 3, ..., 9 times a decade
        deviation = max(np.abs(slope*np.array(major) + intercept - decades).max(), np.abs(logs - nearest).max())
        maps.append((slope, intercept, deviation, len(minor)))
    return maps


def shape(points, curved):
    """The marker's shape from its vertices: square, circle, or a triangle pointing down, up, left or right."""
    if curved:
        return 'circle'
    vertices = np.unique(np.round(points, 3), axis=0)
    if len(vertices) == 4:
        return 'square'
    assert len(vertices) == 3, vertices
    x, y = vertices[:, 0], vertices[:, 1]
    at = lambda v, end: int(np.sum(np.abs(v - end) < 0.05))            # vertices at this extreme
    for name, (v, alone, pair) in {'down': (y, y.max(), y.min()), 'up': (y, y.min(), y.max()),
                                   'left': (x, x.min(), x.max()), 'right': (x, x.max(), x.min())}.items():
        if at(v, alone) == 1 and at(v, pair) == 2:                      # y grows downward on the page
            return name
    raise ValueError(vertices)


def markers(paths, panel, colors):
    """Data markers in the panel, outside its legend, merged where they coincide: [(color index, shape, center)]."""
    found = []
    for p in paths:
        if p['fill'] in colors and len(p['points']) >= 3 and max(np.ptp(p['points'], axis=0)) < 5:
            center = (p['points'].min(axis=0) + p['points'].max(axis=0))/2
            if inside(center, panel['box']) and not inside(center, panel['legend']):
                entry = (colors.index(p['fill']), shape(p['points'], p['curved']), center)
                if not any(e[0] == entry[0] and e[1] == entry[1] and np.hypot(*(e[2] - center)) < TOUCH for e in found):
                    found.append(entry)
    return found


def legend_colors(paths, box):
    """The fill colors of the legend rows of panel (b), from top to bottom."""
    rows = {}
    for p in paths:
        if p['fill'] and p['fill'] != EDGE and len(p['points']) >= 3 and max(np.ptp(p['points'], axis=0)) < 5:
            center = (p['points'].min(axis=0) + p['points'].max(axis=0))/2
            if inside(center, box):
                rows.setdefault(p['fill'], center[1])
    return sorted(rows, key=rows.get)


def main():
    tmp = tempfile.mkdtemp()
    subprocess.run(['pdftocairo', '-svg', '-f', str(PAGE), '-l', str(PAGE), PDF, tmp + '/page.svg'], check=True)
    paths = parse_paths(open(tmp + '/page.svg').read())
    colors = legend_colors(paths, PANELS['b']['legend'])
    assert len(colors) == len(COLOR_LEGEND), colors

    lines = ['panel,series,psi1_legend,shape,shape_legend,x_name,x,U',   # the header first, for numpy.genfromtxt(names=True)
             '# Fig. 3(a), (b) of Oratis et al. (2025), EPL 149, 63002: U in cm/s against x = U_St (a) or U_th (b) in cm/s',
             f'# page {PAGE} converted to SVG by pdftocairo; marker centers (bounding-box centers) and ticks read from the vector',
             '# paths; series = row of the legend of (b), matched by fill color; shape_legend = legend of (a), empty if not listed;',
             '# each axis calibrated as log10 on its decade ticks; largest deviation of the decade and minor ticks, in decades:']
    rows, read = [], {}
    for name, panel in PANELS.items():
        (sx, ix, dx, nx), (sy, iy, dy, ny) = calibrate(paths, panel)
        lines.append(f'#   ({name}): log10 {panel["x_name"]} = {sx:.8f}*x + {ix:.6f}, log10 U = {sy:.8f}*y + {iy:.6f}; '
                     f'deviation {max(dx, dy):.1e} ({nx} + {ny} minor ticks)')
        found = markers(paths, panel, colors)
        for k, kind, center in sorted(found, key=lambda e: (e[0], e[1], e[2][0])):
            x, u = 10**(sx*center[0] + ix), 10**(sy*center[1] + iy)
            rows.append(f'{name},{k + 1},{COLOR_LEGEND[k]},{kind},{SHAPE_LEGEND[kind]},{panel["x_name"]},{x:.4f},{u:.4f}')
            read.setdefault(name, []).append((k, kind, center, x, u))
        counts = {}
        for k, kind, _, _, _ in read[name]:
            counts[(k + 1, kind)] = counts.get((k + 1, kind), 0) + 1
        lines.append(f'#   ({name}): {len(found)} points; per (series, shape): '
                     + ', '.join(f'{k} {kind} {n}' for (k, kind), n in sorted(counts.items())))
        if name == 'b':
            red = [p['points'] for p in paths if p['stroke'] == RED and inside(p['points'][0], panel['box'])]
            ends = np.vstack(red)
            off = np.abs((sx*ends[:, 0] + ix) - (sy*ends[:, 1] + iy)).max()
            lines.append(f'#   (b): the red line U = U_th, at its {len(ends)} vertices: largest |log10 U - log10 U_th| = {off:.1e}')
    open(OUT, 'w').write('\n'.join(lines + rows) + '\n')
    print('\n'.join(lines))
    print(f'{len(rows)} points written to {OUT}')

    if OVERLAY:
        from PIL import Image, ImageDraw
        subprocess.run(['pdftoppm', '-f', str(PAGE), '-l', str(PAGE), '-r', '600', '-png', PDF, tmp + '/page'], check=True)
        page = Image.open(sorted(glob.glob(tmp + '/page*.png'))[0]).convert('RGB')
        scale = 600/72
        for name, panel in PANELS.items():
            x0, y0, x1, y1 = panel['box']
            crop = page.crop((int((x0 - 5)*scale), int((y0 - 5)*scale), int((x1 + 5)*scale), int((y1 + 5)*scale)))
            draw = ImageDraw.Draw(crop)
            for _, _, (cx, cy), _, _ in read.get(name, []):
                u, v = (cx - x0 + 5)*scale, (cy - y0 + 5)*scale
                draw.line([(u - 20, v), (u + 20, v)], fill=(255, 0, 0), width=3)
                draw.line([(u, v - 20), (u, v + 20)], fill=(255, 0, 0), width=3)
            crop.save(f'{OVERLAY}/oratis_fig3{name}_overlay.png')
        print(f'overlays written to {OVERLAY}')


if __name__ == '__main__':
    main()
