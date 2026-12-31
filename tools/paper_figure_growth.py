#!/usr/bin/env python3
"""Figure 3 of the paper: the growth of the coefficients of the series at first order in c.

The ratio of successive coefficients of the lift, the drag and the surface speed, as -Theta_min^2 a_(n+2)/[a_n (n + 2)^2],
for which the prediction is 1; the inset shows the time Theta that a fluid element of the Newtonian flow takes between the zeros of
the gap, on each streamline, with its smallest value. The coefficients are read from the committed CSV, and the two
functions that compute Theta are copied from THE STRESS AS AN INTEGRAL OVER THE PAST of
notebooks/oldroydb_cylinder_dilute.ipynb. The figure is drawn larger than it prints and is included at the scale
0.848, so that the lettering of the figures of the paper prints at one size. Run from the root of the repository:

    python3 tools/paper_figure_growth.py

Needs NumPy, SciPy and Matplotlib. Reads tools/oldroydb_cylinder_dilute_coefficients.csv. Writes
figures/paper_growth.pdf.
"""
import csv
import os
from fractions import Fraction

import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from scipy.integrate import quad
from scipy.optimize import brentq


SOURCE = 'tools/oldroydb_cylinder_dilute_coefficients.csv'
SERIES = [('L', 'lift', '#0072B2'), ('D', 'drag', '#D55E00'), ('w', 'surface speed', '#009E73')]
# the style of the figures of the paper: Computer Modern, ticks inside on all four sides
JOURNAL = {'font.family': 'serif', 'font.serif': ['cmr10', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
           'axes.unicode_minus': False, 'axes.formatter.use_mathtext': True, 'font.size': 8,
           'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 6.5,
           'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
           'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True}

# ---------------------------------------- copied from notebooks/oldroydb_cylinder_dilute.ipynb, THE STRESS AS AN INTEGRAL OVER THE PAST
def transit_time(minus_psi):
    """The size of the imaginary time a fluid element takes from x = -i to x = +i on the streamline psi = -minus_psi."""
    def slowness(chi_):
        H_ = 1 - chi_**2                                  # h on x = i chi; eta_ = y/h on the streamline; the result is 1/|u0|
        eta_ = brentq(lambda e: H_*e + 2*(1 - H_)*e**2 - (4 - 3*H_)*e**3/3 - minus_psi, 0, 1, xtol=1e-15)
        return H_/((1 - eta_)*(H_ + (4 - 3*H_)*eta_))
    return 2*quad(slowness, 0, 1, epsabs=1e-12, epsrel=1e-12, limit=400)[0]

def smallest_transit_time():
    """The smallest transit time over the streamlines through the gap, -2/3 < psi < 0, and the psi at which it is reached."""
    grid = np.linspace(0.02, 0.64, 32)
    k = int(np.argmin([transit_time(m) for m in grid]))
    a, b, golden = grid[k - 1], grid[k + 1], (np.sqrt(5) - 1)/2
    while b - a > 1e-9:                                   # golden-section search between the neighbors of the smallest
        c1, c2 = b - golden*(b - a), a + golden*(b - a)
        a, b = (a, c2) if transit_time(c1) < transit_time(c2) else (c1, b)
    return transit_time((a + b)/2), -(a + b)/2
# ----------------------------------------

theta_min, psi_min = smallest_transit_time()
print(f'smallest Theta = {theta_min:.4f}, on Psi = {psi_min:.4f}; -1/Theta^2 = {-1/theta_min**2:.4f}')
rows = [r for r in csv.reader(line for line in open(SOURCE) if not line.startswith('#'))][1:]
coefficients = {key: {int(n): Fraction(v) for s, q, n, v in rows if s == 'free' and q == key} for key, *_ in SERIES}
ORANGE = '#D55E00'

with plt.rc_context(JOURNAL):
    fig, ax = plt.subplots(figsize=(4.1, 2.6))

    # the ratio of successive coefficients over the prediction, and the transit time on each streamline
    off = []
    SHAPE = {'L': ('D', 3.0), 'D': ('P', 3.9), 'w': ('*', 4.8)}   # none of the markers of the data figure; sizes that look alike
    for key, label, color in SERIES:
        marker, size = SHAPE[key]
        orders = sorted(n for n, v in coefficients[key].items() if v != 0)
        points = [(n, -theta_min**2*float(coefficients[key][n + 2]/coefficients[key][n])/(n + 2)**2)
                  for n in orders if n + 2 in coefficients[key]]
        ax.plot([p[0] for p in points], [p[1] for p in points], marker=marker, color=color, markersize=size, markeredgewidth=0,
                linestyle=(0, (4, 3)), linewidth=0.35, label=label)                       # thin dashes: a guide to the eye
        off += [(label, n, v) for n, v in points if v > 1.42]
    ax.axhline(1, color='0.5', linewidth=0.5, zorder=0)
    ax.set_xlim(0, 60)
    ax.set_ylim(0.9, 1.42)
    for label, n, v in off:                                  # points above the axis are named in the caption, not hidden
        print(f'off scale: {label}, n = {n}: {v:.2f}')
    ax.set_xlabel('$n$')
    ax.set_ylabel(r'$-\Theta_\mathrm{min}^2\,a_{n+2}/[a_n(n + 2)^2]$')
    ax.legend(loc='lower center', frameon=False, ncol=3, columnspacing=1.2, handletextpad=0.4, handlelength=1.8)
    inset = ax.inset_axes([0.43, 0.40, 0.49, 0.50])
    flux = np.concatenate([np.geomspace(1e-6, 0.002, 30), np.linspace(0.002, 0.64, 160)[1:]])   # -psi, from the wall (Theta = 2) to near the cylinder (2/3)
    inset.plot(flux/(2/3), [transit_time(m) for m in flux], color='black', linewidth=0.8)
    inset.plot(-psi_min/(2/3), theta_min, 'o', color=ORANGE, markersize=3.2, markeredgewidth=0)
    inset.set_xlim(0, 1)
    inset.set_ylim(1.2, 3.2)
    inset.set_xlabel(r'$\Psi/Q_0$', fontsize=7, labelpad=1)
    inset.set_ylabel(r'$\Theta$', fontsize=7, labelpad=1)
    inset.tick_params(labelsize=6.5, length=2)
    inset.axhline(theta_min, color=ORANGE, linewidth=0.4, zorder=1)          # a thin line through the minimum, with its value
    inset.text(0.97, theta_min - 0.04, rf'$\Theta_\mathrm{{min}} = {theta_min:.4f}$', fontsize=7, ha='right', va='top')

    os.makedirs('figures', exist_ok=True)
    fig.savefig('figures/paper_growth.pdf', bbox_inches='tight')
print('wrote figures/paper_growth.pdf')
