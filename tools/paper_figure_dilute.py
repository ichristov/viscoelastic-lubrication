#!/usr/bin/env python3
"""Figure 2 of the paper: the lift, the change of the drag and the rotation rate at first order in c, at any De.

Three panels: the lift and the surface speed over the first term of their series, and the change of the drag
(D - D0)/(pi c) itself, each with an inset over 0 <= De <= 1 that adds the first two terms of the series, the
Borel-Pade sum of the series at c = 2/5 and, for the lift and the surface speed, a bar where the first term is 10 percent
off. The main panels mark the zero
of the lift, the De up to which the result at first order in c may be applied at c = 0.3, and the range of De0 of the
sliding experiments. Everything is computed from the committed CSVs, except that range, which is recorded from the
notebook that prints it; the Borel-Pade functions are copied from the notebooks. The figure is
drawn at the width of the text of the paper. Run from the root of the repository (about ten seconds):

    python3 tools/paper_figure_dilute.py

Needs NumPy, SciPy, SymPy, mpmath and Matplotlib. Reads tools/oldroydb_cylinder_dilute_coefficients.csv,
tools/oldroydb_cylinder_dilute_benchmark.csv, tools/oldroydb_cylinder_dilute_checks.csv,
tools/oldroydb_cylinder_dilute_first_order.csv and tools/oldroydb_cylinder_finite_c_coefficients.csv. Writes
figures/paper_dilute.pdf.
"""
import csv
import os
from fractions import Fraction

import numpy as np
import sympy as sp
import mpmath as mp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt


# Copied from notebooks/oldroydb_cylinder_dilute.ipynb (from notebooks/oldroydb_cylinder_series.ipynb): the Borel-Pade
# summation
mp.mp.dps = 15
zeta = sp.Symbol('zeta')

def pade_fractions(a, m, n):
    """Exact [m/n] Pade approximant of sum_k a_k z^k, in Fractions: (numerator, denominator), or None."""
    if n == 0:
        return [Fraction(v) for v in a[:m + 1]], [Fraction(1)]
    A = [[Fraction(a[m + i - j]) if m + i - j >= 0 else Fraction(0) for j in range(1, n + 1)] + [-Fraction(a[m + i])]
         for i in range(1, n + 1)]
    for col in range(n):                                    # Gauss-Jordan elimination, exact
        pivot = next((r for r in range(col, n) if A[r][col] != 0), None)
        if pivot is None:
            return None
        A[col], A[pivot] = A[pivot], A[col]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]/A[col][col]
                A[r] = [x - f*y for x, y in zip(A[r], A[col])]
    q = [Fraction(1)] + [A[i][n]/A[i][i] for i in range(n)]
    p = [sum(q[j]*Fraction(a[k - j]) for j in range(min(k, n) + 1)) for k in range(m + 1)]
    return p, q

def borel(a, p):
    """The coefficients a_k/(p k)! of the Borel transform of sum_k a_k x^(p k), a series in zeta = xi^p."""
    return [Fraction(v)/int(sp.factorial(p*k)) for k, v in enumerate(a)]

def poles_on_path(q):
    """The number of zeros of the polynomial q (coefficients from low to high) on the positive real axis, exactly."""
    return sp.Poly([sp.Rational(v.numerator, v.denominator) for v in q[::-1]], zeta).count_roots(0, None)

def borel_family(a, p, M):
    """The near-diagonal approximants of the Borel transform of the first M terms: those usable, and those excluded."""
    b = borel(a[:M], p)
    usable, excluded = {}, {}
    for K in range(M - 8, M):
        for m in [K//2, (K + 1)//2] if K % 2 else [K//2]:
            pq = pade_fractions(b, m, K - m)
            if pq is None or poles_on_path(pq[1]):
                excluded[(m, K - m)] = pq
            else:
                usable[(m, K - m)] = pq
    return usable, excluded

def laplace_borel(pq, x, p):
    """int_0^inf e^-s B((x s)^p) ds for an approximant pq of the Borel transform B with no pole on the path."""
    P = [mp.mpf(v.numerator)/v.denominator for v in pq[0]][::-1]
    Q = [mp.mpf(v.numerator)/v.denominator for v in pq[1]][::-1]
    return float(mp.quad(lambda s: mp.exp(-s)*mp.polyval(P, (x*s)**p)/mp.polyval(Q, (x*s)**p), [0, 1, 10, mp.inf]))

# the committed data: the coefficients at first order in c (free cylinder), the benchmark sweep and the checks
read = lambda path: [r for r in csv.reader(line for line in open(path) if not line.startswith('#'))][1:]
FIRST = {'L': 1, 'D': 2, 'w': 2}                                   # the order of the first nonzero term
dilute_coefficients = {}
for key in FIRST:
    terms = {int(n): Fraction(v) for s, q, n, v in read('tools/oldroydb_cylinder_dilute_coefficients.csv') if s == 'free' and q == key}
    dilute_coefficients[key] = [terms[n] for n in range(FIRST[key], max(terms) + 1, 2)]
sweep = np.array([[float(v) for v in r] for r in read('tools/oldroydb_cylinder_dilute_benchmark.csv')])
COLUMNS = ['De', 'X', 'N_gap', 'N_turn', 'rtol', 'held_q', 'held_L', 'held_D', 'held_T', 'free_q', 'free_w', 'free_L', 'free_D',
           'area', 'eigen', 'det']
col = {k: i for i, k in enumerate(COLUMNS)}
best = {r[0]: r for r in sweep if r[1] == 160 and r[2] == 40 and r[3] == 16 and r[4] == 1e-8}
checks = read('tools/oldroydb_cylinder_dilute_checks.csv')

De_sweep = np.array(sorted(best))
sign_rows = [c for c in checks if c[0] == 'sign' and c[2:6] == ['160', '40', '16', '1e-08']]
pts = sorted((float(c[1]), float(c[7])) for c in sign_rows)
roots = np.roots(np.polyfit([p[0] for p in pts], [p[1] for p in pts], 3))
lift_zero = [r.real for r in roots if abs(r.imag) < 1e-12 and pts[0][0] <= r.real <= pts[-1][0]][0]
print(f'the lift at first order in c vanishes at De = {lift_zero:.4f}')

# the result at first order in c as a curve: a cubic spline of each quantity over the first term of its series, 1 at De = 0
FIRST_TERM = {'L': lambda De: 0.5*De, 'D': lambda De: -6/35*De**2, 'w': lambda De: -13/70*De**2}   # the first term, over pi c or c
COLUMN = {'L': 'free_L', 'D': 'free_D', 'w': 'free_w'}
RATIO = {key: CubicSpline(np.concatenate([[0], De_sweep]),
                          np.concatenate([[1], [best[De][col[COLUMN[key]]]/FIRST_TERM[key](De) for De in De_sweep]])) for key in FIRST}
full = lambda key, De: RATIO[key](De)*FIRST_TERM[key](De)                     # L/(pi c), (D - D0)/(pi c), w/c
two_terms = lambda key, De: float(dilute_coefficients[key][0])*De**FIRST[key] + float(dilute_coefficients[key][1])*De**(FIRST[key] + 2)

# the De at which the first term is 10 percent off (tools/oldroydb_cylinder_dilute_first_order.csv)
TEN_PERCENT = {q: float(De) for q, De, _ in read('tools/oldroydb_cylinder_dilute_first_order.csv')}
# the De up to which the first-order-in-c result may be applied at c = 0.3, close to the liquids of the experiments
# (0.30 to 0.35): the relative change of the drag and the surface speed, both times c, below 0.3, as in
# notebooks/oratis_2025_cylinder_incline.ipynb (THE THEORY AT FIRST ORDER IN c)
C_SHOWN, APPLICABILITY_LIMIT = 0.3, 0.3
C_LIMIT = brentq(lambda De: max(C_SHOWN*full('D', De)/2, abs(C_SHOWN*full('w', De))) - APPLICABILITY_LIMIT, 0.5, 10)
print(f'first order in c may be applied at c = {C_SHOWN} up to De = {C_LIMIT:.2f}')
# the range of De0 of the sliding experiments, recorded from notebooks/oratis_2025_cylinder_incline.ipynb, NUMBERS BEHIND
# THE PAPER ("sliding points: 87, of which 65 not flagged; their De0 from 1.54 to 33.91"); tools/notebook_consistency.py
# compares it with that printed line
DE0_DATA = (1.54, 33.91)

# the series at c = 2/5 (tools/oldroydb_cylinder_finite_c_coefficients.csv), summed as in oldroydb_cylinder_series.ipynb
C_FINITE = Fraction(2, 5)
finite_c = {key: {int(n): Fraction(v) for c_text, q, n, v in read('tools/oldroydb_cylinder_finite_c_coefficients.csv')
                  if c_text == '2/5' and q == key} for key in FIRST}
def finite_c_values(key, De_values):
    """The Borel-Pade median of 20 terms at c = 2/5, over c: L/(pi c), (D - D0)/(pi c) or w/c."""
    a = [finite_c[key][n] for n in sorted(finite_c[key]) if n >= FIRST[key] and finite_c[key][n] != 0]
    usable, _ = borel_family([v/a[0] for v in a], 2, 20)
    return np.array([float(a[0]/C_FINITE)*De**FIRST[key]*np.median([laplace_borel(pq, De, 2) for pq in usable.values()])
                     for De in De_values])
DE_FINITE = np.array([0.25, 0.5, 0.75, 1.0])
FINITE = {key: finite_c_values(key, DE_FINITE) for key in FIRST}
for key in FIRST:
    print(f'{key.upper()} at c = 2/5 over its first term, De = ' + ', '.join(f'{De:g}: {v/FIRST_TERM[key](De):.3f}' for De, v in zip(DE_FINITE, FINITE[key]))
          + '; at first order in c: ' + ', '.join(f'{float(RATIO[key](De)):.3f}' for De in DE_FINITE))
print(f'the limit of application for {C_SHOWN}: De = {C_LIMIT:.2f}')

# the style of the figures of the paper: Computer Modern, ticks inside on all four sides
JOURNAL = {'font.family': 'serif', 'font.serif': ['cmr10', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
           'axes.unicode_minus': False, 'axes.formatter.use_mathtext': True, 'font.size': 8,
           'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 6.5,
           'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
           'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True}
NORMS = {'L': FIRST_TERM['L'], 'D': lambda De: np.ones_like(De), 'w': FIRST_TERM['w']}    # the drag panel is not normalized
LABELS = {'L': r'$L/(L_1\mathrm{De})$', 'D': r'$(D - D_0)/(\pi\tilde{\beta})$', 'w': r'$W/(W_2\mathrm{De}^2)$'}
OUTPUT = 'figures/paper_dilute.pdf'
INSETS = {'L': [0.16, 0.11, 0.46, 0.40], 'D': [0.14, 0.52, 0.46, 0.40], 'w': [0.47, 0.36, 0.48, 0.42]}  # clear of the data
BLUE, ORANGE, GREEN = '#0072B2', '#D55E00', '#009E73'
SIZE = 3.2                                                 # the markers of the other figures of the paper


def draw_panel(ax, key, De_max, inset):
    """First order in c (spline and sweep points), the first term and, in the inset, two terms and the sum at c = 2/5."""
    De_line = np.linspace(0, De_max, 400)[1:]
    ax.plot(De_line, FIRST_TERM[key](De_line)/NORMS[key](De_line), color='0.4', linewidth=0.8, linestyle=(0, (4, 2)))
    if inset:
        ax.plot(De_line, [two_terms(key, De) for De in De_line]/NORMS[key](De_line), color='0.4', linewidth=0.8, linestyle='dotted')
        ax.plot(DE_FINITE, FINITE[key]/NORMS[key](DE_FINITE), 's', color=GREEN, markersize=SIZE - 0.6, markeredgewidth=0, zorder=4)
        if key != 'D':            # in the panel of the drag the mark would be 1e-4 high on an axis that spans 0.35: left out
            De_10 = TEN_PERCENT[key]
            ax.plot([De_10, De_10], [full(key, De_10)/NORMS[key](De_10), FIRST_TERM[key](De_10)/NORMS[key](De_10)], color=ORANGE,
                    linewidth=1.2, solid_capstyle='butt', zorder=5)
    ax.plot(De_line, full(key, De_line)/NORMS[key](De_line), color=BLUE, linewidth=1.0)
    shown = De_sweep[De_sweep <= De_max]
    ax.plot(shown, [best[De][col[COLUMN[key]]]/NORMS[key](De) for De in shown], 'o', color='black', markerfacecolor='white',
            markersize=SIZE - 0.6*inset, markeredgewidth=0.5, zorder=3)
    ax.axhline(0, color='black', linewidth=0.4)
    if key == 'L' and lift_zero <= De_max:
        ax.plot(lift_zero, 0, 'v', color=ORANGE, markersize=SIZE + 0.8, markeredgewidth=0, zorder=5)


with plt.rc_context(JOURNAL):
    fig, axes = plt.subplots(1, 3, figsize=(6.3, 2.55))
    for j, key in enumerate(['L', 'D', 'w']):
        ax = axes[j]
        ax.axvspan(DE0_DATA[0], 10.4, color='0.93', linewidth=0, zorder=0)           # the experiments (to 33.91, off the axis)
        x0, y0, width, height = INSETS[key]       # the line of the limit, interrupted where it would cross the inset
        crosses = x0 < C_LIMIT/10.4 < x0 + width
        for low, high in ([(0, y0), (y0 + height, 1)] if crosses else [(0, 1)]):
            ax.axvline(C_LIMIT, low, high, color='0.3', linewidth=0.6, linestyle='dashdot', zorder=1)
        draw_panel(ax, key, 10, False)
        ax.set_xlim(0, 10.4)                      # room for the markers at De = 10
        ax.set_ylim(*[(-4.5, 1.5), (-20, 50), (-0.1, 1.2)][j])
        ax.set_xlabel(r'$\mathrm{De}$')
        ax.set_ylabel(LABELS[key], labelpad=2)
        inset = ax.inset_axes(INSETS[key])        # the same over 0 <= De <= 1, with two terms and the sum at c = 2/5
        inset.set_facecolor('white')
        draw_panel(inset, key, 1, True)
        inset.set_xlim(0, 1.04)
        inset.set_ylim(*{'L': (0.5, 1.05), 'D': (-0.2, 0.15), 'w': (0, 1.05)}[key])
        inset.tick_params(labelsize=5.5, length=2)
        inset.set_xticks([0, 0.5, 1])
    handles = [plt.Line2D([], [], marker='o', color=BLUE, markerfacecolor='white', markeredgecolor='black', markersize=SIZE,
                          markeredgewidth=0.5, linewidth=1.0, label=r'first order in $\tilde{\beta}$'),
               plt.Line2D([], [], color='0.4', linewidth=0.8, linestyle=(0, (4, 2)), label='first term'),
               plt.Line2D([], [], color='0.4', linewidth=0.8, linestyle='dotted', label='two terms'),
               plt.Line2D([], [], marker='s', color=GREEN, markersize=SIZE, markeredgewidth=0, linestyle='none', label=r'$\tilde{\beta} = 2/5$'),
               plt.Line2D([], [], color=ORANGE, linewidth=1.2, label=r'first term 10$\,$% off'),
               plt.Line2D([], [], marker='v', color=ORANGE, markersize=SIZE + 0.8, markeredgewidth=0, linestyle='none', label='lift vanishes'),
               plt.Line2D([], [], color='0.3', linewidth=0.6, linestyle='dashdot', label=rf'limit at $\tilde{{\beta}} = {C_SHOWN}$'),
               plt.Rectangle((0, 0), 1, 1, color='0.93', label='experiments')]
    fig.tight_layout(w_pad=0.9, rect=(0, 0.12, 1, 0.97))
    fig.legend(handles=handles, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0), columnspacing=1.4,
               handlelength=1.8)
    # the panel labels: above the top left corner, starting where the label of the y axis starts
    fig.canvas.draw()
    for panel, name in zip(axes, (r'($a$)', r'($b$)', r'($c$)')):
        left = panel.yaxis.label.get_window_extent().x0
        top = panel.get_window_extent().y1
        x, y = fig.transFigure.inverted().transform((left, top))
        fig.text(x, y + 0.02, name, ha='left', va='bottom', fontsize=9)
    os.makedirs('figures', exist_ok=True)
    fig.savefig(OUTPUT, bbox_inches='tight')
print('wrote ' + OUTPUT)
