#!/usr/bin/env python3
"""Figure 4 of the paper: the sliding experiments of Oratis et al. (2025) against the Deborah number.

Upsilon = 2 cot(alpha) V/V_St against De0 = lambda V_St/4a for every sliding experiment of their Fig. 3, with the
curves at first order in c within their range of application, the line of the second-order fluid model (dotted within
its range, dashed gray beyond), and Upsilon = K De0^(-1/2) through the steel and brass points. Every number comes
from the committed CSVs, through the cells of notebooks/oratis_2025_cylinder_incline.ipynb copied here one by one (the
cells that record data inline read the CSVs instead). The figure is drawn larger than it prints and is included at
the scale 0.848, so that the lettering of the figures of the paper prints at one size. Run from the root of the
repository (a few seconds):

    python3 tools/paper_figure_data.py

Needs NumPy, SciPy, SymPy and Matplotlib. Reads tools/oratis_fig3_digitized.csv, tools/oratis_supp_fig1_digitized.csv and
tools/oldroydb_cylinder_dilute_benchmark.csv. Writes figures/paper_data.pdf.
"""
import csv
import os

import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, colormaps


read = lambda path: [r for r in csv.reader(line for line in open(path) if not line.startswith('#'))][1:]

# The digitized data, from the committed CSVs, in the columns the notebook records inline
fig3 = [[r[0], r[1], r[3], r[6], r[7]] for r in read('tools/oratis_fig3_digitized.csv')]
supp = [[r[0], r[1], r[3], r[4]] for r in read('tools/oratis_supp_fig1_digitized.csv')]
print(f'{len(fig3)} points of Fig. 3, {len(supp)} of Supplementary Fig. 1')

# ---------------------------------------- copied from notebooks/oratis_2025_cylinder_incline.ipynb, cell by cell

# Eqs. (1)-(6) of Oratis et al. (2025), as printed, and three consequences
psi1, U, R, eta, drho, g, alpha, h0 = sp.symbols('psi_1 U R eta Delta_rho g alpha h_0', positive=True)

def oratis_eq1(drho, g, R, alpha, eta):
    """Eq. (1): the Stokes speed U_St."""
    return drho*g*R**2*sp.sin(alpha)/eta

def oratis_eq2(psi1, U, R, h0):
    """Eq. (2): the lift per unit length."""
    return sp.pi/(2*sp.sqrt(2))*psi1*U**2*R**sp.Rational(1, 2)/h0**sp.Rational(3, 2)

def oratis_eq3(psi1, U, R, h0, drho, g, alpha):
    """Eq. (3): the lift balances the weight normal to the wall (left minus right)."""
    return sp.pi/(2*sp.sqrt(2))*psi1*U**2*R**sp.Rational(1, 2)/h0**sp.Rational(3, 2) - drho*g*sp.pi*R**2*sp.cos(alpha)

def oratis_eq4(eta, U, R, h0, drho, g, alpha):
    """Eq. (4): the viscous drag balances the weight along the wall (left minus right)."""
    return 2*sp.sqrt(2)*sp.pi*eta*U*R**sp.Rational(1, 2)/h0**sp.Rational(1, 2) - drho*g*sp.pi*R**2*sp.sin(alpha)

def oratis_eq5(U_St, psi1, drho, g, R, eta, alpha):
    """Eq. (5): the speed U_th."""
    return U_St/64*(psi1*drho*g*R/eta**2)*(sp.sin(alpha)**2/sp.cos(alpha))

def oratis_eq6(R, psi1, drho, g, eta, alpha):
    """Eq. (6): the film thickness h_th."""
    return R/512*(psi1*drho*g*R/eta**2)**2*(sp.sin(alpha)**2/sp.cos(alpha))**2

U_St = oratis_eq1(drho, g, R, alpha, eta)
U_th, h_th = oratis_eq5(U_St, psi1, drho, g, R, eta, alpha), oratis_eq6(R, psi1, drho, g, eta, alpha)
acute = lambda f: sp.simplify(sp.simplify(f).subs({sp.Abs(sp.cos(alpha)): sp.cos(alpha), sp.Abs(sp.tan(alpha)): sp.tan(alpha)}))   # 0 < alpha < pi/2
print('Eqs. (3) and (4) at Eqs. (5) and (6):', acute(oratis_eq3(psi1, U_th, R, h_th, drho, g, alpha)),
      acute(oratis_eq4(eta, U_th, R, h_th, drho, g, alpha)))
print('Wi = psi1 V/(eta h0) minus 8 cot(alpha), at Eqs. (5) and (6):', sp.simplify(psi1*U_th/(eta*h_th) - 8*sp.cot(alpha)))
h0_drag = sp.solve(oratis_eq4(eta, U, R, h0, drho, g, alpha), h0)[0]
print('h0/a from Eq. (4) minus 8 (V/V_St)^2:', sp.simplify(h0_drag/R - 8*(U/U_St)**2))

# The inclination of every point of Fig. 3, from its two abscissae; the rheology of each liquid from Supplementary Fig. 1
SHAPES = ['square', 'circle', 'down', 'left', 'up']        # the up triangles of (a) are the right triangles of (b)
points, fits = [], {}                                       # one per experiment of Fig. 3; A, B per series
for series in (1, 2, 3):
    for shape in SHAPES:
        twin = 'right' if shape == 'up' else shape
        a = sorted((float(r[4]), float(r[3])) for r in fig3 if r[0] == 'a' and int(r[1]) == series and r[2] == shape)
        b = sorted((float(r[4]), float(r[3])) for r in fig3 if r[0] == 'b' and int(r[1]) == series and r[2] == twin)
        if not a:
            continue
        if len(a) != len(b):
            raise ValueError(f'series {series}, {shape}: {len(a)} points in (a), {len(b)} in (b)')
        s = np.array([p[1] for p in a])/100                  # U_St [m/s]
        r = np.array([q[1] for q in b])/100/s                # U_th/U_St
        slope, intercept = np.polyfit(s**2, (s**2/r)**2, 1)  # (s^2/r)^2 = (A^4/B^2)(1 - s^2/A^2)
        A = np.sqrt(-intercept/slope)
        fits[(series, shape)] = (A, A**2/np.sqrt(intercept))
        for (U_cm, s_cm), (_, th_cm) in zip(a, b):
            points.append(dict(series=series, shape=shape, U=U_cm/100, U_St_plotted=s_cm/100, U_th_plotted=th_cm/100,
                               alpha=np.arcsin(s_cm/100/A)))
print(f'{len(points)} experiments in Fig. 3')
SUPP_LEGEND = {1: '0 % polymer', 4: '0.050 % polymer', 5: '0.075 % polymer', 6: '0.100 % polymer'}   # the liquids used, by legend entry
rheology = {}
for k, name in SUPP_LEGEND.items():
    tau = np.array([(float(r[2]), float(r[3])) for r in supp if r[0] == 'a' and int(r[1]) == k])
    N1 = np.array([(float(r[2]), float(r[3])) for r in supp if r[0] == 'b' and int(r[1]) == k])
    eta_k = np.sum(tau[:, 0]*tau[:, 1])/np.sum(tau[:, 0]**2)
    psi_k = np.sum(N1[:, 1]*N1[:, 0]**2)/np.sum(N1[:, 0]**4) if len(N1) else 0.0
    rheology[name] = dict(eta=eta_k, psi1=psi_k)
    print(f'{name}: eta = {eta_k:.4f} Pa s' + (f', psi1 = {psi_k:.4f} Pa s^2' if len(N1) else ''))

# The choices: one named variable each
G, RHO_LIQUID = 9.81, 1350                                     # m/s^2; kg/m^3, the liquid (text of Oratis et al. 2025)
MATERIAL = {'square': ('steel', 7970), 'circle': ('brass', 7660), 'down': ('small aluminum', 2590),
            'left': ('aluminum, a = 1.0 cm', 2590), 'up': ('large aluminum', 2590)}          # density, kg/m^3
# the rows of the legend of Fig. 3(b), which gives only psi1 (0.07, 0.13, 0.13): the two 0.13 rows are assigned to the
# 0.075 and 0.100 % liquids by choice
LIQUID = {1: '0.050 % polymer', 2: '0.075 % polymer', 3: '0.100 % polymer'}
RADII = {'square': 0.70e-2, 'circle': 0.45e-2, 'down': 0.57e-2, 'left': 1.00e-2, 'up': 1.50e-2}   # m
RHEOLOGY = 'figure 3'                                           # the values Fig. 3 was plotted with; or 'supplementary'
ETA_S = rheology['0 % polymer']['eta']                              # Pa s: the polymer-free liquid
LARGE_ALUMINUM = ('left', 'up')                                  # flagged: open markers, outside every count
# the rheology Fig. 3 implies, from its steel series: eta = drho g R^2/A, psi1 = 64 B eta^2/(drho g R)
drho_steel = MATERIAL['square'][1] - RHO_LIQUID
figure3_rheology = {}
for series, name in LIQUID.items():
    A, B = fits[(series, 'square')]
    eta_f = drho_steel*G*RADII['square']**2/A
    figure3_rheology[name] = dict(eta=eta_f, psi1=64*B*eta_f**2/(drho_steel*G*RADII['square']))
# the viscosity and psi1 used below: the choice above for the three liquids of Fig. 3, the supplementary fits for the others
liquids = {name: (figure3_rheology[name] if RHEOLOGY == 'figure 3' and name in figure3_rheology else rheology[name]) for name in rheology}
for name in LIQUID.values():
    sup, fig = rheology[name], figure3_rheology[name]
    print(f'{name}: supplementary eta {sup["eta"]:.4f} Pa s, psi1 {sup["psi1"]:.4f} Pa s^2;  from Fig. 3: eta {fig["eta"]:.4f}, psi1 {fig["psi1"]:.4f}, '
          f'c = {(fig["eta"] - ETA_S)/fig["eta"]:.3f}, lambda = {fig["psi1"]/(2*(fig["eta"] - ETA_S)):.3f} s')
print(f'eta_s = {ETA_S:.4f} Pa s; the choices: radii {RADII}, rheology {RHEOLOGY!r}')

# The theory: the benchmark of notebooks/oldroydb_cylinder_dilute.ipynb (first order in c, free cylinder), interpolated
# recorded from tools/oldroydb_cylinder_dilute_benchmark.csv, X = 160: De, L/(pi c), (D - D0)/(pi c), w/c
sweep = np.array([[float(v) for v in r] for r in read('tools/oldroydb_cylinder_dilute_benchmark.csv')])
best = sweep[(sweep[:, 1] == 160) & (sweep[:, 2] == 40) & (sweep[:, 3] == 16) & (sweep[:, 4] == 1e-8)]
bench = best[np.argsort(best[:, 0])][:, [0, 11, 12, 10]]           # De, free L, free D, free w (columns of the CSV)
FIRST = {'L': (0.5, 1), 'D': (-6/35, 2), 'w': (-13/70, 2)}      # the first term of each series (over pi c, or c) and its power
COLUMN = {'L': 1, 'D': 2, 'w': 3}
def ratio_spline(key, keep=None):
    """A cubic spline of the benchmark over the first term of its series, with the exact value 1 at De = 0."""
    k = np.ones(len(bench), dtype=bool) if keep is None else keep
    De_nodes = np.concatenate([[0], bench[k, 0]])
    a, n = FIRST[key]
    return CubicSpline(De_nodes, np.concatenate([[1], bench[k, COLUMN[key]]/(a*bench[k, 0]**n)]))
SPLINES = {k: ratio_spline(k) for k in FIRST}
benchmark_L = lambda De: SPLINES['L'](De)*0.5*De                    # L/(pi c)
benchmark_D = lambda De: SPLINES['D'](De)*(-6/35)*De**2            # (D - D0)/(pi c)
benchmark_w = lambda De: SPLINES['w'](De)*(-13/70)*De**2           # w/c

APPLICABILITY_LIMIT = 0.3           # the first-order-in-c result applies while c (D - D0)/D0 and |c w| stay below this
def applicable_up_to(c_value):
    """The largest De, at most 10, at which c (D - D0)/D0 = c (D - D0)/(2 pi) and |c w| are both below APPLICABILITY_LIMIT."""
    test = lambda De: max(c_value*benchmark_D(De)/2, abs(c_value*benchmark_w(De))) - APPLICABILITY_LIMIT
    De_scan = np.linspace(0.01, 10, 2000)
    above = np.nonzero([test(d) > 0 for d in De_scan])[0]
    return 10.0 if len(above) == 0 else brentq(test, De_scan[above[0] - 1], De_scan[above[0]])

CLOSURE = 'first order in c'         # Y to first order in c: the lift at first order in c over the Newtonian drag, so that De = De0
OTHER_CLOSURE = 'forces at first order in c'     # the alternative: the change of the drag at first order in c kept in D-hat
def theory_D_hat(De, c_value, closure=None):
    """D-hat, the drag in units of eta U sqrt(2R/h0): 2 pi under CLOSURE; 2 pi + pi c (D - D0)/(pi c) under OTHER_CLOSURE."""
    if (CLOSURE if closure is None else closure) == 'first order in c':
        return 2*np.pi + 0*De
    return 2*np.pi + np.pi*c_value*benchmark_D(De)

def De_from_De0(De0, c_value, closure=None):
    """The De of the film for a given De0 at c: De D-hat(De, c) = 2 pi De0."""
    return brentq(lambda De: De*theory_D_hat(De, c_value, closure) - 2*np.pi*De0, 1e-9, max(20, 1.01*De0))

def master_curve(c_value, De_values, closure=None):
    """De0 and Y = 2 pi L-hat/D-hat^2 along the benchmark curve at c."""
    D_hat = theory_D_hat(De_values, c_value, closure)
    return De_values*D_hat/(2*np.pi), 2*np.pi*np.pi*c_value*benchmark_L(De_values)/D_hat**2
for c_value in (0.3, 0.4):
    top = applicable_up_to(c_value)
    print(f'c = {c_value}: the first-order-in-c result applies up to De = {top:.2f}, i.e. De0 = {master_curve(c_value, np.array([top]))[0][0]:.2f}')
SIGN_CHANGE = 5.5241                # the De at which the lift at first order in c vanishes (oldroydb_cylinder_dilute)

# Every point of Fig. 3 from the physical inputs, under a given set of choices
def evaluate(source=RHEOLOGY):
    """Per experiment of Fig. 3: everything the reanalysis uses, from U, alpha, R, densities, eta, psi1 and lambda."""
    out = []
    for p in points:
        name = LIQUID[p['series']]
        liquid = rheology[name] if source == 'supplementary' else figure3_rheology[name]
        eta_p_, psi = liquid['eta'], liquid['psi1']
        R_, drho_ = RADII[p['shape']], MATERIAL[p['shape']][1] - RHO_LIQUID
        c_value = (eta_p_ - ETA_S)/eta_p_
        lam = psi/(2*(eta_p_ - ETA_S))
        U_St_ = float(oratis_eq1(drho_, G, R_, p['alpha'], eta_p_))
        U_th_ = float(oratis_eq5(U_St_, psi, drho_, G, R_, eta_p_, p['alpha']))
        h0_ = 8*R_*(p['U']/U_St_)**2
        De0 = lam*U_St_/(4*R_)
        De_film = De_from_De0(De0, c_value)
        out.append(dict(p, R=R_, c=c_value, lam=lam, U_St=U_St_, U_th=U_th_, h0=h0_, eps=np.sqrt(h0_/(2*R_)), De0=De0,
                        De_check=lam*p['U']/np.sqrt(2*R_*h0_),
                        h_th=float(oratis_eq6(R_, psi, drho_, G, eta_p_, p['alpha']))/R_, Y=2*p['U']/(U_St_*np.tan(p['alpha'])),
                        De=De_film, flagged=p['shape'] in LARGE_ALUMINUM,
                        in_benchmark=De_film <= applicable_up_to(c_value)))
    return out

primary = evaluate()
print('V_St and V_th from Eqs. (1) and (5), relative difference from the plotted values, by series (largest |difference|):')
for series in (1, 2, 3):
    for shape in SHAPES:
        rows = [r for r in primary if r['series'] == series and r['shape'] == shape]
        if not rows or shape in LARGE_ALUMINUM:
            continue
        print(f'  {LIQUID[series]}, {MATERIAL[shape][0]:21s}: V_St {max(abs(r["U_St"]/r["U_St_plotted"] - 1) for r in rows):.1e}, '
              f'V_th {max(abs(r["U_th"]/r["U_th_plotted"] - 1) for r in rows):.1e}')
print('De0 from lambda V_St/(4a) minus lambda V/sqrt(2 a h0), largest relative:', max(abs(r['De0']/r['De_check'] - 1) for r in primary))
OTHER_RHEOLOGY = 'supplementary' if RHEOLOGY == 'figure 3' else 'figure 3'

# The line of the second-order fluid model within its range
def sof_range(c_value):
    """The De0 at which the first-order-in-c curve Y(De0, c) is 10 percent off the line Y = c De0/4."""
    off = lambda De: (lambda De0, Y: Y/(c_value*De0/4) - 1)(*[a[0] for a in master_curve(c_value, np.array([De]))])
    De_scan = np.linspace(0.005, 3, 3000)
    k = next(i for i, d in enumerate(De_scan) if abs(off(d)) >= 0.1)
    De_end = brentq(lambda d: abs(off(d)) - 0.1, De_scan[k - 1], De_scan[k])
    return master_curve(c_value, np.array([De_end]))[0][0], De_end, off(De_end)
liquid_c = {s: (liquids[LIQUID[s]]['eta'] - ETA_S)/liquids[LIQUID[s]]['eta'] for s in LIQUID}

# The markers of the cylinders and the colors of the liquids
MARKER = {'square': 's', 'circle': 'o', 'down': 'v', 'left': '<', 'up': '>'}
LIQUID_COLOR = {1: colormaps['viridis'](0.15), 2: colormaps['viridis'](0.5), 3: colormaps['viridis'](0.8)}
# ----------------------------------------


# the style of the figures of the paper: Computer Modern, ticks inside on all four sides
JOURNAL = {'font.family': 'serif', 'font.serif': ['cmr10', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
           'axes.unicode_minus': False, 'axes.formatter.use_mathtext': True, 'font.size': 8,
           'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 6.5,
           'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
           'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True}
ORANGE = '#D55E00'

with plt.rc_context(JOURNAL):
    fig, bx = plt.subplots(figsize=(4.7, 2.85))

    # Y against De0: the experiments, the curves at first order in c within their range, the second-order fluid model
    COLOR, ASIDE = LIQUID_COLOR, LARGE_ALUMINUM
    for r in primary:
        color, aside = COLOR[r['series']], r['flagged']
        bx.plot(r['De0'], r['Y'], MARKER[r['shape']], color=color, markersize=3.2, markeredgewidth=0.5,
                markeredgecolor=color if aside else 'black', markerfacecolor='none' if aside else color)
    for series, c_value in liquid_c.items():
        De0_t, Y_t = master_curve(c_value, np.linspace(0.005, applicable_up_to(c_value), 300))
        bx.plot(De0_t, Y_t, color=COLOR[series], linewidth=1.0)
        bx.plot(De0_t[-1], Y_t[-1], '|', color=COLOR[series], markersize=6, markeredgewidth=1.0)
        top_sof = sof_range(c_value)[0]
        De0_sof, De0_ref = np.geomspace(0.002, top_sof, 50), np.geomspace(top_sof, 60, 50)
        bx.plot(De0_sof, c_value*De0_sof/4, color='black', linewidth=1.0, linestyle='dotted')
        bx.plot(De0_ref, c_value*De0_ref/4, color='0.6', linewidth=0.6, linestyle=(0, (4, 2)))
    heavy = [r for r in primary if not r['flagged'] and r['shape'] in ('square', 'circle')]   # steel and brass
    K = np.exp(np.mean(np.log([r['Y'] for r in heavy]) + np.log([r['De0'] for r in heavy])/2))
    De0_h = np.geomspace(min(r['De0'] for r in heavy), max(r['De0'] for r in heavy), 50)
    bx.plot(De0_h, K/np.sqrt(De0_h), color=ORANGE, linewidth=0.8, zorder=1)
    print(f'steel and brass ({len(heavy)} points): Y = {K:.3f} De0^(-1/2)')
    bx.set_xscale('log')
    bx.set_xlim(0.02, 60)
    bx.set_ylim(0, 0.42)
    bx.set_xlabel(r'$\mathrm{De}_0 = \lambda V_\mathrm{St}/4a$')
    bx.set_ylabel(r'$\Upsilon = 2\cot\alpha\,V/V_\mathrm{St}$')
    # one short legend, in the empty part of the figure: the liquids by color, the cylinders by marker, the lines
    for series, name in LIQUID.items():
        bx.plot([], [], 's', color=COLOR[series], markersize=3.2, markeredgewidth=0, label=name)
    for shape in ('square', 'circle', 'down'):
        bx.plot([], [], MARKER[shape], color='0.5', markersize=3.2, markeredgewidth=0, label=MATERIAL[shape][0])
    bx.plot([], [], MARKER[ASIDE[0]], color='0.5', markersize=3.2, markerfacecolor='none', markeredgewidth=0.5,
            label='set aside')
    bx.plot([], [], color='black', linewidth=1.0, label=r'first order in $\tilde{\beta}$')
    bx.plot([], [], color='black', linewidth=1.0, linestyle='dotted', label='second-order fluid model')
    bx.plot([], [], color=ORANGE, linewidth=0.8, label=rf'${K:.3f}\,\mathrm{{De}}_0^{{-1/2}}$')
    bx.legend(loc='upper left', frameon=False, ncol=1, handlelength=1.6, labelspacing=0.28,
              borderaxespad=1.3)                       # clear of the ticks of the left and the top axis, by the same amount

    os.makedirs('figures', exist_ok=True)
    fig.savefig('figures/paper_data.pdf', bbox_inches='tight')
print('wrote figures/paper_data.pdf')
