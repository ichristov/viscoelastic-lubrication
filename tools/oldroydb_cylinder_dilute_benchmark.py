#!/usr/bin/env python3
"""The dilute benchmark behind notebooks/oldroydb_cylinder_dilute.ipynb: lift, drag, flux, torque and surface speed of
the cylinder at first order in c, for 0.02 <= De <= 10, without any expansion in De.

At first order in c the velocity is the Newtonian one, and the polymer stress solves the linear Oldroyd-B equations
along its streamlines, starting far upstream from its Newtonian (viscous) value. The stress is integrated along each streamline; the
forces are integrals of the stress over the gap with explicit weights (from the momentum balance, the decay of the
pressure and, for the free cylinder, the torque balance), and an integral over the gap is a sum over streamlines of an
integral in time, since the flow is incompressible. The domain is cut at |x| = X; the streamlines are seeded at
Gauss points through the gap (at x = 0) and on the curve where u = 0 (the turning points of the streamlines that
come from and return to the same side).

For every De the script runs X = 40, 80 and 160 with the base numbers of streamlines, and X = 80 with 1.5 times as
many, so that the convergence in X and in the quadrature is part of the record; and X = 80 with a tighter tolerance
at De = 0.1, 1 and 10. About 70 minutes on a laptop. The code below is copied from the notebook, cell by
cell, so that this script runs on its own:

    python3 tools/oldroydb_cylinder_dilute_benchmark.py

Needs NumPy, SciPy and SymPy. Writes tools/oldroydb_cylinder_dilute_benchmark.csv.
"""
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

OUT = 'tools/oldroydb_cylinder_dilute_benchmark.csv'
DE_VALUES = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10]
RUNS = [(40.0, (40, 16), 1e-8), (80.0, (40, 16), 1e-8), (160.0, (40, 16), 1e-8), (80.0, (60, 24), 1e-8)]
TIGHT = {0.1, 1, 10}                                       # also X = 80 at rtol = 1e-10

# The Newtonian flow under the cylinder at rest, h = 1 + x^2, its streamfunction, and the viscous part of the O(c) stress
x, y = sp.symbols('x y', real=True)
h = 1 + x**2
q0 = sp.Rational(-2, 3)
dp0 = -12*(q0 + h/2)/h**3
u0 = dp0/2*(y**2 - y*h) - (1 - y/h)
psi = sp.integrate(u0, (y, 0, y))                         # psi = 0 on the wall, q0 on the cylinder
v0 = -sp.diff(psi, x)
ux0, uy0, vx0, vy0 = sp.diff(u0, x), sp.diff(u0, y), sp.diff(v0, x), sp.diff(v0, y)
# tau_0 = (0, du0/dy, 2 dv0/dy) is the viscous part; tau_1, the first order of the series, is what it leaves to the rest
tau0 = (sp.Integer(0), uy0, 2*vy0)
advect = lambda f: u0*sp.diff(f, x) + v0*sp.diff(f, y)
tau1 = (-(advect(tau0[0]) - 2*ux0*tau0[0] - 2*uy0*tau0[1]), -(advect(tau0[1]) - vx0*tau0[0] - uy0*tau0[2]),
        -(advect(tau0[2]) - 2*vx0*tau0[1] - 2*vy0*tau0[2]))
y_turn = h**2/(3*h - 4)                                   # u0 = 0 off the cylinder: the turning points, for h > 2
print('V_x,0 vanishes on the cylinder and at Y = H^2/(3H - 4):', sp.simplify(u0.subs(y, h)) == 0 and sp.simplify(u0.subs(y, y_turn)) == 0)
print('V_y,0 on the turning curve:', sp.factor(sp.simplify(v0.subs(y, y_turn))))


# The O(c) flux condition, lift, drag and torque as integrals of tau_xy and tau_xx over the gap, with explicit weights
def G_functional(phi):
    """int phi G dx, G the O(c) pressure gradient: (solvent term, coefficient of w, coefficient of q, weights of tau_xy, tau_xx)."""
    return (phi*12/h**3*(q0 + h/2), phi*12/h**3*h/2, -phi*12/h**3, phi*12/h**3*(y - h/2),
            -sp.diff(phi*12/h**3*(h - y)*y/2, x))                       # the tau_xx term after an integration by parts in x

def C1_functional(psi_x):
    """int psi_x C1 dx, C1 the O(c) shear rate on the wall: the same five parts."""
    solvent, cw, cq, wA, wB = G_functional(-psi_x*h/2)
    return (solvent - psi_x/h, cw + psi_x/h, cq, wA + psi_x/h, wB - sp.diff(psi_x*(h - y)/h, x))

FUNCTIONALS = {'decay': G_functional(sp.Integer(1)),            # int G dx = 0: the pressure vanishes at both ends
               'L': G_functional(-x),                            # L = int p dx = -int x G dx
               'D': C1_functional(sp.Integer(1))}                # D = int C1 dx
FUNCTIONALS['T'] = tuple(a + b for a, b in zip(G_functional(-h), C1_functional(sp.Integer(-1))))   # T = -int (G h + C1) dx


# The O(c) stress along the streamlines and the forces it exerts: lift, drag, flux, torque (held) and surface speed (free)
NAMES = ['decay', 'L', 'D', 'T']
FIELD = sp.lambdify((x, y), [u0, v0, ux0, uy0, vx0, vy0, *tau1, *tau0[1:]]
                    + [FUNCTIONALS[k][3] for k in NAMES] + [FUNCTIONALS[k][4] for k in NAMES], 'numpy')
PSI = sp.lambdify((x, y), psi, 'numpy')
TURN = sp.lambdify(x, y_turn, 'numpy')
real_line = lambda f: float(sp.integrate(sp.together(f), (x, -sp.oo, sp.oo)))
COEFFICIENTS = {k: (real_line(FUNCTIONALS[k][1]), real_line(FUNCTIONALS[k][2])) for k in NAMES}   # of w and of q

def rhs(t, s, De):
    """Position, the elastic part tau - tau_0 of the stress, and the weighted integrals, along a streamline."""
    X_, Y_, txx, txy, tyy = s[:5]
    u, v, ux, uy, vx, vy, sxx, sxy, syy, t0xy, t0yy, *w = FIELD(X_, Y_)
    return [u, v, -txx/De + 2*ux*txx + 2*uy*txy + sxx, -txy/De + vx*txx + uy*tyy + sxy,
            -tyy/De + 2*vx*txy + 2*vy*tyy + syy, *[wi*txy for wi in w[:4]], *[wi*txx for wi in w[4:]], 1.0]

def entry_stress(X_, Y_, De, entry):
    """The elastic part tau - tau_0 where a streamline enters the box, for the stress there being tau_0 ('viscous'),
    zero ('zero'), or the steady simple-shear stress of the local shear rate, (2 De u0_y^2, u0_y, 0) ('shear')."""
    t0xy, t0yy = FIELD(X_, Y_)[9:11]
    return {'viscous': [0, 0, 0], 'zero': [0, -t0xy, -t0yy], 'shear': [2*De*t0xy**2, 0, -t0yy]}[entry]

def trace(seed, X_box, De, rtol, entry='viscous'):
    """Back from a seed to where its streamline enters |x| < X_box, then forward from the entry stress to the exit:
    the weighted integrals and the smallest eigenvalue and normalized determinant of the scaled conformation
    tensor for |x| <= X_box/2."""
    leave = lambda t, s, *args: abs(s[0]) - X_box
    leave.terminal, leave.direction = True, 1
    back = solve_ivp(lambda t, s: [-v for v in FIELD(s[0], s[1])[:2]], [0, 1e9], seed, events=leave, rtol=rtol, atol=1e-12)
    start = back.y[:, -1]
    fwd = solve_ivp(rhs, [0, 1e9], [start[0], start[1], *entry_stress(start[0], start[1], De, entry)] + [0]*9, args=(De,),
                    events=leave, method='LSODA',
                    rtol=rtol, atol=1e-12)
    assert back.status == 1 and fwd.status == 1, (seed, back.status, fwd.status)
    X_, Y_, txx, txy, tyy = fwd.y[:5]
    t0xy, t0yy = np.array([FIELD(a, b)[9:11] for a, b in zip(X_, Y_)]).T
    a, b, d = De*txx, De*(txy + t0xy), 1 + De*(tyy + t0yy)               # tau = tau_0 + elastic part; tau_0,xx = 0
    inner = np.abs(X_) <= X_box/2                                        # away from the start, where tau = tau_0 is not
    a, b, d = a[inner], b[inner], d[inner]                                # a conformation (tau_xx = 0 with tau_xy != 0)
    if not inner.any():
        return fwd.y[5:, -1], (np.inf, np.inf)
    eigenvalue = ((a + d)/2 - np.sqrt(((a - d)/2)**2 + b**2)).min()
    determinant = ((a*d - b**2)/(np.abs(a*d) + b**2 + 1e-300)).min()       # in [-1, 1]; negative if not positive definite
    return fwd.y[5:, -1], (eigenvalue, determinant)

def benchmark(De, X_box=80.0, N=(40, 16), rtol=1e-8, entry='viscous'):
    """The O(c) results at one De: held (q, L, D, T) and free (q, w, L, D), all over c and with L, D, T over pi;
    the area covered by the streamlines against the area of the box; the smallest conformation eigenvalue and the
    smallest normalized determinant over all the streamlines."""
    total, smallest = np.zeros(9), np.array([np.inf, np.inf])
    def add(weight, seed):
        nonlocal total, smallest
        values, low = trace(seed, X_box, De, rtol, entry)
        total, smallest = total + weight*values, np.minimum(smallest, low)
    nodes, weights = np.polynomial.legendre.leggauss(N[0])
    for s_k, w_k in zip((nodes + 1)/2, weights/2):                       # through the gap: seeded at x = 0, 0 < y < 1
        add(w_k*(1 - s_k**2), [0.0, s_k])                                 # |d psi| = |u0(0, y)| dy = (1 - y^2) dy
    nodes, weights = np.polynomial.legendre.leggauss(N[1])
    for sign in (1, -1):                                                 # U-turns, seeded at their turning points
        for a, b in [(1.0, 2.0), (2.0, 5.0), (5.0, X_box)]:
            for s_k, w_k in zip(a + (b - a)*(nodes + 1)/2, weights*(b - a)/2):
                dpsi = abs(PSI(s_k + 1e-7, TURN(s_k + 1e-7)) - PSI(s_k - 1e-7, TURN(s_k - 1e-7)))/2e-7
                add(w_k*dpsi, [sign*s_k, TURN(s_k)])
    I = {k: total[i] + total[4 + i] for i, k in enumerate(NAMES)}     # the viscous part cancels the solvent term exactly
    (cw_dec, cq_dec), (cw_T, cq_T) = COEFFICIENTS['decay'], COEFFICIENTS['T']
    q_held = -I['decay']/cq_dec
    held = dict(q=q_held, L=(I['L'] + COEFFICIENTS['L'][1]*q_held)/np.pi, D=(I['D'] + COEFFICIENTS['D'][1]*q_held)/np.pi,
                T=(I['T'] + cq_T*q_held)/np.pi)
    q_free, w_free = np.linalg.solve([[cq_dec, cw_dec], [cq_T, cw_T]], [-I['decay'], -I['T']])
    free = dict(q=q_free, w=w_free, L=(I['L'] + COEFFICIENTS['L'][0]*w_free + COEFFICIENTS['L'][1]*q_free)/np.pi,
                D=(I['D'] + COEFFICIENTS['D'][0]*w_free + COEFFICIENTS['D'][1]*q_free)/np.pi)
    return held, free, total[8], 2*X_box + 2*X_box**3/3, smallest




def main():
    """Every run at every De, printed and written to OUT."""
    columns = ['De', 'X', 'N_gap', 'N_turn', 'rtol', 'held_q', 'held_L', 'held_D', 'held_T', 'free_q', 'free_w', 'free_L',
               'free_D', 'area_error', 'eigenvalue_min', 'determinant_min']
    lines = [','.join(columns),                                # the header first, for numpy.genfromtxt(names=True)
             '# notebooks/oldroydb_cylinder_dilute.ipynb: the cylinder at first order in c, all quantities over c,',
             '# L, D, T over pi; held: at rest (q, L, D, T); free: torque-free (q, w, L, D); X: the domain is |x| < X;',
             '# N_gap, N_turn: Gauss points through the gap and on each piece of the turning curve; area_error: area',
             '# covered by the streamlines over the area of the domain, minus 1; eigenvalue_min, determinant_min: the',
             '# smallest eigenvalue and normalized determinant of the scaled conformation tensor on any streamline, |x| <= X/2']
    started = time.time()
    for De in DE_VALUES:
        for X_box, N, rtol in RUNS + ([(80.0, (40, 16), 1e-10)] if De in TIGHT else []):
            t = time.time()
            held, free, area, box, (eigenvalue, determinant) = benchmark(De, X_box, N, rtol)
            values = [De, X_box, N[0], N[1], rtol, held['q'], held['L'], held['D'], held['T'], free['q'], free['w'],
                      free['L'], free['D'], area/box - 1, eigenvalue, determinant]
            lines.append(','.join(f'{v:.12g}' for v in values))
            print(f'De = {De}, X = {X_box:g}, N = {N}, rtol = {rtol:g}: free L {free["L"]:.9f}, D {free["D"]:.9f}, '
                  f'w {free["w"]:.9f}; held T {held["T"]:.9f}; area error {area/box - 1:.1e}; '
                  f'eigenvalue {eigenvalue:.1e}, determinant {determinant:.2f} ({time.time() - t:.0f} s, total '
                  f'{time.time() - started:.0f} s)', flush=True)
            open(OUT, 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
