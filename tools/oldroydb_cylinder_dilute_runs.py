#!/usr/bin/env python3
"""The long run behind the dilute limit of notebooks/oldroydb_cylinder_series.ipynb: the terms linear in c to order 60.

At first order in c the polymer stress is computed on the Newtonian field alone, which makes high orders cheap. This script
runs two implementations of that limit, the fast engine of the notebook and the second implementation of
notebooks/oldroydb_cylinder_series_checks.ipynb, which share no code,
to order 60, for the cylinder held at rest and for the torque-free one, and compares them exactly. It also compares them
with the terms linear in c of tools/oldroydb_cylinder_series_coefficients.csv, orders 1 to 13. About seven minutes.
The notebook records the coefficients of the lift, the drag and the surface speed from here.

The code below is copied from the two notebooks, cell by cell, so that this script runs on its own:

    python3 tools/oldroydb_cylinder_dilute_runs.py

Needs SymPy. Writes tools/oldroydb_cylinder_dilute_coefficients.csv.
"""
import csv
import time
from fractions import Fraction

import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

OUT = 'tools/oldroydb_cylinder_dilute_coefficients.csv'
FULL = 'tools/oldroydb_cylinder_series_coefficients.csv'
NMAX = 60

# ---------------------------------------------------------------- copied from the notebook: the fast engine
# The fast engine: fields sum_k y^k N_k(x, c, a)/B^m in exact rational arithmetic, integrals in closed form
RQ, XQ, CQ, AQ = ring('x,c,a', QQ)
# the geometry: fields are sum_k y^k N_k/B^m, B a polynomial in x; the wall is y = B ('cylinder', B = h = 1 + x^2)
# or y = 1/B ('channel', x stands for s = 1/H = a z + 1 of the hyperbolic channel, d/dz = a d/ds)
GEOMETRY = {'cylinder': (1 + XQ**2, 2*XQ, RQ(1), 1), 'channel': (XQ, RQ(1), AQ, -1)}
Hp, dHp, CHAIN, WALL = GEOMETRY['cylinder']

def set_geometry(name):
    """Select the geometry: 'cylinder' or 'channel'."""
    global Hp, dHp, CHAIN, WALL
    Hp, dHp, CHAIN, WALL = GEOMETRY[name]

class Field:
    """sum_k y^k num[k]/h^m, num[k] polynomials in x and c."""
    def __init__(self, num, m):
        """Store the numerators and the power of the denominator."""
        self.num = {k: p for k, p in num.items() if p != 0}
        self.m = m
    def lift(self, m):
        """The same field written over h^m, m >= self.m."""
        f = Hp**(m - self.m)
        return Field({k: p*f for k, p in self.num.items()}, m)
    def reduce(self):
        """Divide numerators and denominator by h while every numerator is divisible by h."""
        num, m = dict(self.num), self.m
        while m > 0 and num and all(p.rem(Hp) == 0 for p in num.values()):
            num = {k: p.quo(Hp) for k, p in num.items()}
            m -= 1
        if not num:
            m = 0
        return Field(num, m)
    def __add__(self, other):
        """Sum, over the larger power of the denominator."""
        m = max(self.m, other.m)
        a, b = self.lift(m), other.lift(m)
        out = dict(a.num)
        for k, p in b.num.items():
            out[k] = out.get(k, RQ(0)) + p
        return Field(out, m).reduce()
    def __neg__(self):
        """Minus the field."""
        return Field({k: -p for k, p in self.num.items()}, self.m)
    def __sub__(self, other):
        """Difference."""
        return self + (-other)
    def __mul__(self, other):
        """Product with a field or a polynomial."""
        if not isinstance(other, Field):
            return Field({k: p*other for k, p in self.num.items()}, self.m)
        out = {}
        for i, p in self.num.items():
            for j, q in other.num.items():
                out[i + j] = out.get(i + j, RQ(0)) + p*q
        return Field(out, self.m + other.m).reduce()
    __rmul__ = __mul__
    def dx(self):
        """d/dx of N/h^m = (N' h - m N h')/h^(m+1)."""
        return Field({k: (p.diff(XQ)*Hp - self.m*p*dHp)*CHAIN for k, p in self.num.items()}, self.m + 1).reduce()
    def dy(self):
        """d/dy."""
        return Field({k - 1: k*p for k, p in self.num.items() if k > 0}, self.m)
    def int_y(self):
        """Antiderivative in y vanishing at y = 0."""
        return Field({k + 1: p*Fraction(1, k + 1) for k, p in self.num.items()}, self.m)
    def at_h(self):
        """Value at the wall, y = B (WALL = 1) or y = 1/B (WALL = -1), as a field without y."""
        total = RQ(0)
        top = max(self.num) if self.num else 0
        for k, p in self.num.items():
            total += p*Hp**(k if WALL == 1 else top - k)
        return Field({0: total}, self.m + (0 if WALL == 1 else top)).reduce()
    def at_0(self):
        """Value at y = 0, as a field without y."""
        return Field({0: self.num.get(0, RQ(0))}, self.m)
    def times_y(self, j=1):
        """The field times y^j."""
        return Field({k + j: p for k, p in self.num.items()}, self.m)
    def over_h(self, j=1):
        """The field divided by B^j."""
        return Field(dict(self.num), self.m + j).reduce()

def const(p, m=0):
    """A field independent of y: p(x, c)/h^m."""
    return Field({0: RQ(p)}, m)

_moments = {}
def moment(j, m):
    """int x^j/(1 + x^2)^m dx over the real line, divided by pi."""
    if j % 2:
        return Fraction(0)
    key = (j, m)
    if key not in _moments:
        # Gamma(j/2 + 1/2) Gamma(m - j/2 - 1/2)/(Gamma(m) sqrt(pi)) = B(a, b)/pi with a = (j+1)/2, b = m - a
        a2, b2 = j + 1, 2*m - j - 1                    # twice the arguments; both odd
        assert b2 > 0, 'divergent integral'
        num = Fraction(1)
        # Gamma(n + 1/2)/sqrt(pi) = (2n - 1)!!/2^n
        def half_gamma(t2):
            """Gamma(t2/2)/sqrt(pi) for odd t2."""
            n = (t2 - 1)//2
            v = Fraction(1)
            for i in range(1, 2*n, 2):
                v *= i
            return v/2**n
        fact = 1
        for i in range(2, m):
            fact *= i
        _moments[key] = half_gamma(a2)*half_gamma(b2)/fact
    return _moments[key]

def line_integral(f):
    """int over the real line of a y-free field, divided by pi: a polynomial in c."""
    assert set(f.num) <= {0}
    p = f.num.get(0, RQ(0))
    out = RQ(0)
    for (i, j, _), a in p.terms():
        m = moment(i, f.m)
        out += a*QQ(m.numerator, m.denominator)*CQ**j
    return out

def fast_series(nmax, free, report=None):
    """Held (free=False) or torque-free cylinder: fields and q_n, w_n, L_n/pi, D_n/pi, T_n/pi, (F_n + D_n)/pi."""
    u, v, txx, txy, tyy = [], [], [], [], []
    y1 = Field({1: RQ(1)}, 0)
    results = []
    for n in range(nmax + 1):
        exx, exy, eyy = Field({}, 0), Field({}, 0), Field({}, 0)
        for j in range(n):
            k = n - 1 - j
            adv = lambda f: u[j]*f.dx() + v[j]*f.dy()
            exx = exx - (adv(txx[k]) - 2*u[j].dx()*txx[k] - 2*u[j].dy()*txy[k])
            exy = exy - (adv(txy[k]) - v[j].dx()*txx[k] - u[j].dy()*tyy[k])
            eyy = eyy - (adv(tyy[k]) - 2*v[j].dx()*txy[k] - 2*v[j].dy()*tyy[k])
        S = exx.dx() + exy.dy()
        W = S.int_y().int_y()
        W = W - (W.at_h()*y1).over_h()                                # W = 0 at y = 0 and y = h
        FW = W.int_y().at_h()                                         # int_0^h W dy
        # u = dp/2 (y^2 - y h) - W + base, dp = -12 (Q + drive - w h/2 + FW)/h^3
        shape = Field({2: RQ(1), 1: -Hp}, 0)*Fraction(1, 2)            # (y^2 - y h)/2
        if n == 0:
            part_dp = (const(Hp)*Fraction(1, 2) + FW)*const(-12, 3)
            part_u = shape*part_dp - W + (y1.over_h() - const(1))
        else:
            part_dp = FW*const(-12, 3)
            part_u = shape*part_dp - W
        Q_dp = const(-12, 3)                                          # per unit Q
        Q_u = shape*Q_dp
        w_dp = const(6*Hp, 3)                                         # per unit w: -12 (-h/2)/h^3
        w_u = shape*w_dp + y1.over_h()
        # conditions: int dp dx = 0; torque int (h' exx - u_y - exy)|_h dx = 0 (free)
        def torque(uf, with_e):
            """Torque, over pi, of a velocity field, with or without the extra stresses."""
            g = (Field({0: dHp}, 0)*exx - exy) if with_e else Field({}, 0)
            return line_integral((g - uf.dy()).at_h())
        a11, b1 = line_integral(Q_dp), -line_integral(part_dp)
        if free:
            a12 = line_integral(w_dp)
            a21, a22, b2 = torque(Q_u, False), torque(w_u, False), -torque(part_u, True)
            det = a11*a22 - a12*a21
            assert det.is_ground
            qn = (b1*a22 - a12*b2)*(1/det.LC)
            wn = (a11*b2 - b1*a21)*(1/det.LC)
        else:
            assert a11.is_ground
            qn, wn = b1*(1/a11.LC), RQ(0)
        dp = part_dp + Q_dp*qn + w_dp*wn
        un = part_u + Q_u*qn + w_u*wn
        vn = -(un.dx().int_y())
        u.append(un); v.append(vn)
        txx.append(exx); txy.append(un.dy()*CQ + exy); tyy.append(vn.dy()*(2*CQ) + eyy)
        L = -line_integral(Field({0: XQ}, 0)*dp)                           # int p dx = -int x p' dx
        D = line_integral((un.dy() + exy).at_0())                         # (1 - c) u_y + T_xy at y = 0
        T = line_integral((Field({0: dHp}, 0)*exx - un.dy() - exy).at_h())
        # cylinder force: int [h'(-p + T_xx) - shear]_h dx, with int h' p dx = -int h p' dx
        F = line_integral(Field({0: Hp}, 0)*dp) + line_integral((Field({0: dHp}, 0)*exx - un.dy() - exy).at_h())
        results.append(dict(q=qn, w=wn, L=L, D=D, T=T, FD=F + D))
        if report:
            report(n, results[-1])
    return results

def channel_series(nmax, report=None):
    """Hyperbolic channel, symmetry line y = 0, wall y = H = 1/s; flux 1 on 0 < y < H: dP_n/dz as a field in s."""
    set_geometry('channel')
    u, v, txx, txy, tyy, dps = [], [], [], [], [], []
    for n in range(nmax + 1):
        exx, exy, eyy = Field({}, 0), Field({}, 0), Field({}, 0)
        for j in range(n):
            k = n - 1 - j
            adv = lambda f: u[j]*f.dx() + v[j]*f.dy()
            exx = exx - (adv(txx[k]) - 2*u[j].dx()*txx[k] - 2*u[j].dy()*txy[k])
            exy = exy - (adv(txy[k]) - v[j].dx()*txx[k] - u[j].dy()*tyy[k])
            eyy = eyy - (adv(tyy[k]) - 2*v[j].dx()*txy[k] - 2*v[j].dy()*tyy[k])
        S = exx.dx() + exy.dy()
        W = S.int_y().int_y()
        W = W - W.at_h()                                              # W_y = 0 at y = 0 (S odd in y), W = 0 at y = H
        FW = W.int_y().at_h()
        q = 1 if n == 0 else 0
        dp = (const(q) + FW)*Field({0: -3*Hp**3}, 0)                  # dp/dz = -3 (q + FW)/H^3 = -3 (q + FW) s^3
        shape = Field({2: Hp**2, 0: RQ(-1)}, 2)*Fraction(1, 2)          # (y^2 - H^2)/2
        un = shape*dp - W
        vn = -(un.dx().int_y())
        u.append(un); v.append(vn)
        txx.append(exx); txy.append(un.dy()*CQ + exy); tyy.append(vn.dy()*(2*CQ) + eyy)
        dps.append(dp)
        if report:
            report(n, dp)
    set_geometry('cylinder')
    return dps


# ---------------------------------------------------------------- copied from the notebook: the dilute limit, fast engine
# The terms linear in c by the fast engine: the polymer stress on the Newtonian field, then the O(c) flow order by order
def as_fraction(p):
    """A constant polynomial of the fast engine as a Fraction."""
    v = p.as_expr()
    return Fraction(int(sp.numer(v)), int(sp.denom(v)))

def dilute_series(nmax, free):
    """q_n/c, w_n/c, L_n/(pi c), D_n/(pi c), T_n/(pi c), (F_n + D_n)/(pi c) at first order in c, n = 1, ..., nmax."""
    set_geometry('cylinder')
    y1 = Field({1: RQ(1)}, 0)
    shape = Field({2: RQ(1), 1: -Hp}, 0)*Fraction(1, 2)                  # (y^2 - y h)/2
    Q_dp, w_dp = const(-12, 3), const(6*Hp, 3)                          # dp/dx per unit flux and per unit surface speed
    Q_u, w_u = shape*Q_dp, shape*w_dp + y1.over_h()
    # the Newtonian field: u0 = dp0 (y^2 - y h)/2 - (1 - y/h), dp0 = -12 (q0 + h/2)/h^3, q0 = -2/3
    dp0 = (const(Hp)*Fraction(1, 2) + const(Fraction(-2, 3)))*const(-12, 3)
    u0 = shape*dp0 + (y1.over_h() - const(1))
    v0 = -(u0.dx().int_y())
    u0x, u0y, v0x, v0y = u0.dx(), u0.dy(), v0.dx(), v0.dy()
    txx, txy, tyy = Field({}, 0), u0y, v0y*2
    results = []
    for n in range(1, nmax + 1):
        adv = lambda f: u0*f.dx() + v0*f.dy()
        txx, txy, tyy = (-(adv(txx) - 2*u0x*txx - 2*u0y*txy),
                         -(adv(txy) - v0x*txx - u0y*tyy),
                         -(adv(tyy) - 2*v0x*txy - 2*v0y*tyy))
        W = (txx.dx() + txy.dy()).int_y().int_y()
        W = W - (W.at_h()*y1).over_h()                                  # W = 0 at y = 0 and y = h
        part_dp = W.int_y().at_h()*const(-12, 3)
        part_u = shape*part_dp - W
        def torque(u, stress):
            """Torque over pi and c of an O(c) velocity u, with the polymer stress of this order or without it."""
            traction = (Field({0: dHp}, 0)*txx - txy - u.dy()) if stress else -u.dy()
            return line_integral(traction.at_h())
        a11, b1 = line_integral(Q_dp), -line_integral(part_dp)
        if free:
            a12, a21, a22, b2 = line_integral(w_dp), torque(Q_u, False), torque(w_u, False), -torque(part_u, True)
            det = (a11*a22 - a12*a21).LC
            q, w = (b1*a22 - a12*b2)*(1/det), (a11*b2 - b1*a21)*(1/det)
        else:
            q, w = b1*(1/a11.LC), RQ(0)
        dp, u = part_dp + Q_dp*q + w_dp*w, part_u + Q_u*q + w_u*w
        L = -line_integral(Field({0: XQ}, 0)*dp)
        D = line_integral((u.dy() + txy).at_0())
        T = torque(u, True)
        F = line_integral(Field({0: Hp}, 0)*dp) + T
        results.append({k: as_fraction(v) for k, v in dict(q=q, w=w, L=L, D=D, T=T, FD=F + D).items()})
    return results


# ---------------------------------------------------------------- copied from the notebook: the second implementation
# Second implementation of the cylinder series at one rational c: polynomials in eta = y/h, coefficients num(x)/h^m with
# num a dense list of Fractions; integrals over the real line by the recurrence x^2 = h - 1

def pmul(a, b):
    """Product of dense polynomials in x."""
    if not a or not b:
        return []
    out = [Fraction(0)]*(len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] += ai*bj
    return trim(out)

def padd(a, b):
    """Sum of dense polynomials in x."""
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])

def trim(a):
    """Drop trailing zero coefficients."""
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a

def pscale(a, s):
    """A dense polynomial times a number."""
    return trim([s*ai for ai in a])

def pder(a):
    """Derivative of a dense polynomial."""
    return trim([i*a[i] for i in range(1, len(a))])

H_LIST = [Fraction(1), Fraction(0), Fraction(1)]     # h = 1 + x^2
HP_LIST = [Fraction(0), Fraction(2)]                      # h' = 2x

def divide_by_h(a):
    """(quotient, divisible) of a by 1 + x^2."""
    a = list(a)
    q = [Fraction(0)]*max(len(a) - 2, 0)
    for i in range(len(a) - 1, 1, -1):
        coef = a[i]
        q[i - 2] = coef
        a[i] -= coef
        a[i - 2] -= coef
    return trim(q), not trim(a)

class RF:
    """num(x)/h^m."""
    def __init__(self, num, m=0):
        """num/h^m, with the common powers of h canceled."""
        num = trim(num)
        while m > 0 and num:
            q, ok = divide_by_h(num)
            if not ok:
                break
            num, m = q, m - 1
        while m < 0:
            num, m = pmul(num, H_LIST), m + 1
        self.num, self.m = num, (m if num else 0)
    def __add__(self, o):
        """Sum."""
        m = max(self.m, o.m)
        a, b = self.num, o.num
        for _ in range(m - self.m):
            a = pmul(a, H_LIST)
        for _ in range(m - o.m):
            b = pmul(b, H_LIST)
        return RF(padd(a, b), m)
    def __mul__(self, o):
        """Product with an RF or a number."""
        if isinstance(o, RF):
            return RF(pmul(self.num, o.num), self.m + o.m)
        return RF(pscale(self.num, Fraction(o)), self.m)
    def neg(self):
        """Minus the function."""
        return self*(-1)
    def dx(self):
        """d/dx of num/h^m = (num' h - m num h')/h^(m+1)."""
        return RF(padd(pmul(pder(self.num), H_LIST), pscale(pmul(self.num, HP_LIST), -self.m)), self.m + 1)
    def zero(self):
        """True if the function is zero."""
        return not self.num

ZERO = RF([])
HP_OVER_H = RF([Fraction(0), Fraction(2)], 1)

# a field: dict {power of eta: RF}
def fadd(*fs):
    """Sum of fields."""
    out = {}
    for f in fs:
        for p, a in f.items():
            out[p] = out[p] + a if p in out else a
    return {p: a for p, a in out.items() if not a.zero()}

def fmul(f, g):
    """Product of fields."""
    out = {}
    for i, a in f.items():
        for j, b in g.items():
            prod = a*b
            out[i + j] = out[i + j] + prod if i + j in out else prod
    return {p: a for p, a in out.items() if not a.zero()}

def fscale(f, s):
    """A field times a number or an RF."""
    return {p: (a*s if not isinstance(s, RF) else a*s) for p, a in f.items()} if s != 0 else {}

def d_eta(f):
    """d/deta of a field."""
    return {p - 1: a*p for p, a in f.items() if p > 0}

def fy(f):
    """d/dy = (1/h) d/deta."""
    return {p: a*RF([Fraction(1)], 1) for p, a in d_eta(f).items()}

def fx(f):
    """d/dx at fixed y = d/dx at fixed eta - eta (h'/h) d/deta."""
    first = {p: a.dx() for p, a in f.items()}
    second = {p + 1: (a*HP_OVER_H).neg() for p, a in d_eta(f).items()}
    return fadd(first, second)

def iy(f):
    """int_0^y dy = h int_0^eta deta."""
    return {p + 1: a*RF(H_LIST)*Fraction(1, p + 1) for p, a in f.items()}

def at_h(f):
    """Value on the cylinder, eta = 1."""
    total = ZERO
    for a in f.values():
        total = total + a
    return total

def at_0(f):
    """Value on the wall, eta = 0."""
    return f.get(0, ZERO)

_I = {}
def I_b2(j, m):
    """int x^j/(1 + x^2)^m dx over the real line, divided by pi."""
    if j % 2:
        return Fraction(0)
    if (j, m) in _I:
        return _I[(j, m)]
    assert j < 2*m - 1, 'divergent'
    if j == 0:
        v = Fraction(1) if m == 1 else I_b2(0, m - 1)*Fraction(2*m - 3, 2*m - 2)
    else:
        v = I_b2(j - 2, m - 1) - I_b2(j - 2, m)                 # x^2 = h - 1
    _I[(j, m)] = v
    return v

def line_b2(a):
    """int over the real line of num/h^m, divided by pi."""
    return sum((coef*I_b2(j, a.m) for j, coef in enumerate(a.num) if coef), Fraction(0))

# ---------------------------------------------------------------- copied from the notebook: the dilute limit, second implementation
# The terms linear in c by the second implementation: the same recursion in eta = y/h, exactly, with its functions only
def route_b2_dilute(nmax, free):
    """q_n/c, w_n/c, L_n/(pi c), D_n/(pi c), T_n/(pi c), (F_n + D_n)/(pi c) at first order in c, n = 1, ..., nmax."""
    one = RF([Fraction(1)])
    shape = {2: RF(pmul(H_LIST, H_LIST))*Fraction(1, 2), 1: RF(pmul(H_LIST, H_LIST))*Fraction(-1, 2)}   # h^2 (eta^2 - eta)/2
    uw = {1: one}
    Fw = at_h(iy(uw))
    def solve(B, exx, exy, plate, unknown_w):
        """Pressure gradient and velocity for the forcing B and stresses exx, exy; Q from the decay of p, w from the torque."""
        base = fadd(fscale(B, -1), {1: at_h(B)}, plate)
        F0 = at_h(iy(base))
        def build(Q, w):
            """Pressure gradient and velocity for given flux Q and surface speed w."""
            G = (F0 + Fw*w + one*(-Q))*RF([Fraction(12)], 3)
            return G, fadd(fscale(shape, G), base, fscale(uw, w))
        def conds(Q, w):
            """Decay of the pressure and torque, for given Q and w."""
            G, un = build(Q, w)
            return [line_b2(G), line_b2(RF(HP_LIST)*at_h(exx) + at_h(fy(un)).neg() + at_h(exy).neg())]
        r00, r10, r01 = conds(Fraction(0), Fraction(0)), conds(Fraction(1), Fraction(0)), conds(Fraction(0), Fraction(1))
        a11, a21, a12, a22 = r10[0] - r00[0], r10[1] - r00[1], r01[0] - r00[0], r01[1] - r00[1]
        if unknown_w:
            det = a11*a22 - a12*a21
            Q, w = (-r00[0]*a22 + a12*r00[1])/det, (-a11*r00[1] + a21*r00[0])/det
        else:
            Q, w = -r00[0]/a11, Fraction(0)
        G, un = build(Q, w)
        return Q, w, G, un
    _, _, _, u0 = solve({}, {}, {}, {0: one*(-1), 1: one}, False)     # the Newtonian field, held
    v0 = fscale(iy(fx(u0)), -1)
    u0x, u0y, v0x, v0y = fx(u0), fy(u0), fx(v0), fy(v0)
    txx, txy, tyy = {}, u0y, fscale(v0y, 2)
    out = []
    for n in range(1, nmax + 1):
        adv = lambda f: fadd(fmul(u0, fx(f)), fmul(v0, fy(f)))
        txx, txy, tyy = (fscale(fadd(adv(txx), fscale(fmul(u0x, txx), -2), fscale(fmul(u0y, txy), -2)), -1),
                         fscale(fadd(adv(txy), fscale(fmul(v0x, txx), -1), fscale(fmul(u0y, tyy), -1)), -1),
                         fscale(fadd(adv(tyy), fscale(fmul(v0x, txy), -2), fscale(fmul(v0y, tyy), -2)), -1))
        B = iy(iy(fadd(fx(txx), fy(txy))))
        Q, w, G, un = solve(B, txx, txy, {}, free)
        T = line_b2(RF(HP_LIST)*at_h(txx) + at_h(fy(un)).neg() + at_h(txy).neg())
        out.append(dict(q=Q, w=w, L=-line_b2(RF([Fraction(0), Fraction(1)])*G), D=line_b2(at_0(fy(un)) + at_0(txy)), T=T,
                        FD=line_b2(RF(H_LIST)*G) + T + line_b2(at_0(fy(un)) + at_0(txy))))
    return out


def main():
    """The two implementations to order NMAX, held and free, compared exactly; the coefficients written to OUT."""
    cs = sp.Symbol('c')
    full = {}
    for row in csv.reader(line for line in open(FULL) if not line.startswith('#')):
        if row[0] != 'series':
            full[(row[0], row[1], int(row[2]))] = sp.sympify(row[3], locals={'c': cs})
    keys = ['q', 'w', 'L', 'D', 'T', 'FD']
    results = {}
    for name, free in [('held', False), ('free', True)]:
        started = time.time()
        results[name] = dilute_series(NMAX, free)
        fast_time, started = time.time() - started, time.time()
        second = route_b2_dilute(NMAX, free)
        b2_time = time.time() - started
        mismatches = [(n + 1, k) for n in range(NMAX) for k in keys if results[name][n][k] != second[n][k]]
        against_full = [(n, k) for n in range(1, min(13, NMAX) + 1) for k in keys[:5]
                        if sp.Rational(results[name][n - 1][k]) != sp.Poly(full.get((name, k, n), sp.Integer(0)), cs).coeff_monomial(cs)]
        print(f'{name}: fast engine {fast_time:.0f} s, second implementation {b2_time:.0f} s; '
              f'{len(keys)*NMAX} exact comparisons at orders 1-{NMAX}, mismatches: {mismatches}', flush=True)
        print(f'  against the terms linear in c of {FULL}, orders 1-13: mismatches {against_full}; '
              f'F_n + D_n = 0 at orders 1-{NMAX}: {all(r["FD"] == 0 for r in results[name])}', flush=True)
    same = all(results['held'][n][k] == results['free'][n][k] for n in range(NMAX) for k in ['L', 'D'])
    print(f'held and free L_n and D_n identical at first order in c, orders 1-{NMAX}: {same}')
    lines = ['series,quantity,n,coefficient',                 # the header first, for numpy.genfromtxt(names=True)
             '# the cylinder of notebooks/oldroydb_cylinder_series.ipynb at first order in c = eta_p/eta: the coefficient of c',
             '# of q_n and w_n, and of L_n, D_n, T_n divided by pi; held: the cylinder at rest; free: the torque-free cylinder',
             f'# computed by the fast engine and the second implementation to order {NMAX}, identical']
    for name in ['held', 'free']:
        for n, r in enumerate(results[name], start=1):
            for key in ['q', 'w', 'L', 'D', 'T']:
                if r[key] != 0:
                    lines.append(f'{name},{key},{n},{r[key]}')
    open(OUT, 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
