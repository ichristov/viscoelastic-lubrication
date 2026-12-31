#!/usr/bin/env python3
"""The long runs behind notebooks/oldroydb_cylinder_series.ipynb: the series of the cylinder to order 13, checked exactly.

1. The engine of the notebook (SymPy, general-purpose simplification) at order 4, for the cylinder held at rest and for the
   torque-free cylinder: about ten minutes and half an hour. The notebook runs it to order 3 and records order 4 from here.
2. The fast engine of the notebook to order 13, held and free: a few minutes.
3. The second implementation, that of notebooks/oldroydb_cylinder_series_checks.ipynb (exact, in eta = y/h, one rational c at a time), at c = 1/13, 2/13, ..., 13/13,
   held and free, to order 13, compared exactly with the fast engine: about half an hour. The coefficients of order n >= 2
   are polynomials in c of degree at most n - 1 with no constant term, and those of order 1 are proportional to c, so
   thirteen values of c determine them.

The code below is copied from the two notebooks, cell by cell, so that this script runs on its own:

    python3 tools/oldroydb_cylinder_series_runs.py

Needs SymPy. Writes tools/oldroydb_cylinder_series_coefficients.csv and prints everything the notebook records.
"""
import sys
import time
from fractions import Fraction

import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

OUT = 'tools/oldroydb_cylinder_series_coefficients.csv'
NMAX = 13

# ---------------------------------------------------------------- copied from the notebook: the engine
# The series engine: fields order by order in De between y = 0 and the wall y = h(x)
x, y, c = sp.symbols('x y c', real=True)

def simplify_rational(f):
    """Put a rational expression over a common denominator and cancel."""
    return sp.cancel(sp.together(f))

def extra_stresses(n, u, v, txx, txy, tyy):
    """The De terms of the constitutive equations at order n, from the orders below n, moved to the right-hand side."""
    exx = exy = eyy = 0
    for j in range(n):
        k = n - 1 - j
        advect = lambda f: u[j]*sp.diff(f, x) + v[j]*sp.diff(f, y)
        exx = exx - (advect(txx[k]) - 2*sp.diff(u[j], x)*txx[k] - 2*sp.diff(u[j], y)*txy[k])
        exy = exy - (advect(txy[k]) - sp.diff(v[j], x)*txx[k] - sp.diff(u[j], y)*tyy[k])
        eyy = eyy - (advect(tyy[k]) - 2*sp.diff(v[j], x)*txy[k] - 2*sp.diff(v[j], y)*tyy[k])
    return simplify_rational(exx), simplify_rational(exy), simplify_rational(eyy)

def series_fields(h, nmax, geometry, integrate_x=None, surface='held', report=None):
    """Velocity, stresses, flux, pressure gradient and surface speed for n = 0, ..., nmax; geometry 'cylinder' or 'channel'."""
    # 'cylinder': wall y = 0 moving with u = -1; the cylinder y = h at rest ('held'), torque-free ('free'), or with
    # the surface speed surface(n) at order n (u = w, v = w h' on y = h); q_n from the decay of p_n, w_n from zero
    # torque; integrate_x integrates over the real line
    # 'channel': symmetry line y = 0, wall y = h at rest; q_0 = 1, q_n = 0 for n >= 1
    # report(n, fields), if given, is called after each order
    u, v, txx, txy, tyy, q, dp, w = [], [], [], [], [], [], [], []
    for n in range(nmax + 1):
        exx, exy, eyy = extra_stresses(n, u, v, txx, txy, tyy)
        S = sp.expand(simplify_rational(sp.diff(exx, x) + sp.diff(exy, y)))   # u_yy = dp/dx - S
        W = sp.integrate(sp.integrate(S, y), y)                                 # W_yy = S
        if geometry == 'cylinder':
            W = simplify_rational(W - y/h*W.subs(y, h))                         # W = 0 at y = 0 and at y = h
            Qn, wn = sp.Symbol('Q_n'), sp.Symbol('w_n')
            if surface == 'held':
                wn = 0
            elif surface != 'free':
                wn = surface(n)
            drive = sp.Rational(1, 2)*h if n == 0 else 0                        # minus the flux of the plate's Couette part
            base = (-(1 - y/h) if n == 0 else 0) + wn*y/h                       # u = -1 (n = 0) at y = 0, u = w_n at y = h
            FW = simplify_rational(sp.integrate(sp.expand(W), (y, 0, h)))
            dpn = simplify_rational(-12*(Qn + drive - wn*h/2 + FW)/h**3)
            un = simplify_rational(dpn/2*(y**2 - y*h) - W + base)
            # the pressure decays at both ends; the torque, the tangential traction on y = h, vanishes if free
            conditions = [integrate_x(dpn)]
            unknowns = [Qn]
            if surface == 'free':
                conditions.append(integrate_x((sp.diff(h, x)*exx - sp.diff(un, y) - exy).subs(y, h)))
                unknowns.append(wn)
            solution = sp.solve(conditions, unknowns, dict=True)[0]
            qn = sp.simplify(solution[Qn])
            wn = sp.simplify(solution.get(wn, wn)) if surface == 'free' else wn
            dpn = simplify_rational(dpn.subs(solution))
            un = simplify_rational(un.subs(solution))
        else:
            W = simplify_rational(W - W.subs(y, h))                             # W_y = 0 at y = 0 (S is odd in y), W = 0 at y = h
            FW = simplify_rational(sp.integrate(sp.expand(W), (y, 0, h)))
            qn, wn = (1 if n == 0 else 0), 0
            dpn = simplify_rational(-3*(qn + FW)/h**3)
            un = simplify_rational(dpn/2*(y**2 - h**2) - W)
        vn = simplify_rational(-sp.integrate(sp.expand(sp.diff(un, x)), (y, 0, y)))   # continuity, v = 0 at y = 0
        u.append(un)
        v.append(vn)
        q.append(qn)
        dp.append(dpn)
        w.append(wn)
        txx.append(exx)
        txy.append(simplify_rational(c*sp.diff(un, y) + exy))
        tyy.append(simplify_rational(2*c*sp.diff(vn, y) + eyy))
        if report is not None:
            report(n, (u, v, txx, txy, tyy, q, dp, w))
    return u, v, txx, txy, tyy, q, dp, w


# ---------------------------------------------------------------- copied from the notebook: the cylinder quantities
h = 1 + x**2

def real_line(f):
    """Integral over the real line of a function rational in x and polynomial in any symbol other than c."""
    numer, denom = simplify_rational(f).as_numer_denom()
    others = sorted(numer.free_symbols - {x, c}, key=str)
    if not others:
        return sp.integrate(simplify_rational(f), (x, -sp.oo, sp.oo))
    poly = sp.Poly(sp.expand(numer), *others)
    return sum(sp.Mul(*[s**e for s, e in zip(others, monom)])*sp.integrate(simplify_rational(a/denom), (x, -sp.oo, sp.oo))
               for monom, a in poly.terms())

def cylinder_quantities(n, fields):
    """q_n, w_n, L_n, D_n, T_n and F_n + D_n of the cylinder at order n."""
    u, v, txx, txy, tyy, q, dp, w = fields
    hp = sp.diff(h, x)
    p = sp.integrate(dp[n], x)
    p = sp.simplify(p - sp.limit(p, x, -sp.oo))
    lift = sp.simplify(real_line(p))
    drag = sp.simplify(real_line(((1 - c)*sp.diff(u[n], y) + txy[n]).subs(y, 0)))
    traction = (hp*txx[n] - (1 - c)*sp.diff(u[n], y) - txy[n]).subs(y, h)   # tangential traction on y = h, leading order
    torque = sp.simplify(real_line(traction))
    force = sp.simplify(real_line(-hp*p.subs(y, h)) + torque)                 # int (h' sigma_xx - sigma_xy) on y = h
    return dict(q=q[n], w=w[n], L=lift, D=drag, T=torque, FD=sp.simplify(force + drag))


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

def route_b2(c, nmax, free):
    """q_n, w_n, L_n/pi, D_n/pi, T_n/pi, (F_n + D_n)/pi for n = 0, ..., nmax at the rational c."""
    c = Fraction(c)
    one = RF([Fraction(1)])
    u, v, txx, txy, tyy, out = [], [], [], [], [], []
    for n in range(nmax + 1):
        exx, exy, eyy = {}, {}, {}
        for j in range(n):
            m = n - 1 - j
            adv = lambda f: fadd(fmul(u[j], fx(f)), fmul(v[j], fy(f)))
            exx = fadd(exx, fscale(fadd(adv(txx[m]), fscale(fmul(fx(u[j]), txx[m]), -2), fscale(fmul(fy(u[j]), txy[m]), -2)), -1))
            exy = fadd(exy, fscale(fadd(adv(txy[m]), fscale(fmul(fx(v[j]), txx[m]), -1), fscale(fmul(fy(u[j]), tyy[m]), -1)), -1))
            eyy = fadd(eyy, fscale(fadd(adv(tyy[m]), fscale(fmul(fx(v[j]), txy[m]), -2), fscale(fmul(fy(v[j]), tyy[m]), -2)), -1))
        B = iy(iy(fadd(fx(exx), fy(exy))))
        base = fadd(fscale(B, -1), {1: at_h(B)})                      # eta = y/h: vanishes at both walls
        if n == 0:
            base = fadd(base, {0: one*(-1), 1: one})
        uw = {1: one}
        F0, Fw = at_h(iy(base)), at_h(iy(uw))
        shape = {2: RF(pmul(H_LIST, H_LIST))*Fraction(1, 2), 1: RF(pmul(H_LIST, H_LIST))*Fraction(-1, 2)}   # (y^2 - y h)/2 = h^2 (eta^2 - eta)/2
        def build(Q, w):
            """Pressure gradient and velocity for given flux Q and surface speed w."""
            G = (F0 + Fw*w + one*(-Q))*RF([Fraction(12)], 3)
            return G, fadd(fscale(shape, G), base, fscale(uw, w))
        def conds(Q, w):
            """Decay of the pressure and torque, for given Q and w."""
            G, un = build(Q, w)
            return [line_b2(G), line_b2(RF(HP_LIST)*at_h(exx) + at_h(fy(un)).neg() + at_h(exy).neg())]
        r00, r10, r01 = conds(Fraction(0), Fraction(0)), conds(Fraction(1), Fraction(0)), conds(Fraction(0), Fraction(1))
        a11, a21 = r10[0] - r00[0], r10[1] - r00[1]
        a12, a22 = r01[0] - r00[0], r01[1] - r00[1]
        if free:
            det = a11*a22 - a12*a21
            Q = (-r00[0]*a22 + a12*r00[1])/det
            w = (-a11*r00[1] + a21*r00[0])/det
        else:
            Q, w = -r00[0]/a11, Fraction(0)
        G, un = build(Q, w)
        vn = fscale(iy(fx(un)), -1)
        u.append(un); v.append(vn)
        txx.append(exx); txy.append(fadd(fscale(fy(un), c), exy)); tyy.append(fadd(fscale(fy(vn), 2*c), eyy))
        T = line_b2(RF(HP_LIST)*at_h(exx) + at_h(fy(un)).neg() + at_h(exy).neg())
        D = line_b2(at_0(fy(un)) + at_0(exy))
        L = -line_b2(RF([Fraction(0), Fraction(1)])*G)
        out.append(dict(q=Q, w=w, L=L, D=D, T=T, FD=line_b2(RF(H_LIST)*G) + T + D))
    return out


def main():
    """The three runs, printed, and the coefficients written to OUT."""
    cs = sp.Symbol('c')
    print('1. THE ENGINE OF THE NOTEBOOK AT ORDER 4')
    for surface in ['held', 'free']:
        started, rows = time.time(), []
        series_fields(h, 4, 'cylinder', integrate_x=real_line, surface=surface,
                      report=lambda n, f: rows.append(cylinder_quantities(n, f)))
        r = rows[4]
        print(f'  {surface} n = 4: ' + ', '.join(f'{k} = {sp.factor(r[k])}' for k in ['q', 'w', 'L', 'D', 'T', 'FD'])
              + f'   ({time.time() - started:.0f} s)', flush=True)
    print('2. THE FAST ENGINE TO ORDER 13')
    results = {}
    for name, free in [('held', False), ('free', True)]:
        started = time.time()
        results[name] = fast_series(NMAX, free)
        print(f'  {name}: {time.time() - started:.0f} s', flush=True)
    print('3. THE SECOND IMPLEMENTATION AT c = i/13, i = 1, ..., 13, AGAINST THE FAST ENGINE, EXACTLY')
    for name, free in [('held', False), ('free', True)]:
        started, compared, mismatches = time.time(), 0, []
        for i in range(1, NMAX + 1):
            second = route_b2(Fraction(i, NMAX), NMAX, free)
            for n in range(NMAX + 1):
                for key in ['q', 'w', 'L', 'D', 'T', 'FD']:
                    compared += 1
                    if sp.Rational(str(results[name][n][key].as_expr().subs(cs, sp.Rational(i, NMAX)))) != \
                            sp.Rational(second[n][key].numerator, second[n][key].denominator):
                        mismatches.append((i, n, key))
        print(f'  {name}: {compared} exact comparisons at orders 0-{NMAX}, mismatches: {mismatches}   ({time.time() - started:.0f} s)', flush=True)
    lines = ['series,quantity,n,coefficient',                 # the header first, for numpy.genfromtxt(names=True)
             '# the cylinder of notebooks/oldroydb_cylinder_series.ipynb: q_n and w_n as they are, L_n, D_n, T_n divided by pi',
             '# held: the cylinder at rest; free: the torque-free cylinder; the coefficients are polynomials in c = eta_p/eta',
             f'# computed by the fast engine to order {NMAX} and checked exactly by the second implementation at c = i/{NMAX}']
    for name in ['held', 'free']:
        for n in range(NMAX + 1):
            for key in ['q', 'w', 'L', 'D', 'T']:
                value = results[name][n][key].as_expr()
                if value != 0:
                    lines.append(f'{name},{key},{n},{value}')
    open(OUT, 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
