#!/usr/bin/env python3
"""Reference solution of the planar pendulum at t = 10 (used by problems/pendulum.c).

Pendulum of unit mass and length L = 1, g = 9.81, released horizontally at rest:
x = L sin(th), y = -L cos(th), th(0) = pi/2, th'(0) = 0, th'' = -(g/L) sin(th).

Two independent computations:
 1. Taylor-series integrator in 50-digit decimal arithmetic (steps h and h/2 compared);
 2. closed form with Jacobi elliptic functions, sin(th/2) = k cd(w t, k) = k cn/dn, k = sin(th0/2),
    w = sqrt(g/L), evaluated with the AGM / descending Landen scheme (A&S 16.4) in
    double precision.
Prints x, y, u, v, lambda at tend and the agreement between the two (needs only the
Python standard library).  Multiplier: lambda = (u^2 + v^2 - g y)/2 (see pendulum.c).
"""
import math
from decimal import Decimal as D, getcontext

getcontext().prec = 60
G = D("9.81")
TEND = D(10)


def dpi():
    # Machin formula
    def atan_inv(n):
        n = D(n)
        term = 1 / n
        s = term
        k = 1
        while abs(term) > D(10) ** -(getcontext().prec + 2):
            term = -term / (n * n)
            k += 2
            s += term / k
        return s
    return 4 * (4 * atan_inv(5) - atan_inv(239))


PI = dpi()


def taylor(h, order=45):
    th, p = PI / 2, D(0)
    n = int(round(TEND / h))
    for _ in range(n):
        a = [D(0)] * (order + 2)   # coefficients of th
        s = [D(0)] * (order + 2)   # sin th
        c = [D(0)] * (order + 2)   # cos th
        a[0], a[1] = th, p
        # s0, c0 from series of sin/cos of th (Taylor of sin/cos at a point)
        s[0], c[0] = dsin(th), dcos(th)
        for k in range(order):
            # (k+1) s_{k+1} = sum_j c_j (k+1-j) a_{k+1-j}; same for c
            ss = sum(c[j] * (k + 1 - j) * a[k + 1 - j] for j in range(k + 1))
            cc = -sum(s[j] * (k + 1 - j) * a[k + 1 - j] for j in range(k + 1))
            s[k + 1] = ss / (k + 1)
            c[k + 1] = cc / (k + 1)
            if k >= 0:
                a[k + 2] = -G * s[k] / ((k + 2) * (k + 1))
        th = sum(a[k] * h ** k for k in range(order))
        p = sum(k * a[k] * h ** (k - 1) for k in range(1, order + 1))
    return th, p


def dsin(x):
    x = x % (2 * PI)
    term, s, k = x, x, 1
    while abs(term) > D(10) ** -(getcontext().prec + 2):
        term = -term * x * x / ((2 * k) * (2 * k + 1))
        s += term
        k += 1
    return s


def dcos(x):
    return dsin(x + PI / 2)


def elliptic_agm(u, m):
    a, b, c = [1.0], [math.sqrt(1 - m)], [math.sqrt(m)]
    n = 0
    while abs(c[n]) > 1e-17 and n < 30:
        a.append((a[n] + b[n]) / 2)
        b.append(math.sqrt(a[n] * b[n]))
        c.append((a[n] - b[n]) / 2)
        n += 1
    K = math.pi / (2 * a[n])
    u = math.fmod(u, 4 * K)          # cn, sn have period 4K
    phi = 2 ** n * a[n] * u
    for i in range(n, 0, -1):
        phi = (phi + math.asin(c[i] / a[i] * math.sin(phi))) / 2
    sn, cn = math.sin(phi), math.cos(phi)
    dn = math.sqrt(1 - m * sn * sn)
    return sn, cn, dn


def closed_form():
    g = 9.81
    k = math.sin(math.pi / 4)
    w = math.sqrt(g)
    sn, cn, dn = elliptic_agm(w * 10.0, k * k)
    sh = k * cn / dn                  # sin(th/2) = k cd(w t)
    th = 2 * math.asin(sh)
    # th'^2 = 2 g cos(th) (energy, th0 = pi/2); d/du cd = -(1-k^2) sn/dn^2 gives the sign
    thp = -math.copysign(math.sqrt(2 * g * math.cos(th)), sn)
    return th, thp


def state(th, p, g):
    s, c = math.sin(th), math.cos(th)
    x, y, u, v = s, -c, c * p, s * p
    lam = (u * u + v * v - g * y) / 2
    return x, y, u, v, lam


if __name__ == "__main__":
    t1, p1 = taylor(D("0.05"))
    t2, p2 = taylor(D("0.025"))
    print("Taylor h=0.05 vs 0.025: |dth| = %.2e |dp| = %.2e" % (abs(t1 - t2), abs(p1 - p2)))
    print("theta = %s\ntheta' = %s" % (t1, p1))
    th, p = float(t1), float(p1)
    thc, pc = closed_form()
    print("closed form: theta = %.17g theta' = %.17g" % (thc, pc))
    print("agreement: |dth| = %.2e |dp| = %.2e" % (abs(th - thc), abs(p - pc)))
    # state with high precision trigonometry
    s, c = dsin(t1), dcos(t1)
    x, y, u, v = s, -c, c * p1, s * p1
    lam = (u * u + v * v - G * y) / 2
    for name, val in zip("x y u v lambda".split(), (x, y, u, v, lam)):
        print("%-7s %.17g" % (name, float(val)))
    sc = state(thc, pc, 9.81)
    print("closed-form state max diff: %.2e" %
          max(abs(float(a) - b) for a, b in zip((x, y, u, v, lam), sc)))
