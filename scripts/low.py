"""Rational tensor Bernstein checks for the residual secant in PC-090985."""

from math import comb, lcm

import numpy as np
import sympy as sp

w, b, v = sp.symbols("w b v")
T, U = sp.chebyshevt, sp.chebyshevu
R = sp.Rational
z = 1 - w * (1 - b**2)
correction = (0, 2 + z / 2, 6 * z, -R(4, 5) + R(9, 2) * z + 5 * z**2,
              -R(128, 105) + 3 * z + 11 * z**2)


def margin(j):
    depth = 8
    d = [R(comb(2 * k, k), 4**k * (2 * k - 1)) for k in range(1, depth + 1)]
    s = 1 - sum(c * b ** (2 * k) for k, c in enumerate(d, 1))
    g = 1 + sum(c * b ** (2 * k) / (2 * k - 1) for k, c in enumerate(d, 1))
    ds = -s.subs(b, 1) * b ** (2 * depth + 2)
    dg = (R(11, 7) - g.subs(b, 1)) * b ** (2 * depth + 2)
    angular_s = 0
    angular_g = 0
    for ell in range(1, j + 1):
        coeff = sum(comb(j, i) * w**i * (1 - w) ** (j-i)
                    * R(2 * comb(2*i, i-ell), comb(2*i, i)) for i in range(ell, j+1))
        h = (v-b) * sp.cancel(U(2*ell-1, b) / b)
        q = U(ell-1, b) / ell * ((1 + U(2*ell-2, b)) * T(ell, v)
                               - U(2*ell-1, b) * T(ell-1, v))
        q -= 2 * b * h * sum(U(k-1, b) * T(k, v) / k for k in range(1, ell))
        angular_s += coeff * (q - h)
        angular_g += coeff * h
    star = (angular_s + angular_g).subs({w: 1, b: 0, v: 1})
    base = star - (s * angular_s + g * angular_g)
    base -= correction[j] * w * b * (v-b) + (2-w-v+b**2) / 1000
    return [sp.Poly(p, w, b, v, domain=sp.QQ)
            for p in (base, -ds * angular_s, -dg * angular_g)]


def basis(n, degree, lo, hi):
    # Map z^k to degree-n Bernstein coefficients on [lo,hi].
    factor = lcm(*(comb(n, k) for k in range(degree+1)))
    return np.array([
        [sum(
            comb(k, h) * lo ** (k-h) * (hi-lo)**h * comb(i, h) * (factor // comb(n, h))
            for h in range(min(i, k)+1)) for k in range(degree+1)]
        for i in range(n+1)], dtype=object)


def check(j):
    polys = margin(j)
    terms = [(i, index, sp.Rational(c)) for i, p in enumerate(polys) for index,c in p.terms()]
    den = lcm(*(int(c.q) for _,_,c in terms))
    deg = [max(index[k] for _,index,_ in terms) for k in range(3)]
    poly = np.zeros([3] + [n+1 for n in deg], dtype=object)
    for i, index, c in terms:
        poly[(i,) + index] = int(den*c)

    for sign in (-1, 1):
        result = poly
        for k, (n, lo, hi) in enumerate(((12, 0, 1), (64, 0, sign), (12, -1, 1))):
            result = np.tensordot(result, basis(n, deg[k], lo, hi), axes=(1, 1))
        low = result[0] + np.minimum(result[1], 0) + np.minimum(result[2], 0)
        if low.min() < 0:
            raise ValueError((j, sign, np.unravel_index(low.argmin(), low.shape)))
        print(f"j={j} sign={sign:+d} degrees={deg} checked={low.size} zeros={np.count_nonzero(low == 0)}")


if __name__ == "__main__":
    for j in range(1, 5):
        check(j)
