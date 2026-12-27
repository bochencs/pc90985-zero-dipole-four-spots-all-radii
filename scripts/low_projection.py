"""Independent LOW.md check from the chord residual and homogeneous coordinates."""
from collections import defaultdict
from math import comb, lcm

import sympy as sp

b, v, a, w, s = sp.symbols('b v a w s', real=True)
z = sp.symbols('z')
i = sp.I
Q = sp.Rational


def angular(power):
    # z = exp(2i theta), with a factor exp(i theta) absorbed in C and S.
    C, S = (z+1)/2, (z-1)/(2*i)
    pivot = b*S
    target = a*C + v*S
    diff_square = (1-b*b)*C**2
    chord = sum(comb(2*power, k) * pivot**(2*power-k)
                * diff_square**(k//2) * (target-pivot)**(k % 2)
                for k in range(2*power+1))
    residual = sp.Poly(target**(2*power)-chord, z)
    constant = residual.nth(power)
    nonconstant = 0
    for ell in range(1, power+1):
        sine = sp.expand(sp.im((b+i*s)**ell))
        sine_factor = sp.cancel(sine/s)
        signed = (-v+i*a)**ell * sine_factor/ell
        nonconstant += 2*sp.re(residual.nth(power+ell)*signed)
    outputs = []
    for expression in [constant, nonconstant]:
        pol = sp.Poly(expression, a, s)
        assert all(na % 2 == ns % 2 == 0 for na, ns in pol.monoms())
        outputs.append(sum(c*(1-v*v)**(na//2)*(1-b*b)**(ns//2)
                           for (na, ns), c in pol.terms()))
    return outputs


def checks(j, angular_polys):
    mean, projected = 0, 0
    for r in range(1, j+1):
        integral = sum(Q((-1)**k * comb(r, k), 2*(j-r+k)+1) for k in range(r+1))
        coeff = (2*j+1)*comb(2*j, 2*r)*w**r*(1-w)**(j-r)*integral
        mean += coeff*angular_polys[r][0]
        projected += coeff*angular_polys[r][1]
    quotient = sp.cancel(mean/b)
    assert sp.denom(quotient).is_number
    at_square = [0, 2, Q(8, 3), Q(44, 15), Q(64, 21)][j]
    assert projected.subs({b: 0, w: 1, v: 1}) == at_square

    # Taylor polynomials by differentiation of sqrt and asin at the origin.
    root = sp.series(sp.sqrt(1-b**2), b, 0, 18).removeO()
    aux = root + b*sp.series(sp.asin(b), b, 0, 17).removeO()
    root_tail = -root.subs(b, 1)*b**18
    aux_tail = (Q(11, 7)-aux.subs(b, 1))*b**18

    radius = 1-w+w*b*b
    slopes = [0, 2+radius/2, 6*radius, -Q(4, 5)+Q(9, 2)*radius+5*radius**2,
              -Q(128, 105)+3*radius+11*radius**2]
    base = at_square-slopes[j]*w*b*(v-b)-(2-w-v+b*b)/1000
    base -= root*(projected+quotient)-aux*quotient
    bounds = [base, -root_tail*(projected+quotient), aux_tail*quotient]
    data = [sp.Poly(f, w, b, v, domain=sp.QQ) for f in bounds]
    denominator = lcm(*(c.q for pol in data for c in pol.coeffs()))
    for sign in [-1, 1]:
        transformed = []
        for pol in data:
            coeffs = {(pw, pb, pv): int(c*denominator)*sign**pb for (pw, pb, pv), c in pol.terms()}
            # Orient w via W/(1+W), b via sign*B/(1+B), v via (V-1)/(V+1).
            for axis, degree in enumerate((12, 64, 12)):
                out = defaultdict(int)
                for key, coeff in coeffs.items():
                    k = key[axis]
                    assert k <= degree
                    for h in (range(k+1) if axis == 2 else (k,)):
                        first = (-1)**(k-h)*comb(k, h)*coeff
                        for r in range(degree-k+1):
                            out[key[:axis]+(r+h,)+key[axis+1:]] += first*comb(degree-k, r)
                coeffs = out
            transformed.append(coeffs)
        zeros = []
        for pw in range(13):
            for pb in range(65):
                for pv in range(13):
                    key = pw, pb, pv
                    C0, C1, C2 = (d[key] for d in transformed)
                    low = min(C0, C0+C1, C0+C2, C0+C1+C2)
                    assert low >= 0, (j, sign, key, low)
                    if low == 0:
                        zeros.append(key)
        print(f'power {2*j}, sign {sign:+d}, 10985 nonnegative, zero indices {zeros}')


if __name__ == '__main__':
    values = {}
    for j in range(1, 5):
        values[j] = angular(j)
        checks(j, values)
