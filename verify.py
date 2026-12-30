#!/usr/bin/env python3
"""Exact finite checks for the estimates and examples in main.tex. Python 3.8+.

Only the standard library is used. No network, data files or project imports.
The universal and infinite-dimensional arguments are in the manuscript.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from random import Random

if not __debug__:
    raise RuntimeError("Assertions must be enabled. Run without -O.")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def geometry():
    # Differentiate sum |z^a y^b|^2 in a holomorphic variable and
    # an independent conjugate variable. Store nonzero coefficients
    # indexed by exponents in (z, y, conjugate z, conjugate y).
    powers = ((4, 0), (0, 4), (1, 2))
    entries = {}
    for i, j in product(range(2), repeat=2):
        entry = {}
        for mon in powers:
            coef = mon[i] * mon[j]
            if coef:
                key = list(mon + mon)
                key[i] -= 1
                key[j + 2] -= 1
                entry[tuple(key)] = coef
        entries[i, j] = entry
    assert entries[0, 0] == {(3, 0, 3, 0): 16, (0, 2, 0, 2): 1}
    assert entries[0, 1] == {(0, 2, 1, 1): 2}
    assert entries[1, 0] == {(1, 1, 0, 2): 2}
    assert entries[1, 1] == {(0, 3, 0, 3): 16, (1, 1, 1, 1): 4}
    assert [2 * sum(a) for a in powers] == [8, 8, 6]
    count = 0
    for i, j, h in product(range(1, 11), repeat=3):
        orders = [dot(a, (i, j)) for a in powers] + [h]
        assert min(orders) <= 4 * min(i, j, h)
        count += 1
    # At t = 2^-64 the two axis points are inside, the midpoint outside.
    t = F(1, 2**64)
    assert t / 256 < t < F(1, 2**48 * 4**6)
    # The two points differing in the second phase in the last section.
    def rho_star(x, y, w):
        s = x*x + y*y + (x+y)**2
        return (1+s)*w*w + x**8 + y**8 + x*x*y**4 - 2*w
    half = F(1, 2)
    assert rho_star(half, -half, 1) < 0 < rho_star(half, half, 1)
    assert 7 * F(9, 4) / 64 < half
    # Jacobian of (w, w*z1, w*z2) with columns (w,z1,z2).
    for w, x, y in product(range(-2, 3), repeat=3):
        a, b, c = (1, 0, 0), (x, w, 0), (y, 0, w)
        minor = sum(a[i] * (b[(i+1) % 3]*c[(i+2) % 3]
                            - b[(i+2) % 3]*c[(i+1) % 3]) for i in range(3))
        assert minor == w*w
    print("Geometry: Levi entries, %d order triples, midpoint, phases and minor OK" % count)


def simplex():
    # Set T=1. Integrate the other k-1 variables first, then expand
    # (1-s)^(k-1)/(k-1)! and integrate s^power term by term.
    count = 0
    for power, k in product(range(10), range(1, 6)):
        integral = sum(F((-1)**j * comb(k-1, j), power+j+1)
                       for j in range(k)) / factorial(k-1)
        assert integral == F(1, prod(range(power+1, power+k+1)))
        count += 1
    assert count == 50
    print("Moments: %d simplex integrals, including power zero, OK" % count)


def vertices():
    rows = ((4, 0), (0, 4), (1, 2))
    points = set()
    for (a, b), (c, d) in combinations(rows, 2):
        det = a*d - b*c
        point = (F(d-b, det), F(a-c, det))
        if all(dot(row, point) >= 1 for row in rows):
            points.add(point)
    assert points == {(F(1, 2), F(1, 4)), (F(1, 4), F(3, 8))}
    return sorted(points, key=lambda point: point[1])


def sublevels(points):
    # Check the crossover of the two u-bounds and the log coefficient.
    y0, y1 = (point[1] for point in points)
    assert 1 - 2*y1 == F(1, 4) and y1 - y0 == F(1, 8)
    assert F(1, 4) + 2*y1 == 1
    # A separate dyadic lower check for the logarithm. At h=2^(-8d)
    # each disjoint box (u/4,u/2) x (v/4,v/2) contributes 3h/128.
    depths = (1, 2, 5, 9, 64, 256, 1024)
    for d in depths:
        h, mass, last = F(1, 2**(8*d)), F(0), F(1)
        for j in range(2*d, 3*d):
            v = F(1, 2**j)
            u = h / v**2
            assert v/2 <= last
            last = v/4
            assert (u/2)**4 + (v/2)**4 + (u/2)*(v/2)**2 <= h/2
            mass += (u/4) * ((v/2)**2 - (v/4)**2) / 2
        assert mass == 3*d*h/128
    print("Sublevels: two vertices and %d disjoint-box sums OK" % len(depths))


def exponents(points):
    half = F(1, 2)

    def cost(r, point):
        x, y = point
        return x + (1 + r/2)*y

    def a(r):
        return min(cost(r, point) for point in points)

    grid = {F(i, j) for j in range(1, 21) for i in range(j+1, 55)}
    assert len(grid) == 550
    extra = {2 + sign * F(1, 10**d)
             for sign in (-1, 1) for d in (6, 12, 100, 500)}
    for p in grid | extra:
        q = p / (p-1)
        assert 1/p + 1/q == 1 and p*(q-1) == q
        gain = abs(half - 1/p)/8
        for r in (p, q):
            y = F(3, 8) if r < 2 else F(1, 4)
            assert a(r) == 1 + (r/2-1)*y
        for x, y in points:
            assert cost(p, (x, y))/p + cost(q, (x, y))/q == 1
        # Both the ball integral (k=n-2) and the local set (k=n-1).
        for k in (1, 2, 3, 17, 10000):
            assert k+1 - (k+a(p))/p - (k+a(q))/q == gain
    assert a(F(2)) == 1 and 1-a(F(1))-F(1, 8) == F(1, 16)
    print("Exponents: %d rational grid values, %d near 2 and endpoint gain OK"
          % (len(grid), len(extra)))


def certificates(points):
    # k=1, p=4. Inside the rectangle with sides between 1/8 and 1/4
    # times their scales, F <= 1/(32N). Bernoulli gives (1-F)^L >=
    # 29/32 for L <= 3N. Divide all moments by pi^3 before combining.
    assert F(2, 256) + F(1, 64) <= F(1, 32)
    powers = (1024, 2048, 4096, 8192)
    for b in powers:
        n = 2**b

        def lower(r, point):
            x, y = point
            exponent = b * (x + (1 + r/2)*y) + 3*r/2
            assert exponent.denominator == 1 and r*n/2 + 1 <= 3*n
            return F(29, 32*64*2**int(exponent)) / (r*n/2+1)

        # Use the unrelaxed simplex denominator and log(2)<1.
        upper2 = F(1+b, 2*n*(n+1))
        lower4 = lower(F(4), points[0])
        lower_dual = lower(F(4, 3), points[1])
        ratio4 = lower4 * lower_dual**3 / upper2**4
        assert ratio4 > 2**max(0, b//8-160)
    print("Lower bounds: %d large-integer certificates at p=4 in C^3 OK" % len(powers))


def compression():
    # J embeds the first three coordinates in R^5. Q retains the first
    # two in R^3. Compute the projection onto span(g,h) by a Gram inverse.
    # QJ* sends g to m and h to 2m, while J* alone has rank two here.
    rng = Random(95070)
    tested = 0
    for _ in range(100):
        u, v, a, b, d = (rng.randint(1, 7) for _ in range(5))
        g, h = (u, v, a, b, 0), (2*u, 2*v, 2*a+1, d, 1)
        gg, gh, hh = dot(g, g), dot(g, h), dot(h, h)
        det = gg*hh - gh**2
        assert det > 0
        rows = list(zip(g, h))
        inv_rows = [(F(hh*x-gh*y, det), F(gg*y-gh*x, det)) for x, y in rows]
        P = [[dot(v1, v2) for v2 in rows] for v1 in inv_rows]
        assert all(dot(row, g) == x and dot(row, h) == y
                   for row, (x, y) in zip(P, rows))
        for i, j in product(range(5), repeat=2):
            assert P[i][j] == P[j][i] == dot(P[i], P[j])
        m = (u, v)
        mm = dot(m, m)
        lam = P[0][0] + P[1][1]
        for i, j in product(range(2), repeat=2):
            assert P[i][j] == lam*m[i]*m[j]/mm
        assert F(mm, gg) <= lam <= 1
        # Minimize over all lifts of coefficient one, independently
        # of the projection matrix. These lifts are g + t*(h-2*g).
        direction = tuple(y - 2*x for x, y in rows)
        t = -F(dot(g, direction), dot(direction, direction))
        minimizer = tuple(x + t*y for x, y in zip(g, direction))
        assert dot(minimizer, direction) == 0
        assert minimizer[:2] == m
        assert lam * dot(minimizer, minimizer) == mm
        tested += 1
    print("Compression: %d exact finite Gram projections OK" % tested)


def normal_factor():
    for n in range(3, 18):
        # Expansion in x=(w-t)/(2t). Multiply (1+x)^(-n-1)
        # by (1+x)^(n+1) through degree 12.
        series = [(-1)**j * comb(n+j, j) for j in range(13)]
        for r in range(13):
            assert sum(comb(n+1, j) * series[r-j]
                       for j in range(min(n+1, r)+1)) == int(r == 0)
        assert 2 + (n-3) + 1 == n
        decay = F(2**n, 2**(2*(n+1)))
        assert decay == F(1, 2**(n+2)) <= F(1, 32)
        for m in (0, 1, 13, 61):
            total = sum((j+1) * decay**j for j in range(m+1))
            assert total*(1-decay)**2 == 1-(m+2)*decay**(m+1)+(m+1)*decay**(m+2)
    print("Localization: peak series and shell sums in dimensions 3 through 17 OK")


def transition_and_perturbations():
    # Integrate 1,y,y^2 over the limiting interval for y/log N.
    left, right = F(1, 4), F(3, 8)
    mean, second = [(right**j-left**j) / (j*(right-left)) for j in (2, 3)]
    variance = second - mean**2
    assert 4 * 8**2 * variance / 2 == F(1, 6)
    # The stationary point of s*(1-s)^(4N) is 1/(4N+1).
    for n in (2, 3, 4, 31, 101, 2**40):
        s = F(1, 4*n + 1)
        assert (1-s) - 4*n*s == 0
        assert s < F(1, 2*n) < 1

    count = 0
    for degree in range(3, 33):
        for block, power in product((1, 2, 3, 7), range(1, degree-1)):
            alpha = block * power
            if alpha == 1:
                continue
            sigma = 1 - F(power+1, degree)
            assert sigma > 0
            # Two ends of the face X + power*Y = 1.
            y0 = F(1, degree)
            y1 = (1-y0) / power
            assert y1-y0 == sigma/power
            points = [(1-power*y, y) for y in (y0, y1)]
            assert all(min(x, y) >= y0 for x, y in points)
            # Check the volume cost when t is replaced by a larger scale.
            assert F(block+1 + alpha-1, degree) + block*sigma == block

            def cost(r):
                return min(block*x + (1 + (alpha-1)*r/2)*y for x, y in points)

            assert cost(F(2)) == block
            for p in (F(6, 5), F(3, 2), F(2), F(17, 8), F(12), 2+F(1, 10**60)):
                q = p/(p-1)
                assert (p/2-1)/p + (q/2-1)/q == 0
                delta = (alpha-1)*sigma/power * abs(F(1, 2) - 1/p)
                assert block - cost(p)/p - cost(q)/q == delta
                assert (block - cost(F(1)) - F(alpha-1, 2*degree)
                        == (alpha-1)*sigma/(2*power))
                count += 1
    print("Transition variance, supremum critical points and %d perturbation cases OK"
          % count)


if __name__ == "__main__":
    geometry()
    simplex()
    endpoints = vertices()
    sublevels(endpoints)
    exponents(endpoints)
    certificates(endpoints)
    compression()
    normal_factor()
    transition_and_perturbations()
    print("PASS. Finite checks only. See main.tex for the analytic proofs.")
