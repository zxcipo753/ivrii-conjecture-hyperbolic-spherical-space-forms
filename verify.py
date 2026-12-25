#!/usr/bin/env python3
"""Finite computations for hyperbolic and spherical billiards.

Run under Python 3.8 or later. No files, third-party packages or network
access are needed. Frame and trajectory samples marked numerical use floating
point. The symbolic checks use rational arithmetic, sparse polynomials and
explicit quadratic extensions. These computations test identities and finite
examples. The general theorems and termination of the order search are
proved in the manuscript.
"""

from math import acos, acosh, atan, atanh, cosh, sinh, tanh
from fractions import Fraction as F
from itertools import product
from math import atan2, cos, exp, isqrt, pi, sin, sqrt, tan
from random import Random

checks = 0
controls = 0


def require(value, reason):
    global checks
    if not value:
        raise ArithmeticError(reason)
    checks += 1


def negative(detected, reason):
    global controls
    if not detected:
        raise ArithmeticError("undetected false variant - " + reason)
    controls += 1


def vec(*xs):
    return tuple(map(F, xs))


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def times(c, v):
    return tuple(c * a for a in v)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def rational_square(x):
    return (x >= 0 and isqrt(x.numerator)**2 == x.numerator
            and isqrt(x.denominator)**2 == x.denominator)


def diag(*values):
    return tuple(tuple(F(i == j) * v for i in range(len(values)))
                 for j, v in enumerate(values))


def tr(A):
    return tuple(zip(*A))


def mv(A, v):
    return tuple(dot(x, v) for x in A)


def mm(A, B):
    return tr(tuple(mv(A, v) for v in tr(B)))


def form(A, v, w):
    return dot(v, mv(A, w))


def plus(A, B, factor=1):
    return tuple(add(a, times(factor, b)) for a, b in zip(A, B))


def inverse(A):
    n = len(A)
    rows = [list(a + b) for a, b in zip(A, diag(*([1] * n)))]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i] != 0)
        rows[i], rows[j] = rows[j], rows[i]
        r = times(F(1) / rows[i][i], rows[i])
        rows[i] = list(r)
        for j in range(n):
            if i != j:
                rows[j] = list(add(rows[j], times(-rows[j][i], r)))
    return tuple(tuple(r[n:]) for r in rows)


def reflect(G, n, v):
    """G acts on covectors and n is a covector."""
    N = mv(G, n)
    return add(v, times(-2 * dot(n, v) / dot(n, N), N))


def flight(k, t):
    """Signed half-parameter tan(s/2) or tanh(s/2)."""
    t = F(t)
    den = 1 + k * t * t
    c, s = (1 - k * t * t) / den, 2 * t / den
    return ((c, -k * s), (s, c))


def frame_test():
    for k in (-1, 1):
        g = diag(k, 1, 1, 1)
        P, U = vec(1, 0, 0, 0), vec(0, F(3, 5), F(4, 5), 0)
        Z = tr((P, U))
        n = vec(0, 2, -3, 5)
        require(reflect(g, n, P) == P, "tangent reflection fixes contact")
        R = tr(tuple(reflect(g, n, v) for v in diag(1, 1, 1, 1)))
        require(mm(mm(tr(R), g), R) == g, "ambient isometry")
        require(mm(R, R) == diag(1, 1, 1, 1), "reflection involution")
        for a, b in product([F(1, 6), F(2, 5), F(-3, 8)], repeat=2):
            D = flight(k, a)
            require(mm(mm(tr(D), diag(k, 1)), D) == diag(k, 1),
                    "Jacobi sign in frame")
            require(mm(D, flight(k, b)) == flight(k, (a + b) / (1 - k*a*b)),
                    "flight addition")
            require(mm(R, mm(Z, D)) == mm(mm(R, Z), D), "matrix associativity for R, Z, D")
            basis = (vec(2, 3), vec(-5, 4))
            X, Y = tr(mm(Z, basis))
            WX, WY = tr(mm(mm(Z, flight(k, -a)), basis))
            omega = form(g, WX, Y) - form(g, WY, X)
            gram = form(g, X, X)*form(g, Y, Y) - form(g, X, Y)**2
            require(omega == -2 * D[1][0] * 23 and
                    omega**2 == 4 * D[1][0]**2 * gram / k, "orientation recovery")
            wrong = ((D[0][0], k * D[1][0]), D[1])
            negative(mm(mm(tr(wrong), diag(k, 1)), wrong) != diag(k, 1),
                     "wrong curvature sign gave an isometry")
    # Full spherical return at pi + pi. An antipodal point is not the same state.
    for d in range(2, 13):
        g = diag(*([1] * (d + 1)))
        X = g[0]
        n = g[-1]
        for r in (F(1, 8), F(4, 5), F(1), F(5, 2)):
            c, s = flight(1, r)[1][1], flight(1, r)[1][0]
            V = add(times(c, g[1]), times(s, n))
            require(dot(V, n) > 0 and dot(V, V) == 1 and dot(X, V) == 0,
                    "inward unit sphere state")
            state = (X, V)
            for j in (1, 2):
                x, v = state
                state = times(-1, x), reflect(g, n, times(-1, v))
                require((state == (X, V)) == (j == 2), "hemisphere least period two")
                require(dot(state[1], n) > 0, "inward reflection sign")
            negative(times(-1, X) != X, "identifying antipodes as a physical state")
            negative(dot(times(-1, V), n) < 0, "skipping specular reflection")
    # Hyperbolic orthogonal bouncing ball between two ultraparallel lines.
    g = diag(-1, 1, 1)
    X, V, Y = diag(1, 1, 1)
    Z = tr((X, V))
    for r in (F(1, 9), F(1, 3), F(4, 5)):
        D = flight(-1, r)
        X1, V1 = tr(mm(Z, D))
        N1 = mv(g, V1)
        require(dot(N1, X1) == 0 and reflect(g, N1, V1) == times(-1, V1),
                "normal impact in H")
        W = tr(tuple(reflect(g, V, reflect(g, N1, v)) for v in (X, V, Y)))
        require(mm(mm(W, Z), mm(D, D)) == Z, "one hyperbolic periodic orbit")
        negative(mm(W, Z) != Z and mv(W, Y) == Y and mv(W, X)[1] != 0,
                 "one periodic orbit confused with open identity")
        negative(D[1][0] > 0 and D[0][0] > 1, "a positive hyperbolic flight has zero sine")
    # Hyperbolic affine levels, including a lightlike defining vector.
    for a in (vec(1, 1, 0), vec(1, 2, 0), vec(2, 1, 0), vec(0, 1, 0)):
        b = form(g, a, X)
        normal = add(a, times(b, X))
        require(form(g, normal, X) == 0 and form(g, normal, normal) ==
                form(g, a, a) + b*b > 0, "H level normal")
        if b:
            l = mv(g, a)
            A = plus(tuple(times(x, l) for x in l), g, b*b)
            require(form(A, X, X) == 0 and mv(g, mv(A, X)) == times(b, normal),
                    "homogeneous level derivative")
        else:
            require(reflect(g, mv(g, normal), V) == times(-1, V),
                    "totally geodesic mirror")


def spherical_examples():
    """Compute wall events in floating point and sample the intervening arcs.

    The sampled cutoff margins give no continuous first-hit guarantee.
    """
    def unit(x):
        return times(1.0 / sqrt(dot(x, x)), x)

    def close(x, y):
        return max(abs(a - b) for a, b in zip(x, y)) < 2.e-9

    def check_orbit(d, m, extra):
        # Two sector normals and optional coordinate normals.
        h = pi / (2*m)
        walls = [(sin(h), sign*cos(h)) + (0.,)*(d-1) for sign in (1, -1)]
        if extra:
            walls += [tuple(float(i == j) for i in range(d+1)) for j in range(2, d+1)]
        P = unit((1., 0.) + tuple(0.23 + 0.02*i for i in range(d-1)))
        raw = (0., 1.) + tuple(sin(1.371*(i+1)) for i in range(d-1))
        V = unit(add(raw, times(-dot(P, raw), P)))
        T = pi if extra else 2*pi
        preimages = [(sin(h + j*pi/m), -cos(h + j*pi/m)) + (0.,)*(d-1)
                     for j in range(m)] + walls[2:]
        events = []
        for n in preimages:
            a, b = dot(n, P), dot(n, V)
            root = atan2(-a, b) % pi
            events.append(root)
            if not extra:
                events.append(root + pi)
        events.sort()
        expected = m + d - 1 if extra else 2*m
        gaps = [b - a for a, b in zip(events, events[1:] + [events[0]+T])]
        require(len(events) == expected and min(gaps) > 1.e-7 and max(gaps) < pi,
                "sector event count and cyclic time gaps")
        x, v, t = P, V, 0.
        collision_states, labels = [], []
        min_gap = 1.
        max_ratio = 0.
        for when in events + [T]:
            length = when-t
            for j in range(9):
                u = length*j/9
                point = add(times(cos(u), x), times(sin(u), v))
                values = [dot(n, point) for n in walls]
                require(min(values) > -2.e-10, "sampled point in the folded chamber")
                if extra:
                    min_gap = min(min_gap, sorted(values)[1]/sum(values))
                else:
                    max_ratio = max(max_ratio, dot(point[2:], point[2:])/point[0]**2)
            c, s = cos(length), sin(length)
            x, v = add(times(c, x), times(s, v)), add(times(-s, x), times(c, v))
            t = when
            if when == T:
                break
            distances = [dot(n, x) for n in walls]
            label = min(range(len(walls)), key=distances.__getitem__)
            n = walls[label]
            require(abs(distances[label]) < 1.e-9 and sorted(distances)[1] > 1.e-8,
                    "one active wall at the computed event")
            require(dot(n, v) < -1.e-8, "incoming velocity against the inward normal")
            v = add(v, times(-2*dot(v, n), n))
            require(dot(v, n) > 1.e-8 and abs(dot(x, v)) < 1.e-9,
                    "reflected velocity check")
            collision_states.append(x+v)
            labels.append(label)
        require(close(x, P) and close(v, V), "numerical return in the folded chamber")
        require(all(not close(collision_states[0], z) for z in collision_states[1:]),
                "no earlier sampled repeat of the first collision state")
        require((expected - (d+1)*(1 if extra else 2)) % 2 == 0, "determinant parity")
        if extra:
            require(all(labels.count(i) == 1 for i in range(2, d+1)), "single extra wall")
            eps = min(min_gap/3, 0.25/(d+1))
            phi = lambda s: exp(1/eps - 1/(eps-s)) if s < eps else 0.
            require(eps > 0 and phi(0.) == 1 and phi(min_gap) == 0 and
                    0 <= phi(0.01*eps) < 1, "simplex cutoff at three arguments")
        else:
            R = max_ratio+1.
            require(R > 1 and tan(h) > 0, "cap radius parameter from sampled ratios")
    for d, m in product((2, 3, 4, 6, 9, 12), (2, 3, 4, 5, 8, 13)):
        check_orbit(d, m, False)
    for d, m in product((2, 4, 6, 8, 10), (2, 4, 6, 10)):
        check_orbit(d, m, True)
    # None of the rotations for a sector of angle pi/3 is a half-turn.
    negative(all(abs(cos(2*pi*j/3)+1) > 0.49 for j in range(3)),
             "treating an odd sector count as antipodally invariant")


class TwoRoots:
    """Exact Q[r,s]/(r^2-A,s^2-B), even when the algebra is split."""
    rad = (F(1), F(2), F(3), F(6))

    def __init__(self, x):
        if isinstance(x, TwoRoots):
            self.a = x.a
        elif isinstance(x, tuple):
            self.a = tuple(map(F, x))
        else:
            self.a = (F(x), F(0), F(0), F(0))

    def __eq__(self, b):
        return self.a == TwoRoots(b).a

    def __add__(self, b):
        return TwoRoots(add(self.a, TwoRoots(b).a))

    __radd__ = __add__

    def __neg__(self):
        return TwoRoots(times(-1, self.a))

    def __sub__(self, b):
        return self + (-TwoRoots(b))

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        y = TwoRoots(b)
        out = [F(0)]*4
        for i, u in enumerate(self.a):
            for j, v in enumerate(y.a):
                if u and v:
                    out[i ^ j] += u*v*self.rad[i & j]
        return TwoRoots(tuple(out))

    __rmul__ = __mul__

    def flip(self, bit):
        return TwoRoots(tuple(-z if j & bit else z for j, z in enumerate(self.a)))

    def reciprocal(self):
        adj = self.flip(1)*self.flip(2)*self.flip(1).flip(2)
        norm = (adj*self).a
        if any(norm[1:]) or not norm[0]:
            raise ArithmeticError("nonunit in two-root algebra")
        return TwoRoots(times(1/norm[0], adj.a))

    def __truediv__(self, b):
        return self*TwoRoots(b).reciprocal()

    def __rtruediv__(self, b):
        return b*self.reciprocal()


def confocal_frames():
    """Check the whole ordered columns with both independent sign changes."""
    def det_class(B, Z):
        X, Y = Z
        z = form(B, X, Y)
        return z*z-form(B, X, X)*form(B, Y, Y)

    def step(G, B, Z, s):
        X, Y = Z
        a, b = form(B, X, X), form(B, X, Y)
        require(det_class(B, Z) == s*s, "root sign at transported cut")
        # A*c=s*J*c, choose c=(-(b+s),a).
        P = add(times(-b-s, X), times(a, Y))
        n = mv(B, P)
        require(form(B, P, P) == 0, "contact on quadric")
        require(reflect(G, n, P) == P, "contact fixed as vector")
        return tuple(reflect(G, n, v) for v in Z)

    def exercise(G, B0, t, Z, active=None):
        size = len(G)
        if active is None:
            active = size
        Ga = tuple(row[:active] for row in G[:active])
        B1 = inverse(plus(inverse(B0), Ga, t))
        def pad(A):
            return tuple(tuple(A[i][j] if i < active and j < active else F(0)
                               for j in range(size)) for i in range(size))
        B, C = pad(B0), pad(B1)
        require(plus(C, B, -1) == tuple(times(-t, row) for row in mm(mm(C, G), B)),
                "resolvent law including passive directions")
        f, h = det_class(B, Z), det_class(C, Z)
        require(f*h != 0, "two nonzero input discriminants")
        TwoRoots.rad = (F(1), f, h, f*h)
        r, s = TwoRoots((0, 1, 0, 0)), TwoRoots((0, 0, 1, 0))
        first = step(G, B, Z, r)
        second = step(G, C, Z, s)
        BC = step(G, C, first, s)
        CB = step(G, B, second, r)
        require(BC == CB, "two-column confocal commutation over both signs")
        require(step(G, B, first, -r) == Z, "opposite sign undoes reflection")
        negative(step(G, C, first, -s) != CB, "reversing one transported sign")
        negative(step(G, B, first, r) != Z, "advance confused with cancellation")
        g = inverse(G)
        for i, j in product(range(2), repeat=2):
            require(form(g, BC[i], BC[j]) == form(g, Z[i], Z[j]), "frame Gram")
        # Orientation reversal swaps the two selected roots.
        require(step(G, B, Z[::-1], -r) == first[::-1], "basis determinant rule")
        negative(step(G, B, Z[::-1], r) != first[::-1], "lost determinant sign")
    Z = vec(1, 2, -1), vec(2, -1, 4)
    for k in (-1, 1):
        exercise(diag(k, 1, 1), diag(1, -3, 2), F(1, 11), Z)
    # Lightlike rank-one perturbation, nontrivial Jordan block in G B.
    G = diag(-1, 1, 1)
    l = vec(1, 1, 0)
    B = plus(G, tuple(times(x, l) for x in l))
    Nil = plus(mm(G, B), diag(1, 1, 1), -1)
    require(any(any(row) for row in Nil) and not any(any(row) for row in mm(Nil, Nil)),
            "nondiagonalizable active perturbation")
    exercise(G, B, F(2, 7), Z)
    # Triple isotropic contact, type 3,1.
    G = (vec(0, 0, -2), vec(0, 1, -1), vec(-2, -1, 0))
    B = (vec(0, 0, F(-1, 2)), vec(0, 1, 0), vec(F(-1, 2), 0, 0))
    exercise(G, B, F(3, 7), Z)
    # Corank-one active metric and the full Lorentzian passive shear.
    G = (vec(0, 0, 0, -1), vec(0, 1, 0, 0), vec(0, 0, 1, 0), vec(-1, 0, 0, 0))
    exercise(G, diag(-1, 2, 3), F(1, 13),
             (vec(1, 2, -1, 3), vec(0, -1, 4, -2)), 3)


def passive_and_switch():
    G = (vec(0, 0, 0, -1), vec(0, 1, 0, 0), vec(0, 0, 1, 0), vec(-1, 0, 0, 0))
    P, U, n = vec(1, 2, -4, 3), vec(0, 1, -1, 4), vec(2, 3, 5, 0)
    X, V = (reflect(G, n, v) for v in (P, U))
    require((X[0], V[0]) == (1, 0) and form(G, X, V) == form(G, P, U)
            and form(G, X, X) == form(G, P, P), "flat quotient passive Gram")
    require(X[3] == (dot(X[1:3], X[1:3])-form(G, P, P))/2
            and V[3] == dot(X[1:3], V[1:3])-form(G, P, U), "passive reconstruction")
    negative((X[3], V[3]) != (P[3], U[3]), "null quotient passive coordinates fixed")
    # A homogeneous parabolic graph P(t)=(1,t,t^2) in either metric.
    # Slope w through P(0) reflects to -w. The next point is P(-w).
    for k, w in product((-1, 1), (F(1, 4), F(-2, 9), F(3, 8))):
        G = diag(k, 1, 1)
        l, n0 = vec(0, w, -1), vec(0, 0, -1)
        after = times(-1, reflect(G, n0, l))
        require(after == vec(0, -w, -1), "first slope on ordinary fold")
        t = -w
        n1 = vec(-t*t, 2*t, -1)
        require(dot(after, vec(1, t, t*t)) == 0, "second fold root")
        # Compare slope offsets from the tangent slopes at the two roots.
        require(after[1] - 2*t == w and l[1] == w, "advance has positive transverse jet")
        require(form(G, n1, n1) == 1+4*w*w+k*w**4, "chart normal at second root")
        negative(after[1] == -l[1] != l[1], "omitting second near root")
    # Optical incidence with b=1. Choose s_i so s_i/(lambda-s_i)=1/i^2,
    # and v_i=i*y_i for a rational unit y. The last direction is passive.
    for y in (vec(1), vec(F(3, 5), F(4, 5)), times(F(1, 5), vec(1, 2, 2, 4))):
        rank = len(y)
        lam = F(10)
        eigenvalues = tuple(lam/(1+i*i) for i in range(1, rank+1)) + (F(0),)
        S = diag(*eigenvalues)
        v = tuple(i*z for i, z in enumerate(y, 1)) + (F(2, 3),)
        x = tuple(F(1, j+3) for j in range(rank+1))
        alpha = tuple(-s*z/(lam-s) for s, z in zip(eigenvalues, v))
        require(sum(s*z*z/(lam-s) for s, z in zip(eigenvalues, v)) == 1,
                "secular equation at rank %d" % rank)
        require(-dot(alpha, v) == 1 and dot(alpha + (1,), v + (1,)) == 0,
                "incident conormal annihilates the ray")
        require(mv(S, add(alpha, times(-1, v))) == times(lam, alpha),
                "spectral optical equation")
        inv_alpha = tuple(z/s for z, s in zip(alpha, eigenvalues) if s)
        require(alpha[-1] == 0 and lam*dot(alpha[:-1], inv_alpha) == dot(alpha, alpha)+1,
                "optical quadratic equation on the image")
        require(add(alpha[:-1], times(-lam, inv_alpha)) == v[:-1],
                "recover the active incident direction")
        require(lam*sum(s*z*z/(lam-s)**2 for s, z in zip(eigenvalues, v))
                == dot(alpha, alpha)+1, "scaled negative secular derivative")
        require(dot(alpha, mv(S, x)) - dot(v, mv(S, x)) == lam*dot(alpha, x),
                "unfolded moving normal")
        negative(mv(S, add(alpha, v)) != times(lam, alpha), "wrong normal displacement")
        # Simultaneous scaling preserves the linear equation but loses incidence.
        doubled, ray = times(2, alpha), times(2, v)
        negative(mv(S, add(doubled, times(-1, ray))) == times(lam, doubled)
                 and -dot(doubled, ray) != 1, "linear optical equation alone")
    # Different homogeneous marks on the same line give a nonzero wedge.
    for k in (-1, 1):
        g = diag(k, 1, 1, 1)
        p, v, n, z = diag(1, 1, 1, 1)
        a, b = vec(1, 2), vec(-3, 5)
        h, j = add(n, z), add(times(3, n), times(2, z))
        def ham(coef, normal):
            return (times(coef[1], normal), times(-coef[0], normal))
        A, B = ham(a, h), ham(b, j)
        require(form(g, A[0], B[1])-form(g, A[1], B[0]) ==
                (a[0]*b[1]-a[1]*b[0])*form(g, h, j), "two-fold conormal pairing")
        # Characteristic fixes the marked point.
        require(add(times(a[0], A[0]), times(a[1], A[1])) == vec(0, 0, 0, 0),
                "marked point velocity")
    # Null output center, g(p,u)=1. A horizontal characteristic velocity
    # is perpendicular to the center, its cone tangent and the companion.
    g = diag(-1, 1, 1, 1)
    p, u = vec(1, 1, 0, 0), vec(F(-1, 2), F(1, 2), 0, 0)
    a, h = vec(0, 0, 1, 0), vec(0, 0, 0, 1)
    require(form(g, p, p) == form(g, u, u) == 0 and form(g, p, u) == 1,
            "null center without a unit normalization")
    for t in (F(0), F(2, 3), F(-5)):
        z = add(u, times(t, h), times(-t*t/2, p))
        dz = add(h, times(-t, p))
        require(form(g, z, z) == 0 and form(g, z, p) == 1 and
                all(form(g, dz, j) == 0 for j in (p, z, a)), "null center ruling")


class Poly:
    """Tiny exact multivariate polynomial ring. Monomials are variable tuples."""
    def __init__(self, arg=0):
        if isinstance(arg, Poly):
            self.a = arg.a
        elif isinstance(arg, dict):
            self.a = {e: x for e, x in arg.items() if x}
        elif isinstance(arg, str):
            self.a = {(arg,): 1}
        else:
            self.a = {(): arg} if arg else {}

    def __eq__(self, other):
        return self.a == Poly(other).a

    def __add__(self, other):
        a = dict(self.a)
        for m, c in Poly(other).a.items():
            a[m] = a.get(m, 0) + c
        return Poly(a)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -x for m, x in self.a.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        b = Poly(other)
        for a1, x in self.a.items():
            for a2, y in b.a.items():
                m = tuple(sorted(a1+a2))
                out[m] = out.get(m, 0) + x*y
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ArithmeticError("negative polynomial power")
        r = Poly(1)
        for _ in range(n):
            r *= self
        return r

    def diff(self, var):
        out = {}
        for m, c in self.a.items():
            if var in m:
                i = m.index(var)
                out[m[:i]+m[i+1:]] = m.count(var)*c
        return Poly(out)

    def sub(self, var, value):
        return sum((Poly({tuple(y for y in m if y != var): c})*Poly(value)**m.count(var)
                    for m, c in self.a.items()), Poly())

    def mod_circle(self):
        # Reduce modulo c^2 + s^2 - 1, monic in c.
        out = Poly()
        for m, v in self.a.items():
            j = m.count("c")
            term = Poly({tuple(y for y in m if y != "c"): v})
            out += term * Poly("c")**(j % 2) * (1-Poly("s")**2)**(j//2)
        return out


def symbols(s):
    return tuple(map(Poly, s.split()))


def deriv(**fields):
    def D(p):
        return sum((Poly(p).diff(name)*x for name, x in fields.items()), Poly())
    return D


def direction_equations():
    """Symbolic curvature K, including the flat projected case."""
    k, w, h, K, c, s, z = symbols("k w h K c s z")
    kt, kn, wt, wn, ht, hn = symbols("kt kn wt wn ht hn")
    D = deriv(k=c*kt+s*kn, w=c*wt+s*wn, h=c*ht+s*hn,
              c=s*(c*k+s*w), s=-c*(c*k+s*w))
    def propagation(u, v):
        return v*D(u)-u*D(v)-u*u-K*v*v
    one = propagation(k+h*c*s, s)
    rhs = ((kt+k*w-2*k*h)*c*s+s*s*(kn-k*k-K+(ht-h*h)*c*c+
                                    (hn+h*k)*s*c+h*w*s*s))
    require((one-rhs).mod_circle() == 0, "curved one-sheet propagation")
    two = propagation(k*c-w*s, s*c)
    rhs = ((kt+3*k*w)*c**3*s-(wn-3*k*w)*s**3*c+
           (kn-wt-k*k-w*w-K)*s*s*c*c)
    require((two-rhs).mod_circle() == 0, "curved two-sheet propagation")
    negative((two-rhs+2*K*s*s*c*c).mod_circle() != 0, "curvature sign in propagation")

    def comm(T, N, x):
        return T(N(x))-N(T(x))+k*T(x)+w*N(x)
    T = deriv(k=k*(2*h-w), w=-w*(h+w), h=h*(h+w))
    N = deriv(k=k*k+K-h*w, w=wn, h=-h*k)
    require(comm(T, N, h) == h*(k*w-wn), "commutator on h")
    C = -2*((h-w)*(K-h*w)-3*h*k*k)
    require(comm(T, N, k).sub("wn", k*w) == C, "commutator on k")
    require((N(C)-k*C).sub("wn", k*w) == 16*k*h*(K-h*w),
            "one-sheet obstruction")
    # With h=0 use Nscaled=k*N to avoid division by k.
    T = deriv(k=-k*w, w=-w*w)
    Nscaled = deriv(k=k*(k*k+K), w=(k*k-2*K)*w)
    def comm_scaled(x):
        return T(Nscaled(x))+w*Nscaled(x)-Nscaled(T(x))+k*k*T(x)+w*Nscaled(x)
    require(comm_scaled(k) == 0 and comm_scaled(w) == -6*K*w*w,
            "curved spiral obstruction with denominator cleared")
    for K0 in (-1, 1):
        negative(comm_scaled(w).sub("K", K0) != 0, "flat spiral transplanted to curved plane")
    require(comm_scaled(w).sub("K", 0) == 0, "flat case really needs another argument")
    T = deriv(k=-3*k*w, w=z, z=-2*w*(2*K+2*k*k+2*w*w+3*z))
    N = deriv(k=k*k+w*w+K+z, w=3*k*w)
    require(comm(T, N, k) == 0, "two-sheet derivative of z")
    p, q = K+k*k-3*w*w-3*z, 3*w*(2*K+k*k+2*w*w+2*z)
    require(T(p) == 2*q, "symmetric square ODE")
    # On k^(-1/3) times a vector in the (P,P',n) moving frame.
    def frame(a):
        A, B, C = a
        return (T(A)+w*A-K*B, T(B)+w*B+A-k*C, T(C)+w*C+k*B)
    X = (Poly(1), Poly(), Poly())
    require(add(frame(frame(frame(X))), times(p, frame(X)), times(q, X)) == (0, 0, 0),
            "projective conic lift")
    negative(T(p) != -2*q, "wrong third-order projective sign")
    # a=cot(gamma), y=tan(v) for the logarithmic-spiral test.
    a, y = symbols("a y")
    f, g = (a-y)-a*(1+a*y), -(a+y)+a*(1-a*y)
    require(f == g == -(1+a*a)*y, "two logarithmic offsets")
    numerator, denominator = -2*a*y, 1-a*y
    require(numerator.diff("y")*denominator-numerator*denominator.diff("y") == -2*a,
            "switched ratio is nonconstant for nonzero pitch")
    require(numerator.sub("a", 0) == 0, "circle control at zero pitch")


def polynomial_remainder(p, q):
    p = list(p)
    while len(p) >= len(q):
        coeff = F(p[-1], q[-1])
        offset = len(p)-len(q)
        for i in range(len(q)):
            p[offset+i] -= coeff*q[i]
        while p and not p[-1]:
            p.pop()
    return tuple(p)


def coprime(p, q):
    while q:
        p, q = q, polynomial_remainder(p, q)
    return len(p) == 1


def sign_tests():
    a, b, t, p, q, U, V = symbols("a b t p q U V")
    require(4*a**3-27*(t**3-a*t)**2 == (3*t*t-a)**2*(4*a-3*t*t),
            "local reflected discriminant")
    # Columns of multiplication by U*t^2+V*a on 1,t,t^2. Reduce each
    # successive product with t using t^3 = a*t+b.
    def times_t(column):
        c0, c1, c2 = column
        return b*c2, c0+a*c2, c1
    first = (V*a, Poly(), U)
    second = times_t(first)
    det = det3(tr((first, second, times_t(second))))
    product3 = U**3*b*b + V*(U+V)**2*a**3
    require(det == product3, "cubic norm")
    wrong = U**3*b*b+V*(U-V)**2*a**3
    negative(wrong != det, "wrong resultant sign")
    # Leading ratios for the four normal-denominator cases.
    bval = t**3-a*t
    slopes = [(6*t*t-a, Poly(1)), (3*a*t*t, 2*a-3*t*t),
              (9*t**4, a), (t*t*(t*t-a)-4*t**4, t*t-a)]
    quotients = [(Poly(1), Poly(1)), (a, 3*t*t), (a+3*t*t, 6*t*t),
                 (2*t**3-bval, 4*t**3)]
    linear = [[(21, -4)], [(3, 2), (-3, 2)], [(12, -1), (0, 1)],
              [(15, 1), (1, -1)]]
    # Expected homogeneous norm factors, written as A*a^3+B*b^2.
    expected = [[(-1156, 9261)], [(50, 27), (2, -27)],
                [(-121, 1728), (1, 0)], [(256, 3375), (0, 1)]]
    # Four ordered-pair sign tests. Coefficients in descending powers of p, with q=1.
    quadratics = [[(17,-4,-4),(-4,-4,17)],
                  [(2,2,5),(5,2,2),(1,-2,-2),(2,2,-1)],
                  [(1,1,-11),(11,-1,-1)], [(1,1,16),(16,1,1)]]
    # Reflected residual products times denominators.
    a0 = p*p+p*q+q*q
    for i, ((num, den), (u, v)) in enumerate(zip(slopes, quotients)):
        require((a*v-6*t*t*u)*den == (v-2*u)*num, "active flex slope row %d" % i)
        if i:
            negative(num != (6*t*t-a)*den, "regular reflection used at an isotropic flex")
        res = 4*num-3*t*t*den
        residual_linear = (linear[i][0][0]*t*t+linear[i][0][1]*a)
        require(res == (1, 3*t*t, 3*t*t, -t*t)[i]*residual_linear,
                "residual numerator row %d" % i)
        if i:
            l, h = linear[i][1]
            require(den == l*t*t+h*a, "residual denominator")
        for (j, h), (f, g) in zip(linear[i], expected[i]):
            require(product3.sub("U", j).sub("V", h) == f*a**3+g*b**2,
                    "primitive norm factors row %d" % i)
        require(any(f*g for f, g in expected[i]), "nonzero cusp binomial in cubic norm")
        if len(expected[i]) > 1:
            (f, g), (j, h) = expected[i]
            require(f*h != g*j, "independent odd factors")
        pair = (res*den).sub("a", a0)
        pair = pair.sub("t", p)*pair.sub("t", q)
        # Compare exact cleared products, with all removed squares included.
        scale = [Poly(1), -9*p*p*q*q, -9*p*p*q*q*a0*a0, p**3*q**3*(p+q)**2][i]
        for j, (f, g, h) in enumerate(quadratics[i]):
            scale *= f*p*p+g*p*q+h*q*q
            require(f*h != 0 and g*g != 4*f*h, "two distinct nonzero roots")
            for prev in quadratics[i][:j]:
                require(coprime((h, g, f), prev[::-1]), "quartic sign factors disjoint")
        require(pair == scale, "quartic ordered pair row %d" % i)
    # A quartic residual discriminant and the order-four tangent factor.
    require((b*t+2)**2-4*t**4 == -(2*t*t-b*t-2)*(2*t*t+b*t+2),
            "triple-point tangent residual")
    require((t-1)**2*(t*t+2*t+3) == t**4-1-4*(t-1), "order-four multiplier")
    negative(coprime((1, 3, 4), (1, 3, 4)) is False,
             "shared factor counted twice as odd")


def signed_contacts():
    # Local data for a cubic cone independent of x3 and the latitude x3=3/5.
    # Evaluate the gradient and restricted Hessian at two homogeneous lifts
    # on a common flat. The tests below use only these contact data.
    G = diag(1, 1, 1, 1)
    axes = ("x0", "x1", "x2", "x3")
    x0, x1, x2, _ = map(Poly, axes)
    cubic = x0**3+x0*x1**2-x2**3
    def at(poly, point):
        for var, value in zip(axes, point):
            poly = poly.sub(var, value)
        return poly.a.get((), F(0))
    def gradient(point):
        return tuple(at(cubic.diff(var), point) for var in axes)
    Q = vec(F(4,5), 0, 0, F(3,5))
    N = times(F(5, 4), add(G[3], times(-Q[3], Q)))
    a = F(-3, 4)
    D = add(N, times(-a, Q))
    require(dot(N, Q) == 0 and dot(N, N) == 1 and D == vec(0, 0, 0, F(5,4)),
            "latitude normal and vertex component")
    for j in (-4, -2, 0, 1, 2, 5):
        P = vec(1, 0, 1, j)
        n = gradient(P)
        b = dot(P, N)
        P1 = add(P, times(-2*b, D))
        require(P1 == add(reflect(G, N, P), times(2*a*b, Q)),
                "orientation-one triangular change")
        require(P1[:3] == P[:3] and at(cubic, P1) == at(cubic, P) == 0
                and gradient(P1) == n == vec(3, 0, -3, 0), "same active point and conormal")
        # Compute signs without square roots using unnormalized projections.
        def U(p):
            return add(times(dot(p, p), Q), times(-dot(p, Q), p))
        require(dot(n, U(P))*dot(n, U(P1)) > 0, "sign preserved in flat interchange")
        negative(dot(n, U(P))*dot(n, reflect(G, n, U(P))) < 0,
                 "identical-point cancellation cannot have equal signs")
        for y in (P, P1):
            T = tuple(tuple(at(cubic.diff(r).diff(s), y) for s in axes) for r in axes)
            tangent = (y, G[1], G[3])
            require(mv(tangent, n) == vec(0, 0, 0)
                    and mm(mm(tangent, T), tr(tangent)) == diag(0, 2, 0),
                    "restricted Hessian on radial, angular and vertex directions")
        N1 = reflect(G, n, N)
        require(all(reflect(G, n, reflect(G, N, x)) == reflect(G, N1, reflect(G, n, x))
                    for x in G), "symmetry interchange on all columns")
    # One antipodal pair on F(X)=X_last-eps*X_0^3 on the sphere.
    x, y = F(40,41), F(9,41)
    eps = y/x**3
    P, U = (x, F(0), y), (-y, F(0), x)
    grad = (-3*eps*x*x, F(0), F(1))
    require(dot(P, P) == dot(U, U) == 1 and dot(P, U) == 0 and dot(grad, U) > 0,
            "transverse meridian on odd spherical graph")
    normal = add(grad, times(-dot(grad, P), P))
    require(reflect(diag(1, 1, 1), normal, times(-1, U)) == U, "antipodal reflection")
    # Along the middle coordinate the ambient Hessian vanishes. The
    # spherical Hessian on that unit direction is -grad(F) dot P.
    negative((-dot(grad, P))*(-dot(grad, times(-1, P))) < 0,
             "same curvature sign at both antipodes")


def conic_advances():
    p, q, h, z, a, b, u, v = symbols("p q h z a b u v")
    D = (p-q)**2
    bform = u*u-4*v
    # Direct dual reflection on the four rational normal forms. Entries
    # of G are dual with respect to line coordinates (v,-u,1).
    G4 = ((0, 0, -2), (0, 1, 0), (-2, 0, h))
    G31 = ((0, 0, -2), (0, 1, -h*F(1, 2)), (-2, -h*F(1, 2), 0))
    G22 = ((0, 0, 1), (0, 0, 0), (1, 0, 0))
    G211 = diag(0, 1, 1)
    l, n = (p*q, -p-q, 1), (q*q, -2*q, 1)
    def dual(G, num, den):
        out = add(times(form(G, n, n), l), times(-2*form(G, l, n), n))
        target = (q*num, -q*den-num, den)
        require(all(out[i]*target[2] == target[i]*out[2] for i in (0, 1)),
                "dual reflection recurrence")
        require(out[2] != 0, "nonzero polynomial denominator")
    dual(G4, 2*q-p, 1)
    dual(G31, (2*q-p)*(p+q)+D, p+q)
    # Adding the diagonal discriminant to a pencil does not alter the reflection.
    dual(G22, q*q, p)
    dual(G211, 2*(1+2*p*p+2*q*q)*q-p*(1+4*p*q), 1+4*p*q)
    # A specific diagonal metric whose restriction has four simple roots.
    G = diag(1, 2, -3)
    reflected = add(times(form(G, n, n), l), times(-2*form(G, l, n), n))
    require(form(G, l, l)*(reflected[1]**2-4*reflected[0]*reflected[2])
            == form(G, reflected, reflected)*D, "generic pencil preserved")
    require(form(G, n, n) == q**4+8*q*q-3, "four simple roots")
    # 3,1: parabolic coordinate and inverse translations, all integers j.
    j = Poly("j")
    e0 = h*(z+j)*(z+j-1)*F(1, 2)
    e1 = e0.sub("j", j+1)
    e2 = e0.sub("j", j+2)
    require(e2-2*e1+e0 == h and (e1-e0)**2 == h*(e0+e1),
            "type 3,1 normalized translation")
    require(e0-e0.sub("j", 1-j) == (2*j-1)*h*z, "exchange of opposite entries")
    # Counterexample to an unrestricted power norm across a horocycle.
    for m in (1, 2, 5, -7):
        u1, u2 = p+q+2*m*(q-p), p+q-2*m*(q-p)
        require(u1*u2 == (p+q)**2-4*m*m*D, "horocycle power norm counterexample")
        require(1-4*m*m != 0 and 16*m*m != 0, "rank three norm conic")
        negative(u1*u2 != (p+q)**2, "zero norm incorrectly imported from Euclidean law")
    # Test the change to x,y by polynomial substitution in u,v.
    for c, e, h0 in ((F(2), F(4), F(3)), (F(-3), F(5), F(2, 5)),
                     (F(1, 2), F(2, 3), F(-2))):
        u0 = h0*(c*c-e*e)/4
        phi = (u-u0)**2+h0*c*c*u
        d = h0*c*e/2
        x = (u+h0*(c*c+e*e)/4)*(1/d)
        y = x*x-(bform+h0*u)*(1/(d*d))
        require(phi == (u+u0)**2+h0*e*e*u == d*d*(x*x-1),
                "exceptional confocal pair")
        for t, sign in ((c, 1), (e, -1)):
            alpha = 1-1/(t*t)
            require(t*t*d*d*(y-alpha*x*x-1+alpha) ==
                    (u-sign*u0)**2-t*t*bform, "common pencil equation")
        negative(phi != (u-u0)**2+h0*e*e*u, "losing the relative offset")
    # Explicit nonzero norm with two *confocal* real hyperbolic factors.
    G = (vec(0, 0, -2), vec(0, 1, F(-1, 2)), vec(-2, F(-1, 2), 0))
    def dual_conic(offset, scale):
        return (vec(0, 0, 2*scale**2), vec(0, 1-scale**2, offset),
                vec(2*scale**2, offset, offset**2))
    C, E = dual_conic(-3, 2), dual_conic(3, 4)
    require(E == plus(C, G, -12), "two distinct exceptional confocal conics")
    for r, c, value in ((-3, 2, F(-1321, 48)), (3, 4, F(-1309, 240))):
        x = F(7)
        Y = (4*c*c*x*x+r*r-4*r*x)/(4*(c*c-1))
        P = vec(1, x, Y)
        require(form(inverse(dual_conic(r, c)), P, P) == 0 and
                form(inverse(G), P, P) == value < 0, "real hyperbolic conic")
    k = Poly("k")
    shift_u = lambda j: k*(z+j)**2
    shift_d = lambda j: k*k*(z+j)**2
    fi = lambda j: (shift_u(j)+3-k)*((shift_u(j)-3-3*k)**2-4*shift_d(j))
    C0 = (shift_u(0)+3)**2-4*shift_d(0)
    D0 = (shift_u(0)-3)**2-16*shift_d(0)
    require(fi(1)*fi(-1) == C0*D0*(shift_u(0)-3-4*k)**2,
            "exact double-confocal norm identity")
    negative(fi(1)*fi(-1) != C0*(shift_u(0)-3-4*k)**2, "lost second conic")
    # Substitute one of the two multiplier choices into the chord equation.
    for rho, zz in product((F(2), F(-3, 2), F(5, 4)), (F(1, 4), F(-2, 3), F(9, 2))):
        alpha_over_gamma = (rho+1/rho+2)/4
        x, xp = (zz+1/zz)/2, (zz*rho+1/(zz*rho))/2
        require((x+xp)**2 == 4*alpha_over_gamma*(x*xp+1-alpha_over_gamma),
                "two-conic multiplier")
    # At this rational level the two independent square classes give a
    # biquadratic field. Changing either root inverts its own multiplier.
    gamma, c, e = F(6), F(2), F(3)
    f, h0 = c*c-gamma, e*e-gamma
    require((f, h0) == (-2, 3), "chosen multiplier radicands")
    for radicand in (f, h0, f*h0):
        require(not rational_square(radicand), "nonsquare class %s" % radicand)
    negative(rational_square(F(4)) and rational_square(F(9, 4)),
             "accepting a square radicand")
    negative(not rational_square(F(2)) and not rational_square(F(8))
             and rational_square(F(2)*F(8)), "dependent nonsquare radicands")
    TwoRoots.rad = (F(1), f, h0, f*h0)
    for t, R, idx in ((c, TwoRoots((0,1,0,0)), 1), (e, TwoRoots((0,0,1,0)), 2)):
        rho = (t+R)*(t+R)/gamma
        require(rho*rho.flip(idx) == 1 and rho+rho.flip(idx) == 4*t*t/gamma-2
                and rho.flip(3-idx) == rho,
                "signed multiplier inverse")
    # Assume the four valuation sign pairs over gamma=0 proved in the
    # manuscript. Test their linear combinations for bounded exponents.
    for i, j0 in product(range(-10, 11), repeat=2):
        poles = {i*x+j0*y for x, y in product((-1, 1), repeat=2)}
        require((poles == {0}) == (i == j0 == 0), "combining prescribed order signs")
    # Trace discriminant for A+B*sqrt(d0).
    A, B, d0 = symbols("A B d0")
    nu = A*A-B*B*d0
    require(4*A*A-4*nu == 4*B*B*d0, "trace norm 4 B^2 d_B")
    # Sample finite supports over F_2, with symmetric difference for addition.
    for m in range(1, 13):
        for eps in (0, 1):
            test = {j for j in range(-41, 45) if (7*j + 11) % 13 < 6}
            left = test ^ {i-2*m for i in test}
            right = {-2*m} ^ ({-m} if eps else set())
            residue_sum = lambda A: sum(i % (2*m) == 0 for i in A) % 2
            require(residue_sum(left) == 0 and residue_sum(right) == 1,
                    "one-conic trace parity")
        # In two variables, specialize X=1 by taking the parity at each Y power.
        for l0 in (1, -3, 11):
            test = {(j, i) for j in range(-4, 4) for i in range(0, 7) if (j+2*i) % 3}
            out = {(m, -l0), (-m, l0)}
            for x0, y0 in product((m, -m), (l0, -l0)):
                out ^= {(x+x0, y+y0) for x, y in test}
            exponents = set()
            for x, y in out:
                exponents ^= {y}
            require(exponents == {l0, -l0}, "evaluation at X=1")
            negative(exponents != set() and exponents != {0}, "false terminal norm support")


def ordered_quadrics():
    # Symbolic tangent shear of the ordered cover including arbitrary powers.
    j = Poly("j")
    T = ((0, 1), (-1, 2))
    power = ((1-j, j), (-j, 1+j))
    require(mm(T, power) == ((-j, j+1), (-j-1, j+2)), "unipotent power identity")
    negative(power != diag(1, 1),
             "finite order shear")
    rng = Random(814)
    B = lambda x, y: dot(x[:-1], y[:-1])-x[-1]*y[-1]
    def rnd(d):
        return tuple(F(rng.randrange(-3, 4)) for _ in range(d))
    def cone(d):
        x = rnd(d-2)
        return times(2, x)+(1-dot(x, x), 1+dot(x, x))
    seen = set()
    for size in (4, 5, 7, 10):
        for it in range(32):
            H, J = (rnd(size) if i == 0 else cone(size) for i in (it%2, (it//2)%2))
            lam = F(rng.randrange(-3, 4))
            a, c = B(H, H)/2, B(J, J)/2
            h = lambda x: B(x, H)
            r = lambda x: B(x, J)
            K = lambda x: add(times(lam, x), times(h(x)/2, J), times(r(x)/2, H))
            U = lambda x, p: h(x)*h(p)/B(x, p)-a
            V = lambda x, p: r(x)*r(p)/B(x, p)-c
            x, p = cone(size), cone(size)
            series = []
            for _ in range(4):
                kp = K(p)
                D, E, L, N = B(p, kp), B(kp, kp), B(x, p), B(x, kp)
                if not D*L:
                    break
                y = add(x, times(-2*L/D, kp), times(2*E*L/D**2-2*N/D, p))
                require(D == h(p)*r(p) and B(y, y) == 0 and B(p, y) == -L,
                        "homogeneous next contact")
                back = add(y, times(2*L/D, kp), times(-2*E*L/D**2-2*B(y, kp)/D, p))
                require(back == x, "fixed mark other-root involution")
                u, v, R = U(x, p), V(x, p), h(p)/r(p)
                up, vp = U(p, y), V(p, y)
                require(up == R*R*v and vp == u/(R*R), "indefinite two-factor recurrence")
                require((up+a)*r(y) == (vp+c)*R*h(y), "projective ratio evolution")
                w = u*v
                series.append(u)
                if len(series) >= 3:
                    require(series[-3]*u*(w+c*series[-2])**2 == w*w*(series[-2]+a)**2,
                            "scalar quadratic recurrence")
                    seen.add((a == 0, c == 0))
                x, p = p, y
    require(len(seen) == 4, "all null/non-null factor cases reached")
    for a, c, w, u0 in product((F(2), F(-3)), (F(1), F(-2)), (F(7), F(11)), (F(4), F(6))):
        val = u0
        for j in range(1, 11):
            val = a*a/((w/c)**2/val)
            require(val == (a*c/w)**(2*j)*u0 and val != u0,
                    "four-step leading recurrence at infinity")


def convex_control():
    # The first variation of the product, evaluated on a returned plane.
    # Use an exact rational orthonormal frame in the spherical octant.
    I = diag(1, 1, 1)
    P = vec(F(3,5), F(4,5), 0)
    V = vec(F(-4,13), F(3,13), F(12,13))
    require(dot(P, V) == 0 and dot(V, V) == dot(P, P) == 1, "orthant frame")
    # Compute each impact with unnormalized rational p,u; its unit divisor
    # has square D. The products below are rational, so no radicals are used.
    W = I
    lines = []
    for idx in (0, 1, 2):
        alpha, beta = P[idx], V[idx]
        if alpha:
            c, s = -beta, alpha
        else:
            c, s = -F(1), F(0)
        D = c*c+s*s
        p = mv(W, add(times(c, P), times(s, V)))
        v = mv(W, add(times(-s, P), times(c, V)))
        n = times(-1, I[idx])
        require(dot(n, p) == 0 and dot(n, v) > 0 and dot(p, p) == D,
                "orthant impact in positive order")
        lines.append((p, v, n, D))
        W = tr(tuple(reflect(I, n, a) for a in tr(W)))
    require(W == diag(-1, -1, -1), "orthant ambient product")
    for i, (p, v, n, D) in enumerate(lines):
        # infinitesimal perturbation n -> n - t p, insert exactly one dR.
        dW = I
        for j, (_, _, normal, _) in enumerate(lines):
            if i == j:
                dW = tr(tuple(add(times(2*dot(p, a), n), times(2*dot(n, a), p))
                              for a in tr(dW)))
            else:
                dW = tr(tuple(reflect(I, normal, a) for a in tr(dW)))
        linear = form(mm(dW, tr(W)), P, V)
        require(linear == 2*dot(v, n)*dot(p, p)/D > 0, "same sign for all skew terms")
        negative(linear != -2*dot(v, n), "using the incoming velocity after impact")
    # Exact slope defect bound for convex monomial germs of growing order.
    for j, r in product((4, 6, 8, 16, 32), range(2,18)):
        x = F(1, r)
        a = j*x**(j-1)
        M = j*(j-1)*x**(j-2)
        b = x*a-x**j
        require(0 < b <= x*a and 2*M*b >= a*a, "support defect dominates normal square")
        require(1+a*a+b*b < 4 and a*a+b*b <= 2*a*a, "normalization estimate")
    # Differentiation of psi(t)=t*exp(-1/t) has psi''=exp(-1/t)/t^3.
    # Check the exact coefficients after clearing t powers.
    t = Poly("t")
    # t^2 d/dt (exp(-1/t)*f) divided by exp(-1/t).
    scaled_derivative = lambda f: t*t*f.diff("t")+f
    d1 = scaled_derivative(t)
    require(d1 == t*(t+1), "flat cutoff first derivative")
    require(scaled_derivative(d1)-2*t*d1 == t, "flat cutoff strict convexity")


def ball_orbits():
    # Rational half-parameters and central cosines for q=3,4,6.
    # A regular q-gon uses C_ell=1-k(1-cos(2pi/q))*S_r^2.
    for k, h, cosine in product((-1, 1), (F(1,11), F(1,9)), (F(-1,2), F(0), F(1,2))):
        g = diag(k, 1, 1)
        radial = flight(k, h)
        c, s = radial[0][0], radial[1][0]
        # Project the neighbor and the unnormalized edge velocities onto
        # the radial plane. The angular velocity is unchanged by reflection.
        P, normal = vec(c, s, 0), vec(-k*s, c, 0)
        C = 1-k*(1-cosine)*s*s
        neighbour = vec(c, s*cosine, 0)
        outgoing = add(neighbour, times(-C, P))
        incoming = times(-1, outgoing)
        require(form(g, P, neighbour) == k*C and form(g, normal, normal) == 1,
                "ambient edge cosine")
        require(reflect(g, mv(g, normal), incoming) == outgoing and
                form(g, normal, incoming) > 0, "radial reflection")
        require(form(g, outgoing, outgoing)+s*s*(1-cosine*cosine) == k*(1-C*C),
                "edge speed normalization")
        require((k < 0 and C > 1) or (k > 0 and F(1,2) < C < 1), "short regular edge")
        negative(form(g, normal, incoming) != 0, "edge is not grazing")


def length(v):
    return sqrt(sum(abs(a)**2 for a in v))


def distance(v, w):
    return length(add(v, times(-1, w)))


def unit_vector(v):
    return times(1 / length(v), v)


def segment(k, p, q):
    """Short spherical arc or hyperbolic segment, with both unit tangents."""
    c = p[0]*q[0] + k*dot(p[1:], q[1:])
    ell = acosh(c) if k < 0 else acos(max(-1., min(c, 1.)))
    s = sinh(ell) if k < 0 else sin(ell)
    u = times(1/s, add(q, times(-c, p)))
    v = add(times(-k*s, p), times(c, u))
    return ell, u, v


def polygon_multipliers():
    """Floating-point tests of closed paths and a three-reflection line return."""
    rng = Random(20261215)
    for d in (2, 3, 4, 5):
        q = d+2
        for k in (-1, 1):
            g = diag(k, *([1]*d))
            pts = []
            for _ in range(q):
                x = tuple(0.45*rng.gauss(0, 1) for _ in range(d))
                if k == -1:
                    pts.append((sqrt(1+dot(x, x)),)+x)
                else:
                    pts.append(unit_vector((0.45*rng.gauss(0, 1),)+x))
            edges = [segment(k, pts[j], pts[(j+1) % q]) for j in range(q)]
            total = sum(e[0] for e in edges)
            M = diag(*([1]*(d+1)))
            for j in list(range(1, q))+[0]:
                n = add(edges[j-1][2], times(-1, edges[j][1]))
                require(abs(form(g, pts[j], n)) < 1e-12, "polar at contact")
                require(form(g, n, n) > 0, "positive norm of contact normal")
                M = tr(tuple(reflect(g, mv(g, n), v) for v in tr(M)))
            P, U = pts[0], edges[0][1]
            for sign in (1, -1):
                z = sign if k < 0 else sign*1j
                w = add(P, times(z, U))
                lam = exp(-sign*total) if k < 0 else complex(cos(total), sign*sin(total))
                require(distance(mv(M, w), times(lam, w)) < (1e-10 if k < 0 else 1e-12),
                        "null-line multiplier")
            if k > 0:
                continue
            require(M[0][0] > 0, "future sheet preserved")
            shift = 0.37
            P3 = add(times(cosh(shift), P), times(sinh(shift), U))
            U3 = add(times(sinh(shift), P), times(cosh(shift), U))
            a, u1, v1 = segment(-1, P, pts[2])
            b, u2, v2 = segment(-1, pts[2], P3)
            delay = a+b-shift
            require(delay > 0, "strict delay on a returning ray")
            w = add(P, U)
            for incoming, outgoing in ((U, u1), (v1, u2), (v2, U3)):
                n = mv(g, add(incoming, times(-1, outgoing)))
                w = reflect(g, n, w)
            require(distance(w, times(exp(-delay), add(P, U))) < 1e-11,
                    "line return and net length")


def curved_hemispheres():
    """Numerical samples of the two antipodal flights and of orthant folding."""
    rng = Random(77)
    eps = 0.12

    def defining(x):
        return x[-1]+eps*sin(x[0])

    def normal(x):
        h = (eps*cos(x[0]),)+(0.,)*(len(x)-2)+(1.,)
        return unit_vector(add(h, times(-dot(x, h), x)))

    def circle(p, u, t):
        return add(times(cos(t), p), times(sin(t), u))

    for d in (2, 3, 4, 5):
        for _ in range(5):
            x = rng.uniform(-0.4, 0.4)
            y = -eps*sin(x)
            middle = tuple(rng.uniform(-0.25, 0.25) for _ in range(d-2))
            r = 1-x*x-y*y-dot(middle, middle)
            require(r > 0.1, "nondegenerate latitude")
            p = (x, sqrt(r))+middle+(y,)
            n = normal(p)
            v = tuple(rng.gauss(0, 1) for _ in p)
            tang = unit_vector(add(v, times(-dot(p, v), p), times(-dot(n, v), n)))
            u = add(times(0.4, tang), times(sqrt(0.84), n))
            p0, u0 = p, u
            for _ in range(2):
                require(abs(length(p)-1) < 1e-14 and abs(defining(p)) < 1e-14,
                        "point on the odd graph")
                require(min(defining(circle(p, u, .001+j*(pi-.002)/99))
                            for j in range(100)) > 0, "sampled interior of a half-circle")
                p, u = times(-1, p), times(-1, u)
                require(distance(normal(p), n) < 1e-13, "antipodal normal agrees")
                u = add(u, times(-2*dot(u, n), n))
            require(distance(p, p0)+distance(u, u0) < 1e-13, "deformed two-periodic state")
        for _ in range(5):
            p = unit_vector(tuple(rng.uniform(0.2, 1.) for _ in range(d)))+(0.,)
            w = tuple(rng.gauss(0, 1) for _ in range(d))+(abs(rng.gauss(0, 1))+.5,)
            u = unit_vector(add(w, times(-dot(w, p), p)))
            p0, u0, total, faces = p, u, 0., set()
            for _ in range(d+1):
                roots = []
                for j, (x, v) in enumerate(zip(p, u)):
                    t = atan2(x, -v) % pi
                    roots.append((t if t > 1e-9 else pi, j))
                t, face = min(roots)
                total += t
                faces.add(face)
                p, u = circle(p, u, t), add(times(-sin(t), p), times(cos(t), u))
                require(sum(p) > 0.1 and min(p) > -1e-12, "orthant in open hemisphere")
                u = tuple(-v if i == face else v for i, v in enumerate(u))
            require(len(faces) == d+1 and abs(total-pi) < 1e-12, "all orthant faces once")
            require(distance(p, p0)+distance(u, u0) < 1e-12, "orthant return")


def confocal_and_passive():
    # Exact unit positions on diagonal quadrics in H^3 and S^3.
    for k, p, B in ((-1, vec(2, 1, 1, 1), diag(-2, 1, 3, 4)),
                    (1, times(F(1, 2), vec(1, 1, 1, 1)), diag(-6, 1, 2, 3))):
        g = diag(k, 1, 1, 1)
        C = inverse(plus(inverse(B), g, F(1, 8)))
        require(form(g, p, p) == k and p[0] > 0, "unit position with positive x0")
        require(form(B, p, p) == 0, "position on the reflecting quadric")
        n = mv(B, p)
        q = mv(g, n)
        require(form(g, p, q) == 0 and form(g, q, q) > 0, "spacelike tangent normal")
        h = form(C, p, q)
        lhs = add(times(h, mv(C, p)), times(-form(C, p, p), mv(C, q)))
        require(h != 0 and lhs == times(h, n), "exact confocal discriminant identity")

    # Verify the light-cone lift and its full differential as polynomials.
    x, y, z, a, b, c, u, v, w, t, h = symbols("x y z a b c u v w t h")
    D = a*a+b*b
    r = a*x+b*y-c
    dr = a*u+b*v
    X, Y = D*x-2*a*r, D*y-2*b*r
    U, V = D*u-2*a*dr, D*v-2*b*dr
    P = (t+F(1, 2)*(x*x+y*y+z*z), 1, x, y, z)
    dP = (h+x*u+y*v+z*w, 0, u, v, w)
    n = (c, 0, a, b, 0)
    def inner(A, B):
        return -A[0]*B[1]-A[1]*B[0]+dot(A[2:], B[2:])
    def cleared(A):
        return add(times(D*D, A), times(-2*D*inner(A, n), n))
    require(inner(n, n) == D and inner(P, n) == r and inner(dP, n) == dr,
            "null-axis coordinates")
    require(cleared(P) == (D*D*t+F(1, 2)*(X*X+Y*Y+D*D*z*z), D*D, D*X, D*Y, D*D*z),
            "passive position and affine reflection")
    require(cleared(dP) == (D*D*(h+z*w)+X*U+Y*V, 0, D*U, D*V, D*D*w),
            "passive velocity and linear reflection")


def det3(A):
    (a, b, c), (d, e, f), (g, h, i) = A
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def secant_advance(g, B, X, P):
    """Homogeneous next contact with the squared normal denominator cleared."""
    v = mv(g, mv(B, P))
    D, E = form(B, P, v), form(B, v, v)
    L, N = form(B, X, P), form(B, X, v)
    return D, add(times(D**2, X), times(-2*L*D, v), times(2*E*L-2*N*D, P))


def lorentz_conics():
    p, q, a, c, x, y = symbols("p q a c x y")
    g = ((0, -1, 0), (-1, 0, 0), (0, 0, 1))
    I = diag(1, 1, 1)
    half = F(1, 2)
    B = ((0, 1, 0), (1, -1, 0), (0, 0, -1))
    K = plus(mm(g, B), I)
    require(K != diag(0, 0, 0) and mm(K, K) == diag(0, 0, 0), "horocycle Jordan block")

    def mark(t, k):
        return (half*(1-k*t*t), 1, t)

    D, Y = secant_advance(g, B, mark(p, -1), mark(q, -1))
    require(D == 1 and Y[1] != 0 and Y[2] == (2*q-p)*Y[1], "horocycle advance")
    # alpha' = 2-1/alpha. Clear the denominator of 1/(alpha'-1) = 1/(alpha-1)+1.
    require(a*(a-1) == ((2*a-1)-a)*(1+(a-1)), "translated slope parameter")
    h = (a+1)**2
    # Changing the sign of the second dual coordinate changes the
    # cross term. Check the adjugate of both matrices in the same chart.
    dual = ((-h, h, 0), (h, 0, 0), (0, 0, 4*a))
    adj = ((0, -4*a*h, 0), (-4*a*h, -4*a*h, 0), (0, 0, -h*h))
    require(mm(dual, adj) == diag(*([det3(dual)]*3)), "horocycle adjugate")
    Z = (half*(x*x+1), y*y, x*y)
    require(form(adj, Z, Z) == -y*y*h*(4*a*y*y+(a*a+6*a+1)*x*x+4*a),
            "restriction of the positive-cross-term form")
    # The actual chord has second coordinate (pq-1)/2 in this chart.
    chord = (1, half*(p*q-1), -half*(p+q))
    require(dot(chord, mark(p, -1)) == dot(chord, mark(q, -1)) == 0,
            "horocycle chord normalization")
    through = ((-h, -h, 0), (-h, 0, 0), (0, 0, 4*a))
    primal = ((0, 4*a*h, 0), (4*a*h, -4*a*h, 0), (0, 0, -h*h))
    require(mm(through, primal) == diag(*([det3(through)]*3)), "through-origin adjugate")
    require(form(through, chord, chord) == -(q-a*p)*(p-a*q), "both ordered graphs")
    negative(form(dual, chord, chord).sub("q", a*p) != 0, "wrong sign in chord matrix")
    require(form(primal, Z, Z) == y*y*h*(4*a*(1-y*y)-(a-1)**2*x*x),
            "restriction of the through-origin conic")
    witness = vec(half, 1, 0)
    require(form(primal, witness, witness) == 0 and form(g, witness, witness) == -1,
            "timelike point for either sign of the slope")
    # This interval calculation concerns negative slopes only.
    for slope in (F(-1, 10), F(-2), F(-7), F(-9, 2)):
        u = 1/(slope-1)
        require(-1 < u < 0 and 1/(1-1/slope) == u+1, "horocycle interval")
        require(all(not (-1 < u+j < 0) for j in range(-8, 9) if j),
                "at most one negative slope on the translation orbit")

    # A size-two block and a distinct simple eigenvalue.
    B = ((0, 1, 0), (1, -1, 0), (0, 0, c))
    X, P = mark(p, c), mark(q, c)
    D, Y = secant_advance(g, B, X, P)
    chord = (1, -half*(1+c*p*q), half*c*(p+q))
    require(dot(chord, X) == dot(chord, P) == 0, "type [2,1] chord")
    discriminant = 1+2*chord[1]+half**2*c*(p+q)**2
    metric = form(g, chord, chord)
    num = c*(c+1)*(p*p+q*q)+2
    den = c*(c+1)*p*q+1
    require(num*(metric-discriminant*c) == den*(2*metric+2*discriminant*(c+2)),
            "rational pencil invariant")
    require(num-2*den == c*(c+1)*(p-q)**2, "pole cancellation equation")
    require(Y[1] != 0 and den*Y[2] == (num*q-den*p)*Y[1], "type [2,1] advance")
    require(D == den.sub("p", q), "normal denominator at the diagonal")

    # Size-three Jordan block. The unordered line is in shifted coordinates.
    g = ((0, 0, 1), (0, 1, 0), (1, 0, 0))
    B = ((0, 0, 1), (0, 1, 1), (1, 1, 0))
    K = plus(mm(g, B), I, -1)
    require(mm(K, mm(K, K)) == diag(0, 0, 0) and mm(K, K) != diag(0, 0, 0),
            "osculating Jordan block")
    u, v, t, j, mu = symbols("u v t j mu")

    def H(w):
        r = 4*w*w
        return ((r-1, 2-r, r), (2-r, r-4, 0), (r, 0, 0))

    D = mm(g, H(u))
    require(det3(plus(D, I, -t)) == (4*u*u-t)**2*(4*u*u-4-t), "dual characteristic")
    R = plus(D, I, -4*u*u)
    require(R[1][0]*R[2][1]-R[2][0]*R[1][1] == 16*u**4, "dual Jordan minor")
    m = det3((H(u)[0], H(v)[0], g[0]))
    require(m in (4*(u*u-v*v), -4*(u*u-v*v)), "nonconfocal minor")
    E = plus(mm(B, H(u)), I, -4*u*u)
    require(mm(E, plus(E, I, 4)) == diag(0, 0, 0), "split tangent diagonalization")
    r, s = p-q, p+q
    line = (1, half*(s+1), -half*p*q+F(1, 4)*s-F(1, 8))
    require(form(H(u), line, line) == u*u*r*r-s*s, "type [3] dual conic")
    pj = p+j*(q-p)+half*j*(j-1)*mu
    require(pj-pj.sub("j", 1-j) == (2*j-1)*(q-p), "opposite entries")

    def shifted(i):
        return (s*pj.sub("j", i)).sub("mu", 0)+half*i*(i-1)*r*r

    def f2(i):
        a0, b0 = shifted(i), shifted(i+1)
        return 4*(a0-b0)**2-(a0+b0)**2

    fp, fm = f2(2), f2(-2)
    require(fp*fm == -(16*r*r-s*s)*((p-3*q)*(3*p-q)*s)**2,
            "type [3] norm counterexample with denominator cleared")
    require(fp-fm == 16*r*(3*p*p-2*p*q+3*q*q)*s, "anti-invariant trace difference")
    for a0 in (2, 4):
        point = vec(F(-1, 8*(a0*a0-1)), 0, 1)
        require(form(inverse(H(a0)), point, point) == 0 and form(g, point, point) < 0,
                "timelike point on the dualized conic")



def exceptional_forms():
    mu, x, y, v, w, a, b, c, d, l, m = symbols("mu x y v w a b c d l m")
    # Test the linear system for a hypothetical two-dimensional Jordan block.
    B = ((0, 1), (1, 0))
    S = ((mu, 1), (0, mu))
    P, V = (x, y), (v, w)
    equation = ((a*x+b*y)*form(B, P, V)+(c*x+d*y)*form(mm(B, S), P, V)
                +F(1, 2)*(l*v+m*w)*form(B, P, P))
    def coeff(i, j, k):
        return Poly({tuple(z for z in mon if z not in ("x", "y", "v", "w")): value
                     for mon, value in equation.a.items()
                     if (mon.count("x"), mon.count("y"), mon.count(k)) == (i, j, 1)})
    # The two pure powers give a=-mu*c and b=-mu*d. The remaining rows
    # then give d=l=0 and m=-c, leaving one free parameter.
    require(coeff(2, 0, "w") == a+mu*c and coeff(0, 2, "v") == b+mu*d,
            "Jordan pure coefficients")
    require(coeff(0, 2, "w") == d and coeff(1, 1, "v") == a+mu*c+l
            and coeff(1, 1, "w") == b+mu*d+c+m, "Jordan mixed coefficients")
    require(equation.sub("a", -mu*c).sub("b", 0).sub("d", 0).sub("l", 0).sub("m", -c) == 0,
            "solution of the two-dimensional system")
    # Write h=B H for generic diagonal B. Denote H^t B H by delta.
    B = diag(*symbols("b1 b2 b3"))
    H = symbols("h1 h2 h3")
    J = symbols("j1 j2 j3")
    Z = symbols("z1 z2 z3")
    h = mv(B, H)
    delta = dot(h, H)
    X = add(times(delta, Z), times(-dot(h, Z), H))  # delta B^{-1} A Z
    require(dot(X, h) == 0 and dot(mv(B, X), H) == 0, "singular rank-one update")
    require(mu*form(B, X, X)+dot(h, X)*dot(J, X) == mu*delta*form(B, Z, X),
            "singular isotropy identity")
    # Three-dimensional section with a rank-one two-plane.
    t, z = symbols("t z")
    B = ((0, 1, 0), (1, 0, 0), (0, 0, z))
    H, J = (a, 0, b), (c, 0, d)
    def outer(X, Y):
        return tuple(times(r, Y) for r in X)
    K = plus(outer(H, mv(B, J)), outer(J, mv(B, H)))
    K = tuple(times(F(1, 2), row) for row in K)
    I = diag(1, 1, 1)
    require(det3(plus(K, I, mu-t)) == (mu-t)**2*(b*z*d+mu-t),
            "three-dimensional section characteristic polynomial")
    for var in ("b", "d"):
        N = tuple(tuple(Poly(e).sub(var, 0) for e in row) for row in K)
        require(mm(N, mm(N, N)) == diag(0, 0, 0) and mm(N, N) != diag(0, 0, 0),
                "generic length-three nilpotent block after specialization")


def flex_limits():
    # Reflect the two isotropic cases before taking their weighted limits.
    eps, t, a, b, p, q = symbols("eps t a b p q")
    G = ((0, -1, 0), (-1, 0, 0), (0, 0, 1))
    b0 = t**3-a*t
    def leading(f):
        j = min(m.count("eps") for m in f.a)
        return j, Poly({tuple(e for e in m if e != "eps"): v
                        for m, v in f.a.items() if m.count("eps") == j})
    for case in ("off", "on"):
        l = (-eps**2*a, 1, -eps**3*b0)
        n = (-3*eps**2*t*t, 1, 2*eps**3*t**3)
        i, j = 0, 2
        if case == "on":
            l, n = l[::-1], n[::-1]
            i, j = j, i
        image = add(times(form(G, n, n), l), times(-2*form(G, l, n), n))
        base, den = leading(image[1])
        ia, aa = leading(-image[i])
        ib, bb = leading(-image[j])
        require((ia, ib) == (base+2, base+3), "weighted orders of reflected line")
        require(bb == den*t**3-aa*t, "new intercept at the same contact")
        disc = 4*aa**3-27*bb**2*den
        if case == "off":
            require(aa*a == 9*t**4*den, "isotropic tangent, ordinary position")
            require(disc*a**3 == 27*t**6*(3*t*t-a)**2*(12*t*t-a)*den**3,
                    "off-absolute discriminant")
        else:
            require(aa*(a-t*t) == t*t*(a+3*t*t)*den, "isotropic tangent at the absolute")
            require(disc*(t*t-a)**3 == -4*t**6*(3*t*t-a)**2*(a+15*t*t)*den**3,
                    "on-absolute discriminant")
    # Multiplication by A*t^2+B*a in the quotient by t^3-a*t-b.
    def resultant(A, B):
        return det3(((B*a, A*b, 0), (0, (A+B)*a, A*b), (A, 0, (A+B)*a)))
    require(a*resultant(12, -1) == -a*(121*a**3-1728*b*b),
            "first isotropic cubic norm")
    require(resultant(15, 1)*resultant(1, -1) == b*b*(256*a**3+3375*b*b),
            "second isotropic cubic norm")
    h = p*p+p*q+q*q
    require((12*p*p-h)*(12*q*q-h) == -(p*p+p*q-11*q*q)*(11*p*p-p*q-q*q),
            "first ordered product")
    require((15*p*p+h)*(p*p-h)*(15*q*q+h)*(q*q-h) ==
            p*q*(p+q)**2*(p*p+p*q+16*q*q)*(16*p*p+p*q+q*q),
            "second ordered product")
    def discriminant(f):
        return f.diff("p").sub("p", 0)**2-2*f.diff("p").diff("p")*f.sub("p", 0)
    require(discriminant(11*p*p-p*q-q*q) == 45*q*q
            and discriminant(16*p*p+p*q+q*q) == -63*q*q,
            "discriminants of the ordered factors")
    # Sylvester determinant for two quadratics in p.
    A, B, C, D, E, H = 11, -q, -q*q, 1, q, -11*q*q
    require((A*H-C*D)**2-(A*E-B*D)*(B*H-C*E) == 14256*q**4,
            "first ordered resultant")


def balls_and_jet_tests():
    """Numerical triangles, selected local constraints and a finite parity table.

    These samples neither construct nor decide the full jet systems T_j.
    """
    for k in (-1, 1):
        if k == -1:
            r, C, S = 1., cosh, sinh
            phi = atan(sqrt(3)*C(r))
            ell = 2*atanh(tanh(r)*sin(phi))
        else:
            r, C, S = .4, cos, sin
            phi = atan(sqrt(3)*C(r))
            ell = 2*atan(tan(r)*sin(phi))
            require(.1 < 3*ell < pi-.1, "spherical perimeter off resonance")
        require(abs(S(ell/2)-S(r)*sin(pi/3)) < 1e-13, "half-side formula")
        pts = [(C(r), S(r)*cos(t), S(r)*sin(t)) for t in (0., 2*pi/3, 4*pi/3)]
        g = diag(k, 1, 1)
        sides = [segment(k, pts[i], pts[(i+1) % 3]) for i in range(3)]
        for i, (arc, u, v) in enumerate(sides):
            require(abs(arc-ell) < 1e-13, "regular triangle side")
            t = (i+1)*2*pi/3
            n = (-k*S(r), C(r)*cos(t), C(r)*sin(t))
            require(distance(reflect(g, mv(g, n), v), sides[(i+1) % 3][1]) < 1e-13,
                    "specular triangle")
        # A single rational flight and center data at normal incidence.
        P, U, A = diag(1, 1, 1)
        Z = tr((P, U))
        for t in (F(1, 7), F(2, 3)):
            R = flight(k, t)
            c, s = R[0][0], R[1][0]
            Q, V = tr(mm(Z, R))
            n = times(2, V)
            require(c*c+k*s*s == 1 and s > 0 and (k > 0 or c > 1), "positive flight")
            require(Q == add(times(c, P), times(s, U)) and
                    V == add(times(-k*s, P), times(c, U)), "flight recursion")
            require(form(g, Q, Q) == k and form(g, Q, V) == 0 and form(g, V, V) == 1,
                    "position and velocity Gram constraints")
            require(form(g, n, A) == 0 and 2*form(g, n, V) == form(g, n, n) > 0,
                    "one tangent direction and the normal incidence identity")
    # Spherical cap P=(c,s*sqrt(1-|y|^2),s*y), n=2*(-s,c*sqrt(...),c*y)
    # at y=0. Use two independent y-directions in the contact 2-jet.
    c, s = F(4, 5), F(3, 5)
    n = vec(-2*s, 2*c, 0, 0)
    dirs = (vec(1, 0), vec(2, 1))
    def hessian_entry(a, b):
        d2p = vec(0, -s*dot(a, b), 0, 0)
        dp = vec(0, 0, *times(s, b))
        dn = vec(0, 0, *times(2*c, a))
        require(-dot(n, d2p) == dot(dn, dp), "differentiated cap conormal equation")
        return -dot(n, d2p)
    H = tuple(tuple(hessian_entry(a, b) for b in dirs) for a in dirs)
    def sylvester2(A):
        return A[0][0] > 0 and A[0][0]*A[1][1] > A[0][1]*A[1][0]
    require(H == tr(H) and sylvester2(H), "positive cap second form")
    negative(not sylvester2(tuple(times(-1, row) for row in H)),
             "reversed normal with positive determinant")
    negative(not sylvester2(diag(1, 0)), "semidefinite jet treated as definite")
    for d, q in product(range(2, 16), range(1, 42)):
        possible = any((-1)**q == sig**(d+1) and (sig == 1 or q >= d+1)
                       for sig in (-1, 1))
        require(possible == (q % 2 == 0 or (d % 2 == 0 and q >= d+1)),
                "determinant and visit-count test")



def analytic_pairings():
    """Noncrossing partitions of a cyclically ordered contact list."""
    def matchings(a, b):
        if a == b:
            yield ()
        for j in range(a+1, b, 2):
            for inner in matchings(a+1, j):
                for outer in matchings(j+1, b):
                    yield ((a, j),) + inner + outer

    def cycles(n, pairs):
        # Arrive at i, skip the chord to mate[i], take its outgoing arc.
        mate = dict(pairs)
        mate.update((y, x) for x, y in pairs)
        unseen, sizes = set(range(n)), []
        while unseen:
            i, size = min(unseen), 0
            while i in unseen:
                unseen.remove(i)
                size += 1
                i = (mate[i]+1) % n
            sizes.append(size)
        return sorted(sizes)

    for e, catalan in enumerate((1, 2, 5, 14, 42, 132, 429, 1430), 1):
        count, odd = 0, 0
        for pairs in matchings(0, 2*e):
            sizes = cycles(2*e, pairs)
            require(len(sizes) == e+1 and sum(sizes) == 2*e, "disk circuit count")
            count += 1
            if all(j % 2 for j in sizes):
                odd += 1
                require(2*e % 4 == 2, "odd circuit valencies")
        require(count == catalan and bool(odd) == bool(e % 2), "matchings by size")
    negative(len(cycles(4, ((0, 2), (1, 3)))) != 3, "crossing pairing")
    for m in range(1, 52, 2):
        starts = [(j*(m+1)) % (2*m) for j in range(m)]
        require(sorted(starts) == list(range(0, 2*m, 2)), "equatorial step order")
        require(sorted(starts+[(i+m) % (2*m) for i in starts]) == list(range(2*m)),
                "distinct endpoints of the half-turns")
        require(cycles(2*m, [(2*j, 2*j+1) for j in range(m)]) == [1]*m+[m],
                "star of circuits")
    a = Poly("a")
    require((1-a*a)**2+4*a*a == (1+a*a)**2 and
            2*a-a*(1-a*a) == a*(1+a*a), "reflected unit vector and clearance")


def analytic_trajectories():
    """Numerical root search from perturbed states without prescribed hit times."""
    for d, m, perturb in product((2, 3, 5), (1, 3, 5, 7, 11), (0., .001)):
        eps = .4/m

        def height(x):
            return x[-1]-eps*(complex(x[0], x[1])**m).imag

        def normal(x):
            t = eps*m*complex(x[0], x[1])**(m-1)
            grad = (-t.imag, -t.real)+(0.,)*(d-2)+(1.,)
            return unit_vector(add(grad, times(-dot(x, grad), x)))

        def move(x, v, t):
            return add(times(cos(t), x), times(sin(t), v))

        def hit(x, u):
            # Scan from a point known to be just inside the boundary.
            lo = 1.e-6
            require(height(move(x, u, lo)) > 0., "leaving boundary into the table")
            for j in range(1, 2501):
                hi = j*2*pi/2500
                if height(move(x, u, hi)) <= 0.:
                    break
                lo = hi
            require(hi > lo, "sampled exit")
            for _ in range(52):
                mid = (lo+hi)/2
                if height(move(x, u, mid)) > 0.:
                    lo = mid
                else:
                    hi = mid
            t = (lo+hi)/2
            p = unit_vector(move(x, u, t))
            v = add(times(-sin(t), x), times(cos(t), u))
            v = unit_vector(add(v, times(-dot(p, v), p)))
            return p, v, t

        x = (1.,)+(0.,)*d
        v = unit_vector((0., 1.)+(perturb,)*(d-1))
        x0, v0, total = x, v, 0.
        for i in range(2*m):
            n = normal(x)
            require(abs(height(x)) < 1.e-11 and dot(v, n) < -.2,
                    "transverse arrival on analytic boundary")
            x, v, t = hit(x, add(v, times(-2*dot(v, n), n)))
            if i % 2 == 0:
                require(abs(t-pi) < 1.e-10, "first hit at the antipode")
            total += t
            if i+1 < 2*m:
                require(distance(x, x0) > .1, "no shorter period in the sample")
        require(distance(x, x0)+distance(v, v0) < 1.e-9 and
                abs(total-(m+1)*pi) < 1.e-9, "analytic period and total length")


def inertia_and_two_bounces():
    # Enumerate possible increases of both indices under perturbation.
    for m in range(1, 7):
        indices = [(p, n) for p in range(m+1) for n in range(m-p+1)]
        for (p, n), (r, s) in product(indices, repeat=2):
            generic = any(a >= p and b >= n and b >= r and a >= s for a, b in indices)
            require(generic == (p+r <= m and n+s <= m), "opposite inertia extension")
    negative(2+2 > 3, "two majority-positive visits cannot pair in tangent dimension three")
    # At antipodes the two line reflections have a common normal.
    # Differentiate a unit normal (1,t*u)/sqrt(1+t^2|u|^2) at zero.
    for j in range(2, 12):
        t = F(1, j)
        v = ((1-t*t)/(1+t*t), 2*t/(1+t*t), F(0))
        for i, k in product(range(-2, 3), repeat=2):
            u = vec(0, i, k)
            n = vec(1, 0, 0)
            delta = add(times(-2*dot(u, v), n), times(-2*dot(n, v), u))
            require((delta == vec(0, 0, 0)) == (i == k == 0),
                    "non-grazing reflection detects a normal variation")
    # Upper row of F R_2 F with s*A_2=-2c from its upper right block.
    for k in (-1, 1):
        for j in range(2, 17):
            t = F(1, j)
            s, c = 2*t/(1+k*t*t), (1-k*t*t)/(1+k*t*t)
            flight_matrix = ((c, -k*s), (s, c))
            # The displacement-velocity convention places s in the upper right.
            jacobi = tr(flight_matrix)
            kick = ((1, 0), (-2*c/s, 1))
            require(mm(mm(jacobi, kick), jacobi)[0] == (-1, 0), "normal two-bounce block")


def main():
    tests = [
        ("sphere and hyperboloid frames, reflection, phase and level sets", frame_test),
        ("56 folded sector orbits and sampled cutoff margins (numerical)", spherical_examples),
        ("exact two-root actions, Gram matrices and confocal signs", confocal_frames),
        ("passive shear, fold, conormal and null-center tests", passive_and_switch),
        ("curved commutators, projective ODE and flat spiral", direction_equations),
        ("four flex laws and cubic and quartic signs", sign_tests),
        ("signed contacts, symmetry swap and curved antipodal example", signed_contacts),
        ("conic pencils, horocycle norm counterexample and trace parity", conic_advances),
        ("ordered quadrics and indefinite factor recurrence", ordered_quadrics),
        ("convex support defect and product variation", convex_control),
        ("radial edge identities for ball polygons in both curvatures", ball_orbits),
        ("closed polygons and oriented line returns (numerical)", polygon_multipliers),
        ("odd graphs and orthant trajectories (numerical)", curved_hemispheres),
        ("confocal samples and symbolic null-axis lifts", confocal_and_passive),
        ("Lorentzian conics and the osculating norm counterexample", lorentz_conics),
        ("Jordan systems and singular isotropy", exceptional_forms),
        ("weighted limits and discriminants at isotropic flexes", flex_limits),
        ("ball triangles (numerical), local frame and cap tests, parity", balls_and_jet_tests),
        ("noncrossing contact pairings and analytic families", analytic_pairings),
        ("perturbed analytic trajectories by numerical first-hit search", analytic_trajectories),
        ("inertia compatibility and the two-bounce block", inertia_and_two_bounces),
    ]
    for name, fn in tests:
        fn()
        print("PASS " + name)
    print("%d positive checks, %d negative controls" % (checks, controls))
    print("All %d groups passed." % len(tests))


if __name__ == "__main__":
    main()

