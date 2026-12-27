"""Finite exact examples for the paper and auxiliary comparisons. Python 3.8+, standard library only.

The analytic proof is separate. These tests do not run a general ellipsoid
algorithm or exhaustive verification of the composed protocol.
"""

from fractions import Fraction as F
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mv(A, x):
    return [dot(r, x) for r in A]


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def mix(a, A, b, B):
    return [[a * x + b * y for x, y in zip(r, s)] for r, s in zip(A, B)]


def solve(A, b):
    n = len(A)
    M = [list(map(F, r)) + [F(v)] for r, v in zip(A, b)]
    for i in range(n):
        j = next(j for j in range(i, n) if M[j][i])
        M[i], M[j] = M[j], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        for j in range(n):
            if j != i:
                M[j] = [x - M[j][i] * y for x, y in zip(M[j], M[i])]
    assert mv(A, [r[-1] for r in M]) == b
    return [r[-1] for r in M]


def sensitivity(A, H, w):
    n = len(w)
    K = mix(1, eye(n), -1, A)
    M = [r[:] for r in K]
    M[0] = w
    s = solve(M, [1] + [0] * (n - 1))
    assert mv(A, s) == s and min(s) > 0 and dot(w, s) == 1
    rhs = mv(H, s)
    v = solve(M, [0] + rhs[1:])
    assert mv(K, v) == rhs and dot(w, v) == 0
    return s, v


def octagon():
    # x,y in [-1,1], |x|+|y| <= 3/2. Two rational, strictly interior maps.
    a = F(3, 5)
    for b in [-a, a]:
        for u, v in product([-1, 1], repeat=2):
            for x, y in [(u, F(v, 2)), (F(u, 2), v)]:
                X, Y = a * x - b * y, b * x + a * y
                assert max(abs(X), abs(Y)) < 1 and abs(X) + abs(Y) < F(3, 2)
    # det(alpha(I-A+)+beta(I-A-)), A+/- = a(I +/- J)
    alpha, beta = 1, 2
    deriv = 2 * (1 - a) ** 2 * (alpha + beta) + 2 * a * a * (alpha - beta)
    assert deriv == F(6, 25)
    beta = 3
    deriv = 2 * (1 - a) ** 2 * (alpha + beta) + 2 * a * a * (alpha - beta)
    assert deriv == F(-4, 25)
    print("Intrinsic determinant monotonicity fails on the octagon. Partial =", deriv)


def trapezoid():
    count = 0
    for bits in [1, 4, 16, 64, 256]:
        e = F(1, 2**bits)

        def slack(x, y):
            return [x, 1 - x, y, 1 - (1 - e) * x - y]

        vertices = [slack(x, y) for x, y in [(0, 0), (1, 0), (1, e), (0, 1)]]
        w = [F(1), F(1), F(0), F(0)]
        q = slack(F(1, 3), F(1, 4))
        wp = [1 - 2 * e / 3, F(1, 3), F(2, 3), F(2, 3)]
        assert all(dot(wp, x) == 1 for x in vertices)
        R = [[a * b for b in wp] for a in q]
        # projections onto left and right edges
        B = [[0, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 0], [1 - e, 0, 0, 1]]
        C = [[1, 1, 0, 0], [0, 0, 0, 0], [0, 0, e, 0], [e * (1 - e), 0, 0, e]]
        for x in vertices:
            assert mv(B, x) == slack(0, x[2]) and mv(C, x) == slack(1, e * x[2])
        for p in [F(1, 2), F(2, 7), e / 2]:
            for r in [e, e**2]:
                D = mix(1 - r, mix(p, B, 1 - p, C), r, R)
                G = mix((1 - r) * min(p, 1 - p), B, -(1 - r) * min(p, 1 - p), C)
                for f in [F(0), 1 - e]:
                    A = mix(1 - f, D, f, eye(4))
                    H = mix(1 - f, G, 0, G)
                    assert all(
                        a > 0 and abs(h) <= a
                        for row, d in zip(A, H)
                        for a, h in zip(row, d)
                    )
                    s, v = sensitivity(A, H, w)
                    y = r * q[2] / (1 - (1 - r) * (p + (1 - p) * e))
                    assert s == slack((1 - r) * (1 - p) + r * q[0], y)
                    assert v[0] == -(1 - r) * min(p, 1 - p)
                    assert v[2] == y**2 * (1 - r) * min(p, 1 - p) * (1 - e) / (r * q[2])
                    assert max(abs(d / x) for d, x in zip(v, s)) <= 2
                    count += 1
    print("Trapezoid fixed-point and derivative checks:", count)


def curve_factor(t, cut, J, power):
    z = t - cut

    def p(z):
        y = F(1)
        for k in range(J + 1):
            y *= (z + F(1, 2**k)) ** (2 * power)
        return y

    a, b = p(z), p(-z)
    assert a + b > 0
    return a, a + b


def soft(t, cuts, J=8, power=2):
    remain = F(1)
    weights = []
    for c in cuts:
        num, den = curve_factor(t, c, J, power)
        weights.append(remain * (1 - num / den))
        remain *= num / den
    weights.append(remain)
    assert min(weights) >= 0 and sum(weights) == 1
    return weights


def polynomial(p, x):
    y = F(0)
    for a in reversed(p):
        y = y * x + a
    return y


def curve_tests():
    # Deliberately close cuts, and a non-binary rational interval.
    cuts = [F(1, 3), F(1, 3) + F(1, 2**14), F(6, 7)]
    for t in [
        F(0),
        cuts[0] - F(1, 2**18),
        sum(cuts[:2]) / 2,
        cuts[1] + F(1, 2**18),
        F(3, 4),
        F(7, 8),
        F(1),
    ]:
        weights = soft(t, cuts, J=20, power=4)
        assert 1 - weights[sum(t >= a for a in cuts)] <= len(cuts) * F(1, 3**8)

    # Receiver sees only scalar samples of feedback determined by two senders.
    # For this coprime example recover the unknown rational by exact linear
    # equations with q(0)=1. The proof uses LP to allow noisy samples.
    def raw(t):
        a, b = curve_factor(t, F(3, 10), 3, 1)
        c, d = curve_factor(t, F(5, 7), 3, 1)
        return F(1, 2) - a * c / (b * d)

    N = 16
    grid = [F(k, 2 * N) for k in range(2 * N + 1)]
    values = [raw(t) for t in grid]
    rows = [
        [t**j for j in range(N + 1)] + [-v * t**j for j in range(1, N + 1)]
        for t, v in zip(grid, values)
    ]
    pq = solve(rows, values)
    p, q = pq[: N + 1], [1] + pq[N + 1 :]
    assert sum(bool(x) for x in q) > 1
    for t in [F(1, 97), F(3, 10), F(17, 23), F(53, 64), F(999, 1000)]:
        assert polynomial(q, t) > 0
        assert polynomial(p, t) / polynomial(q, t) == raw(t)
    # Extremal signs on a rounded interpolation grid for a cross numerator.
    for b in [2, 5, 9, 17]:
        u = F(1, 2 * b + 3)
        coeff = []
        for k in range(b + 1):
            v = F(1)
            for j in range(b + 1):
                if j != k:
                    v *= (b * u - j) / (k - j)
            coeff.append(v)
        assert sum(coeff) == 1
        assert sum(map(abs, coeff)) <= (b + 1) * b**b
    print(
        "Private curve reconstruction: 33 samples, 5 off-grid points, close cuts passed"
    )


# 3-player scalar charts. The first two form an asymmetric zero-sum pair.
# The third player can detect a joint change that is invisible at the origin.
px, py = F(2, 5), F(1, 3)


def feedback(a):
    x, y, z = a
    return (y - py, px - x, F(1, 2) - x * y)


def pulse(X, Y, lam, j):
    other = [(1 - lam) * x + lam * y for x, y in zip(X, Y)]
    a = other[:]
    a[j] = X[j]
    b = other[:]
    b[j] = Y[j]
    return feedback(a), feedback(b)


def segment_and_edges():
    for X, Y in product(product([F(0), F(1, 3), F(1)], repeat=3), repeat=2):
        # Simpson integrates the degree <=2 margin exactly.
        integ = [F(0)] * 3
        for lam, w in [(F(0), F(1, 6)), (F(1, 2), F(2, 3)), (F(1), F(1, 6))]:
            for j in range(3):
                f, g = pulse(X, Y, lam, j)
                for i in range(3):
                    if i != j:
                        integ[i] += w * (g[i] - f[i])
        assert integ == [b - a for a, b in zip(feedback(X), feedback(Y))]
    zero = (0, 0, 0)
    both = (1, 1, 0)
    for j in [0, 1]:
        left, right = pulse(zero, both, F(0), j)
        assert left[2] == right[2]
        left, right = pulse(zero, both, F(1, 2), j)
        assert right[2] - left[2] == F(-1, 2)
    # Two discovery passes for the segment variant. Singletons start against a zero baseline.
    # A recorded trial always uses the receiver's own action.
    edges = set()
    signals = {}
    tol = F(1, 2**15)
    for iteration, (final, trials, expected) in enumerate(
        [
            ((1, 0, 0), [(1, 0, 0), (0, 0, 0), (0, 0, 0)], {(0, 1)}),
            ((1, 1, 0), [(1, 0, 0), (1, 1, 0), (0, 0, 0)], {(1, 0), (0, 2), (1, 2)}),
        ],
        1,
    ):
        new = set()
        for i, X in enumerate(trials):
            assert X[i] == int(feedback(X)[i] < 0)
            for j in range(3):
                if j == i or (j, i) in edges:
                    continue
                for lam in [F(k, 3) for k in range(4)]:
                    a, b = pulse(X, final, lam, j)
                    # Calibration and replay use errors of opposite signs.
                    cal = (a[i] + tol / 32, b[i] - tol / 32)
                    if abs(cal[0] - cal[1]) > iteration * tol:
                        new.add((j, i))
                        signals[j, i] = (X, final, lam, cal)
                        break
        assert new == expected
        edges.update(new)
    # Sender repeats the same bit over all slots. Receiver uses only its witness.
    for (j, i), (X, Y, lam, cal) in signals.items():
        for bit, err in product([0, 1], [tol / 32, -tol / 32]):
            reading = pulse(X, Y, lam, j)[bit][i] + err
            assert min(range(2), key=lambda k: abs(reading - cal[k])) == bit

    def flood(E, n):
        reach = [{i} for i in range(n)]
        for step in range(n):
            old = [v.copy() for v in reach]
            for j, i in E:
                reach[i] |= old[j]
        return reach

    assert flood(edges, 3) == [{0, 1}, {0, 1}, {0, 1, 2}]
    assert flood([(0, 1), (1, 2), (2, 3), (3, 1), (4, 0)], 5)[2] == set(range(5))
    # Once clean, a larger threshold cannot be crossed at the same true readings.
    for b in range(1, 7):
        for e1, e2 in product([-tol / 16, tol / 16], repeat=2):
            true = b * tol - e1
            assert abs(true + e2) < (b + 1) * tol
    print(
        "Segment identity: 729 pairs. Hidden interaction, noisy replay and flooding passed"
    )


def purification():
    # All 81 endpoint pairs of affine maps on [0,1]^2 from a three-point grid.
    rho = F(1, 2048)

    def phi(m, x):
        return m[0] + x * (m[1] - m[0])

    def reset_fp(m):
        return ((1 - rho) * m[0] + rho / 2) / (1 - (1 - rho) * (m[1] - m[0]))

    def exact_fp(m):
        # Identity has many fixed points. Select the left endpoint.
        return F(0) if m == (0,1) else m[0] / (1-m[1]+m[0])

    for fixed_point, limit in [(exact_fp, F(0)), (reset_fp, 4*rho)]:
        for w in product([F(0), F(1, 3), F(1)], repeat=4):
            maps = [w[:2], w[2:]]

            def gain(a):
                return sum(
                    v * (a[i] - phi(maps[i], a[i]))
                    for i, v in enumerate(feedback((*a, 0))[:2])
                )

            a = list(map(fixed_point, maps))
            assert min(a) >= 0 and max(a) <= 1
            assert abs(gain(a)) <= limit
            for i in range(2):
                candidates = [a[:], a[:]]
                candidates[0][i] = 0
                candidates[1][i] = 1
                g = list(map(gain, candidates))
                assert gain(a) == (1 - a[i]) * g[0] + a[i] * g[1]
                a = candidates[int(g[1] < g[0])]
            assert gain(a) <= limit
    print("Exact and reset fixed points with vertex responses: 81 pairs each")


def master_example():
    # For the zero-sum pair, the four single-action gains must all be zero:
    # a positive linear combination of them (the mixed saddle deviations)
    # is identically zero. Solve a small basic system with inherited widths.
    widths = [F(1, 7), F(6, 7)]
    outcomes = list(product([0, 1], repeat=2))
    labels = list(product(range(2), outcomes))

    def margin(a, i, c):
        return feedback((*a, 0))[i] * (a[i] - c)

    rows = [[int(k == j) for k, _ in labels] for j in range(2)]
    rows += [[margin(a, i, c) for k, a in labels] for i, c in outcomes]
    rhs = widths + [F(0)] * 4
    weights = None
    for basis in combinations(range(8), 5):
        try:
            v = solve([[r[j] for j in basis] for r in rows[:5]], rhs[:5])
        except StopIteration:
            continue
        if min(v) < 0:
            continue
        w = [F(0)] * 8
        for j, val in zip(basis, v):
            w[j] = val
        if mv(rows, w) == rhs:
            weights = w
            break
    assert weights is not None
    assert sum(x > 0 for x in weights) == 5
    plan = []
    for k in range(2):
        for j, (kk, a) in enumerate(labels):
            w = weights[j]
            if k != kk or not w:
                continue
            # Third player uses the received interval partition.
            z = int(feedback((*a, 0))[2] < 0)
            plan.append((w, (*a, z)))
    assert sum(w for w, a in plan) == 1
    for x, y in outcomes:
        assert sum(w for w, a in plan if a[:2] == (x, y)) == (
            (px if x else 1 - px) * (py if y else 1 - py)
        )
    for i in range(3):
        for dev in outcomes:
            # The four maps exhaust extreme affine deviations of the interval.
            assert sum(w * feedback(a)[i] * (a[i] - dev[a[i]]) for w, a in plan) <= 0
    print("Basic master: 2 inherited cells, 5 positive pieces, 12 deviation tests")
    return plan


def radical(k):
    rev = 0
    d = 1
    while k:
        rev = 2 * rev + (k & 1)
        k //= 2
        d *= 2
    return F(rev, d)


class Stream:
    """Exact suffix-comparison stack for the classical comparison sequence, for interior endpoints."""

    def __init__(self, cuts):
        assert all(0 < u < 1 for u in cuts)
        self.q = [u.denominator for u in cuts]
        self.r = [[u.numerator for u in cuts]]
        self.bits = []
        self.cmp = [[True] * len(cuts)]  # v(0) is less than every interior cut

    def advance(self):
        j = 0
        while j < len(self.bits) and self.bits[j]:
            self.bits[j] = 0
            j += 1
        if j == len(self.bits):
            self.bits.append(1)
            rem = [2 * v % q for v, q in zip(self.r[j], self.q)]
            self.r.append(rem)
            self.cmp.append([r > 0 for r in rem])
        else:
            self.bits[j] = 1
        for k in range(j, -1, -1):
            val = []
            for r, q, nextval in zip(self.r[k], self.q, self.cmp[k + 1]):
                d = 2 * r // q
                b = self.bits[k]
                val.append((b < d) if b != d else nextval)
            self.cmp[k] = val
        return j + 1


def check_stream(plan):
    cuts = []
    left = F(0)
    for w, a in plan[:-1]:
        left += w
        cuts.append(left)
    endpoints = cuts + [F(1, 2), F(7, 8), F(1, 2**10), F(1, 3), F(2**79 - 1, 2**80 + 1)]
    gen = Stream(endpoints)
    k = 0
    counts = [0] * len(plan)
    totals = [[F(0) for dev in range(4)] for i in range(3)]
    for b in range(1, 641):
        block_len = b.bit_length()
        work = 0
        for _ in range(block_len):
            t = radical(k)
            assert gen.cmp[0] == [t < u for u in endpoints]
            cell = sum(not x for x in gen.cmp[0][: len(cuts)])
            counts[cell] += 1
            a = plan[cell][1]
            for i, c in enumerate(feedback(a)):
                for j, d in enumerate(product([0, 1], repeat=2)):
                    totals[i][j] += c * (a[i] - d[a[i]])
            work += gen.advance()
            k += 1
            assert all(
                abs(count - k * w) <= 2 * k.bit_length()
                for count, (w, x) in zip(counts, plan)
            )
            assert max(map(max, totals)) <= 4 * len(plan) * k.bit_length()
        assert work <= 2 * block_len + k.bit_length()
        if b > 1:
            assert work <= 10 * (b - 1).bit_length()
    print("Binary scheduling: all", k, "prefixes and 640 blocks passed")


def coupled_product():
    # On m copies of a thin trapezoid use a cyclic coordinate shift followed
    # by a positive reset. The cyclic shift couples factors, no vertex list.
    for n in [2, 3, 7]:
        e = F(1, 2**40)

        def slack(x, y):
            return [x, 1 - x, y, 1 - (1 - e) * x - y]

        a = sum([slack(F(i + 1, 2 * n + 2), F(1, 4)) for i in range(n)], [])
        b = sum([slack(F(1, 3), F(i + 1, 3 * n + 3)) for i in range(n)], [])
        w = [u / n for u in [1 - 2 * e / 3, F(1, 3), F(2, 3), F(2, 3)]] * n
        assert dot(w, a) == dot(w, b) == 1

        def shift(x):
            return x[4:] + x[:4]

        for r in [F(1, 5), F(1, 2**50)]:
            # A_t = (1-r) shift + r ((1+t)a+(1-t)b) w^T/2
            P = eye(4 * n)
            A = mix(
                1 - r, shift(P), r, [[(x + y) * z / 2 for z in w] for x, y in zip(a, b)]
            )
            H = [[r * (x - y) * z / 2 for z in w] for x, y in zip(a, b)]
            assert all(abs(h) < x for row, d in zip(A, H) for x, h in zip(row, d))
            s, v = sensitivity(A, H, w)
            assert max(abs(d / x) for d, x in zip(v, s)) <= 1
            for u, sol in [
                ([(x + y) / 2 for x, y in zip(a, b)], s),
                ([(x - y) / 2 for x, y in zip(a, b)], v),
            ]:
                acc = [0] * len(u)
                for j in range(n):
                    acc = [v0 + r * (1 - r) ** j * u0 for v0, u0 in zip(acc, u)]
                    u = shift(u)
                assert [z / (1 - (1 - r) ** n) for z in acc] == sol
    print("Cyclic products: 6 rational reset/derivative identities passed")


def oracle_check():
    for k in [3, 5, 8]:
        den = 2 ** (2**k)
        val = F(1, den)
        for p in [1, 2**k - 1, 2**k, 2**k + 1]:
            for sign in [1, -1]:
                reply = 0 if p < 2**k else sign * val
                assert abs(reply - sign * val) <= F(1, 2**p)
        for s in [1, 3, 21]:
            mass = sum(radical(j) for j in range(s))
            regrets = [mass * val, (s - mass) * val]
            assert sum(regrets) == val * s and max(regrets) >= val * s / 2
    print("Precision-only oracle: indistinguishable prefixes and regret sums passed")


def lagrange_weights(degree, point):
    coeff = []
    for index in range(degree + 1):
        term = F(1)
        for other in range(degree + 1):
            if index != other:
                term *= (degree * point - other) / (index - other)
        coeff.append(term)
    return coeff


def tensor_check():
    # Feedback 3 is nonlinear in players 1 and 2 together. Two distinct
    # curves with two different evaluation parameters model an old trial
    # and a proposed final plan. Test the cleared numerator at off-grid
    # points without relying on a monomial expansion of that numerator.
    def profile(s, final):
        cuts = [F(1, 4), F(2, 3)] if final else [F(2, 5), F(7, 8)]
        x, dx = curve_factor(s, cuts[0], 1, 1)
        y, dy = curve_factor(s, cuts[1], 1, 1)
        return (x / dx, 1 - y / dy, F(0)), dx * dy

    def numerator(u, v, lam, j):
        x, dx = profile(u, False)
        y, dy = profile(v, True)
        a, b = pulse(x, y, lam, j)
        return (b[2] - a[2]) * dx * dy

    # Degrees in (s,t,lambda) are at most (8,8,1) for this specific margin.
    for j in [0, 1]:
        values = {
            (a, b, c): numerator(F(a, 8), F(b, 8), F(c), j)
            for a, b, c in product(range(9), range(9), range(2))
        }
        assert any(values.values())
        for u, v, lam in [(F(1, 11), F(5, 13), F(1, 3)), (F(4, 7), F(9, 10), F(2, 5))]:
            U, V = lagrange_weights(8, u), lagrange_weights(8, v)
            L = lagrange_weights(1, lam)
            out = sum(value * U[a] * V[b] * L[c] for (a, b, c), value in values.items())
            assert out == numerator(u, v, lam, j)
    print("Tensor comparison: 324 grid margins and 4 off-grid identities passed")


def safe_grid():
    # Test the uniform odd dyadic rule against all small rational cuts,
    # then check additive common-denominator propagation on two branches.
    for B in range(1, 7):
        T = 1 << B
        for q in range(1, T + 1):
            for i in range(q):
                left, right = F(i, q), F(i + 1, q)
                numerator = (left * 16 * T).__floor__() + 1
                if numerator % 2 == 0:
                    numerator += 1
                s = F(numerator, 16 * T)
                assert left < s < right
                for d in range(1, T + 1):
                    closest = F(round(d * s), d)
                    assert abs(s - closest) >= F(1, 32 * T * T)
    base = [F(0), F(1, 7), F(1)]
    # Independent subplans can use different local denominators.
    cuts = sorted(set(base + [F(1, 7) * F(2, 5), F(1, 7) + F(6, 7) * F(3, 11)]))
    for a, b in zip(cuts, cuts[1:]):
        v = a + (b - a) * F(5, 13)
        assert (7 * 5 * 11 * 13) % v.denominator == 0
    print(
        "Safe interval probes: denominators through 64 and branched refinements passed"
    )


class LocalSchedule:
    """State for one private cut list, including the public dyadic clock."""
    def __init__(self, B, cuts):
        self.width = 2 * B + 1
        self.M = 1 << self.width
        self.clock = 0
        self.parts = []
        for c in cuts:
            assert 0 < c < 1 and c.denominator <= 2**B
            base, rem = divmod(c.numerator * self.M, c.denominator)
            self.parts.append([base, rem, c.denominator, 0])

    def play(self):
        j = int(format(self.clock, '0%db' % self.width)[::-1], 2)
        self.clock = (self.clock + 1) % self.M
        comparisons = []
        for part in self.parts:
            base, rem, den, r = part
            left = j < base
            if j == base:
                left, part[3] = divmod(r + rem, den)
            comparisons.append(bool(left))
        return comparisons


def finite_schedule(plan):
    for B in range(1, 6):
        cuts = sorted({F(p, q) for q in range(2, 2**B + 1) for p in range(1, q)})
        # Independent views with overlapping cut lists.
        views = [cuts[::2], cuts[1::2], cuts[::3]]
        rules = [LocalSchedule(B, v) for v in views]
        counts = [0] * len(cuts)
        M = rules[0].M
        for k in range(4 * M + 7):
            decisions = {}
            for v, rule in zip(views, rules):
                for c, bit in zip(v, rule.play()):
                    assert decisions.setdefault(c, bit) == bit
            bits = [decisions[c] for c in cuts]
            assert bits == sorted(bits)
            for a, (c, bit) in enumerate(zip(cuts, bits)):
                counts[a] += bit
                assert abs(counts[a]*c.denominator - (k+1)*c.numerator) <= (2*B+2)*c.denominator
        # Check full cycles without generating a clock of lcm length.
        for c in cuts:
            d = c.denominator
            r = (M*c.numerator) % d
            assert sum(((j+1)*r)//d - (j*r)//d for j in range(d)) == r
    cuts = []
    t = 0
    for w, _ in plan[:-1]:
        t += w
        cuts.append(t)
    B = max(c.denominator.bit_length() for c in cuts)
    gen = LocalSchedule(B, cuts)
    # Full coarse sweeps have one visit to every bin. Jump across many
    # sweeps, checking a partial sweep by counting dyadic blocks directly.
    for k in [0, 1, 123456789, 2**200+3]:
        for part, c in zip(gen.parts, cuts):
            base, rem, den, _ = part
            part[3] = k * rem % den
            assert k*base + k*rem//den == int(k*gen.M*c)
        for j in range(73):
            bits = gen.play()
            assert bits == sorted(bits)
            for bit, c in zip(bits, cuts):
                x = radical(j)*gen.M
                a = int(c*gen.M)
                frac = c*gen.M-a
                assert bit == (x<a or (x==a and int((k+1)*frac)>int(k*frac)))
        gen.clock = 0
    print("Finite-state schedule: private cuts through denominator 32 and long jumps passed")


def hybrids():
    # Each switch changes one coordinate in a fixed order. For the majority
    # table, all switches at either common endpoint alone are invisible.
    states = list(product(range(2), repeat=3))
    majority = lambda a: int(sum(a) >= 2)
    for a in [(0,0,0),(1,1,1)]:
        for j in range(3):
            b = list(a)
            b[j] ^= 1
            assert majority(b) == majority(a)
    # Frozen trials and final vertices of the first two passes in Section 6.3.
    edges = set()
    for y, trials, expected in [
        ((1,0,0), [(1,0,0),(0,0,0),(0,0,0)], {(0,1)}),
        ((1,1,0), [(1,0,0),(1,1,0),(0,0,0)], {(1,0),(1,2)}),
    ]:
        marked = set()
        for i,x in enumerate(trials):
            values = [feedback(y[:j]+x[j:])[i] for j in range(4)]
            for j in range(3):
                if values[j+1] != values[j]:
                    marked.add((j,i))
        assert marked - edges == expected
        edges.update(expected)
    changes = 0
    for values in product(range(2), repeat=8):
        f = dict(zip(states, values))
        for x, y in product(states, repeat=2):
            line = [f[y[:j]+x[j:]] for j in range(4)]
            diffs = [v-u for u,v in zip(line,line[1:])]
            assert sum(diffs) == f[y]-f[x]
            if f[x] != f[y]:
                changes += 1
                assert any(diffs)
    assert changes == 7168
    # Bivariate interpolation after clearing only the denominators used.
    def cleared(s, t, j):
        x = [curve_factor(s,c,1,1) for c in (F(1,4),F(1,3))]
        y = [curve_factor(t,c,1,1) for c in (F(2,3),F(3,4))]
        def hybrid(r):
            (a,b),(c,d) = y[:r]+x[r:]
            return F(1,2) - a*c/(b*d)
        return (hybrid(j+1)-hybrid(j))*x[0][1]*x[1][1]*y[0][1]*y[1][1]
    for j in range(2):
        grid = {(a,b):cleared(F(a,8),F(b,8),j) for a,b in product(range(9),repeat=2)}
        for s,t in [(F(1,11),F(2,7)),(F(5,13),F(7,17))]:
            u,v = lagrange_weights(8,s),lagrange_weights(8,t)
            assert sum(w*u[a]*v[b] for (a,b),w in grid.items()) == cleared(s,t,j)
    print("Ordered switches: Boolean tables, majority and bivariate interpolation passed")


def all_windows():
    """Three separate cut lists in the one-way example."""
    cuts = [[F(3,5)], [F(2,5), F(3,5), F(13,15)], [F(13,15)]]
    rules = [LocalSchedule(4, c) for c in cuts]
    period = 15 * (1 << 9)
    counts = [0] * 4
    sums, low = [0]*12, [0]*12
    largest = 0
    # Nonpositive full-period drift makes two periods sufficient even
    # for windows that cross the seam. Use a running minimum per map.
    for step in range(2*period):
        flags = [r.play() for r in rules]
        assert flags[0][0] == flags[1][1] and flags[2][0] == flags[1][2]
        assert flags[1] == sorted(flags[1])
        x,y,z = profile = tuple(sum(not bit for bit in v) % 2 for v in flags)
        assert z == x*y
        counts[2*x+y] += 1
        for i, slope in enumerate(feedback(profile)):
            for j, dev in enumerate(product(range(2), repeat=2)):
                a = profile[i]
                u = 4*i+j
                sums[u] += slope*(a-dev[a])
                largest = max(largest, sums[u]-low[u])
                low[u] = min(low[u], sums[u])
        if step+1 == period:
            assert counts == [512*k for k in [6,3,4,2]]
            assert all(r.clock == 0 and all(p[-1] == 0 for p in r.parts) for r in rules)
            assert max(sums) == 0
    assert 0 < largest <= 8 * 4 * (2*4+2)
    print("Three private schedules: period", period, "maximum window gain", largest)


def noisy_interpolation():
    # Two feasible pairs for a noisy LP, not a solver.
    eta = F(1, 2**16)
    for a in [F(1,3), F(1,2), F(3,4)]:
        def den(x):
            return a+(1-a)*x
        def num(x):
            return a*x
        def candidate(x):
            return num(x)+eta*(1-2*x)*a
        for x in [F(0), F(1,2), F(1)]:
            obs = num(x)/den(x) + eta*(1-2*x)/2
            assert abs(obs-num(x)/den(x)) <= eta
            assert abs(candidate(x)-obs*den(x)) <= eta
        for j in range(1, 37):
            u = F(j,37)
            assert a <= den(u) <= 1
            assert abs((num(u)-candidate(u))/den(u)) <= 2*eta*12/a**2
    print("Noisy interpolation: explicit feasible pairs and off-grid bounds passed")


if __name__ == "__main__":
    octagon()
    trapezoid()
    coupled_product()
    curve_tests()
    safe_grid()
    tensor_check()
    segment_and_edges()
    purification()
    plan = master_example()
    check_stream(plan)
    hybrids()
    finite_schedule(plan)
    all_windows()
    noisy_interpolation()
    oracle_check()
    print("PASS (finite rational examples, not a verification of the general theorem)")
