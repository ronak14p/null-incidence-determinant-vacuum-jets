"""Cartan reconstruction in a radially parallel diagonal frame. SymPy QQ only."""

import json
from itertools import product, combinations

from sympy import QQ, Matrix, Rational
from sympy.polys.rings import ring
from sympy.polys.matrices.sdm import sdm_irref

R, *x = ring("x0 x1 x2 x3", QQ)
U, u, v = ring("u v", QQ)
N = range(4)
Z = R.zero
O = R.one
pairs = list(combinations(N, 2))
V = list(product(N, repeat=2))
L = [(a, b) for a, b in V if a <= b]
eta = [1, -1, -1, 1]
P = Matrix([[1, 0, 0, 1], [1, 0, 0, -1], [0, 1, 1, 0], [0, 1, -1, 0]])
count = 0
controls = []


def test(c, name):
    global count
    if not c:
        raise ValueError(name)
    count += 1


def mutation(name, failed):
    if not failed:
        raise ArithmeticError("mutation slipped through: " + name)
    controls.append(name)


def matrix(f):
    return {(a, b): f(a, b) for a, b in V}


def scalar(M, c):
    return {i: z * c for i, z in M.items()}


def plus(*args):
    return {i: sum(m[i] for m in args) for i in V}


def tr(a):
    return {(i, j): a[j, i] for i, j in V}


def const(M):
    return matrix(lambda a, b: O * QQ.convert(M[a, b]))


def dot(a, b):
    return matrix(lambda i, j: sum(a[i, k] * b[k, j] for k in N))


def piece(p, d):
    return R.from_dict({m: r for m, r in p.items() if sum(m) == d})


def cap(p, d):
    return R.from_dict({m: r for m, r in p.items() if sum(m) <= d})


def short(a, d):
    return {i: cap(z, d) for i, z in a.items()}


def apply(a, b, d):
    return short(dot(a, b), d)


def part(a, d):
    return {i: piece(z, d) for i, z in a.items()}


def empty(a):
    return not any(a.values())


def dx(f, i):
    return f.diff(x[i])


metric = matrix(lambda i, j: O * (eta[i] if i + j == 3 else 0))
diag = const(Matrix.diag(*eta) / 2)
co = const(P)
back = const(P.inv())
K = [U.one, v, u, u * v]
e = [0, 1, 0, u]
f = [0, 0, -1, -v]


def cone(p):
    return sum(
        (r * u ** (m[2] + m[3]) * v ** (m[1] + m[3]) for m, r in p.items()), U.zero
    )


def restrict(g, y, z):
    return sum(cone(g[i, j]) * y[i] * z[j] for i, j in V)


a, b, c, d = 1 + u**4, 1 + 2 * v**4, 1 + u**2 * v, u * (v**5 + v**2)
inputs = {2: (a, b), 3: (c, d)}


def fit(order, defect):
    # Linearized Cartan equation in the constant null frame. Rows include both Ricci triangles.
    rows = {}

    def put(key, z, col):
        for m, r in z.items():
            rows.setdefault((key, m), {})[col] = r

    cols = []
    for powers in product(range(order + 1), repeat=3):
        if sum(powers) > order:
            continue
        w = powers + (order - sum(powers),)
        z = R.from_dict({w: QQ.one})
        for i, j in L:
            idx = len(cols)
            cols.append((i, j, z))
            h = matrix(lambda l, r: z if {l, r} == {i, j} else Z)
            for r in N:
                put(("radial", r), sum(h[r, t] * x[t] for t in N), idx)
            for l, y in enumerate([e, f]):
                put(("cone", l), restrict(h, y, y), idx)
            # lower connection (twice); curvature by exterior derivative
            om = {
                (i, j, k): dx(h[i, k], j) - dx(h[j, k], i)
                for i, j, k in product(N, repeat=3)
            }
            for k, l in V:
                res = sum(
                    eta[t] * (dx(om[3 - t, k, l], t) - dx(om[3 - t, k, t], l))
                    for t in N
                )
                put(("vac", k, l), res, idx)
    end = len(cols)
    for i, j in V:
        put(("vac", i, j), -2 * piece(defect[i, j], order - 2), end)
    for l, y in enumerate(inputs.get(order, (U.zero, U.zero))):
        put(("cone", l), y, end)
    red, piv, _ = sdm_irref(dict(enumerate(rows.values())))
    test(piv == list(range(end)), "unique affine solution")
    out = matrix(lambda i, j: Z)
    for t, (i, j, z) in enumerate(cols):
        out[i, j] = out[j, i] = out[i, j] + z * red[t].get(end, QQ.zero)
    return out


def frame(g, n):
    # E^t diag E=g and E^t diag (Euler E) symmetric
    E = [co]
    B = [back]
    for i in range(1, n + 1):
        y = scalar(part(g, i), QQ(1, 2))
        for j in range(1, i):
            y = plus(y, scalar(dot(dot(tr(E[i - j]), diag), E[j]), -QQ(j, i)))
        E.append(dot(dot(co, metric), y))
        B.append(
            scalar(dot(back, plus(*(dot(E[j], B[i - j]) for j in range(1, i + 1)))), -1)
        )
    E = plus(*E)
    B = plus(*B)
    test(apply(dot(tr(E), diag), E, n) == g, "diagonal coframe")
    test(apply(B, E, n) == const(Matrix.eye(4)), "inverse")
    C = {}
    for a in N:
        de = matrix(lambda i, j: dx(E[a, j], i) - dx(E[a, i], j))
        z = apply(apply(tr(B), de, n - 1), B, n - 1)
        for i, j in V:
            C[a, i, j] = z[i, j] * QQ(eta[a], 2)
    W = [
        matrix(
            lambda a, b: cap(
                eta[a]
                * sum((C[a, b, r] + C[b, r, a] - C[r, a, b]) * E[r, i] for r in N),
                n - 1,
            )
        )
        for i in N
    ]
    return E, B, W


def curl(W, n):
    F = {}
    for i, j in pairs:
        F[i, j] = short(
            plus(
                matrix(lambda a, b: dx(W[j][a, b], i) - dx(W[i][a, b], j)),
                dot(W[i], W[j]),
                scalar(dot(W[j], W[i]), -1),
            ),
            n - 2,
        )
        F[j, i] = scalar(F[i, j], -1)
    return F


def trace(E, B, F, n):
    out = {}
    for j in N:
        y = {
            a: cap(sum(B[i, b] * F[i, j][b, a] for i, b in V if i != j), n - 2)
            for a in N
        }
        for l in N:
            out[l, j] = cap(sum(y[a] * E[a, l] for a in N), n - 2)
    return out


def verify_frame(E, B, W, F):
    for a, b in V:
        test(not sum(x[i] * W[i][a, b] for i in N), "parallel")
        for i in N:
            test(not (eta[a] * W[i][a, b] + eta[b] * W[i][b, a]), "metricity")
    for i, j in pairs:
        for a in N:

            def torsion(ww):
                return cap(
                    dx(E[a, j], i)
                    - dx(E[a, i], j)
                    + sum(ww[i][a, b] * E[b, j] - ww[j][a, b] * E[b, i] for b in N),
                    5,
                )

            test(not torsion(W), "torsion")
            if (i, j, a) == (0, 1, 0):
                wrong = [dict(m) for m in W]
                wrong[0][0, 2] += x[0]
                mutation("torsion", torsion(wrong))
    for i, j, k in combinations(N, 3):
        cyc = [(i, j, k), (j, k, i), (k, i, j)]
        for a in N:

            def first(H):
                return cap(
                    sum(H[r, s][a, b] * E[b, t] for r, s, t in cyc for b in N), 4
                )

            test(not first(F), "first Bianchi")
            if (i, j, k, a) == (0, 1, 2, 0):
                wrong = {q: dict(w) for q, w in F.items()}
                wrong[i, j][0, 2] += O
                mutation("first Bianchi", first(wrong))
        for a, b in V:

            def second(H):
                return cap(
                    sum(
                        dx(H[r, s][a, b], t)
                        + sum(
                            W[t][a, c] * H[r, s][c, b] - H[r, s][a, c] * W[t][c, b]
                            for c in N
                        )
                        for r, s, t in cyc
                    ),
                    3,
                )

            test(not second(F), "second Bianchi")
            if (i, j, k, a, b) == (0, 1, 2, 1, 2):
                wrong = {q: dict(w) for q, w in F.items()}
                wrong[i, j][a, b] += x[k]
                mutation("second Bianchi", second(wrong))
    for i in N:
        q = dot(dot(back, W[i]), co)
        for l, m in V:
            A = sum(q[2 * (l // 2) + j, 2 * (m // 2) + j] for j in (0, 1))
            T = sum(q[2 * j + l % 2, 2 * j + m % 2] for j in (0, 1))
            test(
                q[l, m] * 2
                == (A if l % 2 == m % 2 else 0) + (T if l // 2 == m // 2 else 0),
                "two spin connections",
            )


def main():
    g = metric
    for n in range(2, 7):
        E, B, W = frame(g, n)
        g = plus(g, fit(n, trace(E, B, curl(W, n), n)))
        print("Cartan degree", n, flush=True)
    with open("jet.json") as file:
        data = json.load(file)
    check = matrix(lambda i, j: Z)
    for i, j, *t in data:
        check[i, j] = check[j, i] = check[i, j] + R.from_dict(
            {tuple(t[:4]): QQ.convert(Rational(t[4]))}
        )
    test(g == check, "independent reconstruction")
    E, B, W = frame(g, 6)
    F = curl(W, 6)
    ric = trace(E, B, F, 6)
    test(empty(ric), "vacuum including trace")
    test(all(not dx(q, i) for q in ric.values() for i in N), "contracted Bianchi")
    verify_frame(E, B, W, F)
    sky_test(g, B, F)
    print("PASS", count, "checks, rejected", len(controls), controls)


def mv(t, z):
    return [sum(QQ.convert(t[i, j]) * z[j] for j in N) for i in N]


def projected(B, F, w):
    # R(w,k,w,k) with parallel first pair, coordinate last pair
    l = mv(P, w)
    r = mv(P, K)
    b = mv(P, w)
    Q = (
        sum(
            (
                l[i] * eta[i] * F[a, j][i, h].get((0, 0, 0, 0), 0) * r[h] * w[a] * K[j]
                for i, h, a, j in product(N, repeat=4)
                if j != a
            ),
            U.zero,
        )
        / 2
    )
    y = []
    for m in range(5):
        val = U.zero
        for a, j in V:
            if a == j:
                continue
            for z in range(m + 1):
                p = sum(
                    l[i] * eta[i] * cone(piece(F[a, j][i, h], m - z)) * r[h]
                    for i, h in V
                )
                q = sum(cone(piece(B[a, h], z)) * b[h] for h in N)
                val += p * q * K[j] / 2
        y.append(val)
    test(y[0] == Q, "vertex screen")
    return y


def invariants(F, w, which):
    # dual numbers for both quartic invariants, directional derivatives at 0
    l = mv(P, w)
    r = mv(P, K)
    data = []
    for t in [(0, 0, 0, 0)] + [tuple(int(j == i) for j in N) for i in N]:
        y = (
            sum(
                (
                    l[i] * eta[i] * F[p, q][i, h].get(t, 0) * r[h] * w[p] * K[q]
                    for i, h, p, q in product(N, repeat=4)
                    if p != q
                ),
                U.zero,
            )
            / 2
        )
        data.append(
            [
                y.get((i, 0) if which == 0 else (0, i), QQ.zero) / j
                for i, j in enumerate([1, 4, 6, 4, 1])
            ]
        )
    Y, z = ring("z", QQ)

    def ij(A):
        l, m, n, p, q = A
        return (
            l * q - 4 * m * p + 3 * n** 2,
            l * n * q + 2 * m * n * p - l * p * p - q * m * m - n** 3,
        )

    i, j = ij(data[0])
    disc = i**3 - 27 * j * j
    test(disc == [729, 5832][which], "discriminant")
    print("I J Delta", i, j, disc)
    out = []
    for vec in data[1:]:
        y = ij([aa + z * bb for aa, bb in zip(data[0], vec)])
        out.append([q.get((1,), 0) for q in y])
    return list(zip(*out))


def times(L, M):
    return [
        L[2 * i] * M[j] + L[2 * i + 1] * M[2 + j]
        for i, j in product(range(2), repeat=2)
    ]


def accum(products):
    return [sum(row, U.zero) for row in zip(*products)]


def solve(curv, order=6):
    eye = [U.one, U.zero, U.zero, U.one]
    zero = [U.zero] * 4

    def fund(start, n):
        y = list(start)
        for m in range(n):
            z = accum(
                [times(curv[i], y[m - i]) for i in range(min(m, len(curv) - 1) + 1)]
            )
            y.append([-p / ((m + 2) * (m + 1)) for p in z])
        return y

    A = fund([eye, zero], order - 1)
    B = fund([zero, eye], order)[1:]
    graph = []
    for j in range(order + 1):
        t = accum([times(A[i], graph[j - i]) for i in range(1, j + 1)] + [zero])
        graph.append([l - r for l, r in zip(B[j], t)])
    return B, graph


def gram(T):
    def row(t, y):
        return t[2] * y[1] + t[1] * y[2] - 2 * t[0] * y[0]

    r, s = [[row(T[j], T[i]) for i in range(2, 7)] for j in [2, 3]]
    ab = r[0] / 2
    a0 = -U.from_dict({k: q for k, q in ab.items() if k[1] == 0}) / ab[(0, 0)]
    b0 = -U.from_dict({k: q for k, q in ab.items() if k[0] == 0})
    test(ab == a0 * b0, "rank one")
    square = r[1] ** 2 - 2 * ab * s[1]
    import math

    t, fac = square.factor_list()
    root = U.one * QQ(math.isqrt(t.numerator), math.isqrt(t.denominator))
    for p, m in fac:
        root *= p ** (m // 2)
    test(root**2 == square and root, "two rational branches")
    choices = []
    for z in (root, -root):
        y, h = (r[1] + z) / 2, (r[1] - z) / 2
        if not y % b0 and not h % a0:
            choices.append((y.exquo(b0), h.exquo(a0)))
    test(len(choices) == 1, "regular branch")
    ca, cb = choices[0]
    den = a0 * cb - b0 * ca
    recovered = []
    for i in range(5):
        # b0 ai+a0 bi=r; cb ai+ca bi=s
        ai = (s[i] * a0 - r[i] * ca).exquo(den)
        bi = (r[i] * cb - s[i] * b0).exquo(den)
        recovered.append((ai, bi))
        test((ai, bi) == (T[i + 2][2], T[i + 2][1]), "recovered helicities")
    mutation("reflected root", (a0 * cb) % b0 or (b0 * ca) % a0)
    mutation("rank one damage", (ab + u * v) != a0 * b0)
    mutation("damaged cubic row", ((r[4] + 1) * cb - s[4] * b0) % den)
    mutation("damaged quartic row", ((s[3] + 1) * a0 - r[3] * ca) % den)
    mutation("wrong charge", row([U.zero, 2 * b0, 2 * a0, U.zero], T[2]) != r[0])
    for i, j in product(range(7), repeat=2):
        z = T[i]
        y = T[j]
        test(
            row(z, y)
            == row([z[0], z[1] * 5, z[2] / 5, z[3]], [y[0], y[1] * 5, y[2] / 5, y[3]]),
            "scale ambiguity",
        )
    # At the last index the cubic row alone misses this polynomial shift
    old = T[6]
    new = [old[0], old[1] - b0 * u * v, old[2] + a0 * u * v, old[3]]
    test(
        row(T[2], new) == row(T[2], old) and row(T[3], new) != row(T[3], old),
        "sharp degree",
    )

    def rebuild(data):
        # Jacobi recursion inverts off-diagonal graphs without the H inverse formula.
        null = [U.zero] * 4
        curvature = []
        for n, (ai, bi) in enumerate(data, 2):
            temp = solve(curvature + [null], n)[1][n]
            fac = QQ(n * (n - 1) * (n + 1), 2)
            curvature.append(
                [U.zero, fac * (bi - temp[1]), fac * (ai - temp[2]), U.zero]
            )
        return solve(curvature, len(data) + 1)

    sol = rebuild(recovered)
    test(sol[1] == T, "trace-free Jacobi inverse")

    # Compare the entire determinant through degree ten and exhibit separation at eleven.
    def determinant_coeffs(graph):
        coeffs = {}
        for i, y in enumerate(graph, 1):
            for j, z in enumerate(graph, 1):
                if i + j > 10:
                    continue
                val = y[0] * z[3] - y[1] * z[2]
                for k, sign in [
                    ((0, i + j), 1),
                    ((i + j, 0), 1),
                    ((i, j), -1),
                    ((j, i), -1),
                ]:
                    coeffs[k] = coeffs.get(k, U.zero) + sign * val
        return coeffs

    tail = [(U.zero, U.zero)] * 2
    high = rebuild(recovered + tail)[1]
    other = rebuild(recovered[:-1] + [(new[2], new[1])] + tail)[1]
    test(
        determinant_coeffs(high) == determinant_coeffs(other), "sharp total degree ten"
    )
    test(row(high[3], high[6]) != row(other[3], other[6]), "degree eleven separates")
    return sol[0]


def sky_test(g, B, F):
    grad = Matrix(invariants(F, e, 0) + invariants(F, f, 1))
    print("gradient determinant", grad.det(), flush=True)
    test(grad.det() == -QQ(472392, 25), "Killing determinant")
    y, z = projected(B, F, e), projected(B, F, f)
    test(y[:2] == [-3 * a, -6 * c] and z[:2] == [-3 * b, -6 * d], "tidal entries")
    curv = [[U.zero, q, p, U.zero] for p, q in zip(y, z)]
    J, T = solve(curv)

    def product_at(r):
        return accum(
            [
                times([J[i][3], J[i][1], J[i][2], J[i][0]], J[r - i])
                for i in range(r + 1)
            ]
        )

    for r in range(7):
        m = part(g, r)
        test(
            product_at(r)
            == [
                restrict(m, f, e),
                restrict(m, f, f),
                restrict(m, e, e),
                restrict(m, e, f),
            ],
            "full Jacobi metric",
        )
        test(T[r][0] == T[r][3], "Lagrangian")
    test(
        T[4][0] == a * b * 6 / 5 and product_at(4)[0] == a * b * 2 / 5,
        "nonlinear coefficients",
    )
    test(gram(T) == J, "reconstructed Jacobi fields")
    old = J[4]
    J[4] = [U.zero, old[1], old[2], U.zero]
    mutation("delete mixed Jacobi term", product_at(4)[0] != a * b * 2 / 5)
    J[4] = old
    mutation(
        "swap Weyl sign", solve([[p, q, -r, s] for p, q, r, s in curv])[1][2] != T[2]
    )
    mutation("wrong affine normalization", T[2][2] * 8 != -a)
    mutation(
        "drop Jacobi curvature gradient",
        solve([curv[0], [U.zero] * 4] + curv[2:])[1][3] != T[3],
    )
    mutation("uncoupled graph", T[4][0] != 0)
    wrong = plus(short(g, 3), scalar(part(g, 4), -1))
    E2, B2, W2 = frame(wrong, 4)
    ric = trace(E2, B2, curl(W2, 4), 4)
    mutation("opposite quartic", not empty(ric))
    test(restrict(part(ric, 2), K, K) == 16 * a * b, "sign mutation coefficient")
    E3, B3, W3 = frame(short(g, 3), 4)
    off = trace(E3, B3, curl(W3, 4), 4)
    test(restrict(part(off, 2), K, K) == 8 * a * b, "remove quartic Ricci")
    mutation("zero quartic", not empty(off))
    mixed_check(g)


def mixed_check(g):
    global inputs
    backup = inputs
    mixed = part(g, 4)
    for one in [(a, U.zero), (U.zero, b)]:
        inputs = {2: one}
        y = metric
        for n in [2, 4]:
            E, B, W = frame(y, n)
            y = plus(y, fit(n, trace(E, B, curl(W, n), n)))
        mixed = plus(mixed, scalar(part(y, 4), -1))
    inputs = backup
    f = x[0] ** 4 + 2 * x[1] ** 4 + x[2] ** 4 + 2 * x[3] ** 4
    q = sum(x[i] * metric[i, j] * x[j] for i, j in V)
    hess = matrix(lambda i, j: dx(dx(f, i), j))
    formula = matrix(
        lambda i, j: (
            (
                24 * metric[i, j] * f
                - 3 * (dx(f, i) * dx(q, j) + dx(f, j) * dx(q, i))
                + 2 * q * hess[i, j]
            )
            / 60
        )
    )
    test(formula == mixed, "mixed fourth tensor")
    E, B, W = frame(plus(short(g, 4), scalar(mixed, -1)), 4)
    residual = trace(E, B, curl(W, 4), 4)
    test(residual == scalar(hess, QQ(2, 3)), "full polarization defect")
    mutation("remove only mixed piece", not empty(residual))
    # Normal principal block of the Gaussian constraint equations
    # spatial metric at the point is the identity over C
    H = Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]])

    def constraint(K):
        return [K[0, i] - (K.trace() if i == 0 else 0) for i in range(3)]

    cols = [
        H,
        Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
    ]
    test(
        H[0, 0] - H.trace() == -1 and Matrix([constraint(m) for m in cols]).det() == -1,
        "constraint principal block",
    )


if __name__ == "__main__":
    main()
