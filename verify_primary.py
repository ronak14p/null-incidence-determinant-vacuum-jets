"""Sparse homogeneous reconstruction in normal null coordinates. Python 3.11+."""

from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement
import json, sys

D = range(4)
L = list(combinations_with_replacement(D, 2))
P = list(combinations(D, 2))
X = [16**i for i in D]
s = [1, -1, -1, 1]


def dual(i):
    return 3 - i


def exp(a, i):
    return a // X[i] % 16


def deg(a):
    return sum(exp(a, i) for i in D)


def terms(n):
    return [sum(X[i] for i in m) for m in combinations_with_replacement(D, n)]


ok = 0
bad = []


def check(x, label):
    global ok
    if not x:
        raise ArithmeticError(label)
    ok += 1


def reject(name, residual):
    if not residual:
        raise ArithmeticError("survived " + name)
    bad.append(name)


def inc(a, m, c):
    if c:
        x = a.get(m, 0) + c
        if x:
            a[m] = x
        elif m in a:
            del a[m]


def add(*ps):
    a = {}
    for p in ps:
        for k, v in p.items():
            inc(a, k, v)
    return a


def sc(p, c):
    return {k: c * v for k, v in p.items()} if c else {}


def sub(p, q):
    return add(p, sc(q, -1))


def diff(p, i):
    return {k - X[i]: v * exp(k, i) for k, v in p.items() if exp(k, i)}


def cut(p, n):
    return {m: v for m, v in p.items() if deg(m) <= n}


def part(p, n):
    return {m: v for m, v in p.items() if deg(m) == n}


def mul(p, q, maxd=6):
    z = {}
    if p and q:
        parts = [[] for _ in range(maxd + 1)]
        for j, v in q.items():
            d = deg(j)
            if d <= maxd:
                parts[d].append((j, v))
        for i, u in p.items():
            for d in range(maxd + 1 - deg(i)):
                for j, v in parts[d]:
                    inc(z, i + j, u * v)
    return z


def unit(c=1):
    return {0: Q(c)} if c else {}


def mat(f):
    return [[f(i, j) for j in D] for i in D]


def mm(a, b, n=6):
    return mat(lambda i, j: add(*(mul(a[i][k], b[k][j], n) for k in D)))


def ma(a, b, t=1):
    return mat(lambda i, j: add(a[i][j], sc(b[i][j], t)))


def trans(a):
    return mat(lambda i, j: a[j][i])


def dm(a, k):
    return mat(lambda i, j: diff(a[i][j], k))


def flat(a):
    return all(not x for row in a for x in row)


def trim(a, n):
    return mat(lambda i, j: cut(a[i][j], n))


def eye(i, j):
    return unit(i == j)


Id = mat(eye)
eta = mat(lambda i, j: unit(s[i] * (i + j == 3)))
# sky index = u exponent + 16 v exponent
A = {0: 1, 4: 1}
B = {0: 1, 64: 2}
C = {0: 1, 18: 1}
F = {81: 1, 33: 1}
free = {2: (A, B), 3: (C, F)}


def restrict(m):
    return exp(m, 2) + 16 * exp(m, 1) + 17 * exp(m, 3)


def cone(i, j, w):
    # e=(0,1,0,u), f=-(0,0,1,v)
    if i in (w, 3) and j in (w, 3):
        return ((i == 3) + (j == 3)) * (1 if w == 1 else 16)


def linear(n, source, report=True):
    cols = [(i, j, m) for i, j in L for m in terms(n)]
    rows = {}

    def put(r, c, v):
        if v:
            inc(rows.setdefault(r, {}), c, Q(v))

    for c, (i, j, m) in enumerate(cols):
        for a, b in {(i, j), (j, i)}:
            put(("g", a, m + X[b]), c, 1)
            for w in (1, 2):
                d = cone(a, b, w)
                if d != None:
                    put(("h", w, restrict(m) + d), c, 1)

            # 2 Ric_uv = d_u div h_v + d_v div h_u - wave h_uv - d_uv trace
            def dd(u, v, r, t, k):
                if u <= v:
                    put(
                        ("r", u, v, m - X[r] - X[t]),
                        c,
                        k * exp(m, r) * (exp(m, t) - (r == t)),
                    )

            for u in D:
                dd(u, b, u, dual(a), s[a])
                dd(b, u, u, dual(a), s[a])
                dd(a, b, u, dual(u), -s[u])
            if a + b == 3:
                for u, v in L:
                    dd(u, v, u, v, -s[a])
    for i, j in L:
        for m, x in part(source[i][j], n - 2).items():
            put(("r", i, j, m), -1, -2 * x)
    for w, p in enumerate(free.get(n, ({}, {})), 1):
        for k, v in p.items():
            put(("h", w, k), -1, v)
    piv = {}
    for row in sorted(rows.values(), key=len):
        while row:
            c = max(row)
            if c < 0:
                raise ArithmeticError("inconsistent augmented system")
            q = row.pop(c)
            if c not in piv:
                piv[c] = {j: v / q for j, v in row.items()}
                break
            for j, x in piv[c].items():
                inc(row, j, -q * x)
    check(len(piv) == len(cols), "rank")
    if report:
        print("degree", n, "rank", len(piv), "rows", len(rows), flush=True)
    values = {-1: Q(-1)}
    out = mat(lambda i, j: {})
    for k, (i, j, m) in enumerate(cols):
        y = values[k] = -sum(x * values[l] for l, x in piv[k].items())
        if y:
            out[i][j][m] = out[j][i][m] = y
    return out


def geometry(g, n):
    h = ma(mm(eta, g), Id, -1)
    inv = Id
    for r in range(n // 2):
        inv = ma(Id, mm(h, inv, n), -1)
    inv = mm(inv, eta, n)
    dg = [dm(g, i) for i in D]
    G = [
        mm(
            inv,
            mat(
                lambda a, b: sc(
                    add(dg[i][a][b], dg[b][a][i], sc(dg[a][i][b], -1)), Q(1, 2)
                )
            ),
            n - 1,
        )
        for i in D
    ]
    R = {}
    for i, j in P:
        r = ma(
            ma(dm(G[j], i), dm(G[i], j), -1),
            ma(mm(G[i], G[j], n - 2), mm(G[j], G[i], n - 2), -1),
        )
        R[i, j] = r
        R[j, i] = ma(mat(lambda a, b: {}), r, -1)
    ric = mat(lambda a, b: add(*(R[i, b][i][a] for i in D if i != b)))
    return ric, R, G, inv


def sky(p):
    q = {}
    for m, x in p.items():
        inc(q, restrict(m), x)
    return q


def screen(g, n, w, z):
    a = {}
    for i, j in product((w, 3), (z, 3)):
        d = (i == 3) * (1 if w == 1 else 16) + (j == 3) * (1 if z == 1 else 16)
        for l, x in sky(part(g[i][j], n)).items():
            inc(a, l + d, x if w == z else -x)
    return a


def ray2(a, b):
    return add(*(sc({i + j: y for j, y in b.items()}, x) for i, x in a.items()))


def save(g):
    return [
        [i, j, *[exp(m, k) for k in D], str(x)]
        for i, j in L
        for m, x in sorted(g[i][j].items())
    ]


def main():
    g = eta
    for n in range(2, 7):
        g = ma(g, linear(n, geometry(g, n)[0]))
        for i in D:
            check(
                not add(*(mul(g[i][j], {X[j]: 1}, 7) for j in D), {X[3 - i]: -s[i]}),
                "normal",
            )
        for w, p in enumerate(free.get(n, ({}, {})), 1):
            check(screen(g, n, w, w) == p, "input")
    r, R, G, inv = geometry(g, 6)
    check(flat(r), "Ricci")
    check(screen(g, 4, 1, 2) == sc(ray2(A, B), Q(2, 5)), "mixed")
    print("terms", len(save(g)), flush=True)
    if "--write" in sys.argv:
        with open("jet.json", "w") as file:
            json.dump(save(g), file, separators=(",", ":"))
    with open("jet.json") as file:
        check(json.load(file) == save(g), "fixture")
    audit(g, r, R, G, inv)
    basis_polarization()
    print("PASS", ok, "checks, rejected", len(bad), bad)


def determinant(m):
    if not m:
        return 1
    return sum(
        (-1) ** i * v * determinant([r[:i] + r[i + 1 :] for r in m[1:]])
        for i, v in enumerate(m[0])
    )


def invariants(p, dp):
    a, b, c, d, e = [p.get(i, 0) * Q(1, t) for i, t in enumerate((1, 4, 6, 4, 1))]
    M = [[a, b, c], [b, c, d], [c, d, e]]
    I = a * e - 4 * b * d + 3 * c * c
    J = determinant(M)
    gradients = [[], []]
    for q in dp:
        f, h, l, m, r = [q.get(i, 0) * Q(1, t) for i, t in enumerate((1, 4, 6, 4, 1))]
        T = [[f, h, l], [h, l, m], [l, m, r]]
        gradients[0].append(a * r + e * f - 4 * (b * m + d * h) + 6 * c * l)
        gradients[1].append(
            sum(determinant(M[:i] + [T[i]] + M[i + 1 :]) for i in range(3))
        )
    return I, J, I**3 - 27 * J**2, gradients


def quartic(R, w):
    # R(e,k,e,k) & its four derivatives at the vertex
    k = (0, 16, 1, 17)
    y = [{} for _ in range(5)]
    for i, j, a, b in product((w, 3), D, (w, 3), D):
        if a == b:
            continue
        p = R[a, b][3 - i][j]
        r = k[j] + k[b] + cone(i, a, w)
        for l, m in enumerate([0] + X):
            inc(y[l], r, s[i] * p.get(m, 0))
    t = 1 if w == 1 else 16
    check(all(m % t == 0 and m // t <= 4 for q in y for m in q), "Weyl sky descent")
    return [{m // t: v for m, v in q.items()} for q in y]


def rotate(g, G):
    # algebraic square root tetrad and connection acting on Lorentz vectors
    h = ma(mm(eta, g), Id, -1)
    h2 = mm(h, h)
    h3 = mm(h, h2)
    E = ma(ma(ma(Id, h, Q(1, 2)), h2, Q(-1, 8)), h3, Q(1, 16))
    Ei = ma(ma(ma(Id, h, Q(-1, 2)), h2, Q(3, 8)), h3, Q(-5, 16))
    check(flat(ma(mm(mm(trans(E), eta), E), g, -1)), "tetrad")
    check(flat(ma(mm(E, Ei), Id, -1)), "inverse tetrad")
    W = []
    for i in D:
        w = mm(ma(mm(E, G[i], 5), dm(E, i), -1), Ei, 5)
        W.append(w)
        check(flat(ma(mm(eta, w), mm(trans(w), eta))), "so(2,2)")
        check(
            flat(ma(ma(dm(E, i), mm(w, E, 5)), mm(E, G[i], 5), -1)), "tetrad postulate"
        )
        # vector representation = spin tensor spin prime, via partial traces
        for a, b in product(D, D):
            plus = add(*(w[2 * (a // 2) + p][2 * (b // 2) + p] for p in (0, 1)))
            minus = add(*(w[2 * p + a % 2][2 * p + b % 2] for p in (0, 1)))
            check(
                sc(w[a][b], 2)
                == add(sc(plus, a % 2 == b % 2), sc(minus, a // 2 == b // 2)),
                "spin split",
            )
    reject(
        "connection sign",
        not flat(ma(ma(dm(E, 0), mm(W[0], E, 5), -1), mm(E, G[0], 5), -1)),
    )
    return W


def bianchi(R, G):
    for i, j, k in combinations(D, 3):
        d = mat(lambda a, b: {})
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            r = R[b, c]
            d = ma(d, ma(dm(r, a), ma(mm(G[a], r, 3), mm(r, G[a], 3), -1)))
        check(flat(d), "second Bianchi")
        for a in D:
            check(not add(R[i, j][a][k], R[j, k][a][i], R[k, i][a][j]), "first Bianchi")
    # differential Bianchi of a damaged curvature with the same connection
    damaged = ma(R[1, 2], mat(lambda a, b: {X[0]: 1} if (a, b) == (1, 2) else {}))
    residue = mat(lambda i, j: {})
    for i, r in [(0, damaged), (1, R[2, 0]), (2, R[0, 1])]:
        residue = ma(residue, ma(dm(r, i), ma(mm(G[i], r, 3), mm(r, G[i], 3), -1)))
    reject("differential Bianchi", not flat(residue))
    reject("cyclic curvature", add(R[0, 1][0][2], R[1, 2][0][0], R[2, 0][0][1], unit()))


def prod2(x, y):
    return [
        add(*(ray2(x[2 * i + k], y[2 * k + j]) for k in range(2)))
        for i, j in product(range(2), repeat=2)
    ]


def invseries(x):
    y = [x[0]]
    for n in range(1, len(x)):
        z = [prod2(x[i], y[n - i]) for i in range(1, n + 1)]
        y.append([sc(add(*q), -1) for q in zip(*z)])
    return y


def swap(x, back=False):
    z = invseries(x)
    return invseries(
        z[:2]
        + [
            [sc(p, 1 - i if back else Q(1, 1 - i)) for p in z[i]]
            for i in range(2, len(z))
        ]
    )


def cross(x, y):
    return add(ray2(x[1], y[2]), ray2(x[2], y[1]))


def decode(T):
    # data are just the two mixed rows, plus calibration of A(0)
    r = [[cross(T[i], T[j]) for j in range(2, 7)] for i in (2, 3)]
    ab = sc(r[0][0], Q(1, 2))
    a = {i: -x / ab[0] for i, x in ab.items() if i < 16}
    b = {i: -x for i, x in ab.items() if i % 16 == 0}
    check(ray2(a, b) == ab, "leading calibration")

    # solve C,D from sum B*C+A*D and product C*D by a square root in Q[u,v].
    def root(p):
        z = {}
        while p:
            k = max(p)
            if not z:
                import math

                c = Q(math.isqrt(p[k].numerator), math.isqrt(p[k].denominator))
                m = k // 2
                check(k == 2 * m and c * c == p[k], "square lead")
            else:
                m = k - max(z)
                c = p[k] / (2 * z[max(z)])
                check(m >= 0 and m not in z, "square division")
            p = sub(p, add(sc(ray2(z, {m: c}), 2), {2 * m: c * c}))
            z[m] = c
        return z

    def div(p, q):
        z = {}
        while p:
            k = max(p)
            m = k - max(q)
            if m < 0 or m % 16 + max(q) % 16 >= 16:
                return None
            c = p[k] / q[max(q)]
            z[m] = c
            p = sub(p, ray2({m: c}, q))
        return z

    h = r[0][1]
    d = root(sub(ray2(h, h), sc(ray2(ab, r[1][1]), 2)))
    choices = [
        (div(sc(add(h, sc(d, e)), Q(1, 2)), b), div(sc(sub(h, sc(d, e)), Q(1, 2)), a))
        for e in [1, -1]
    ]
    valid = [p for p in choices if None not in p]
    check(len(valid) == 1, "one regular root")
    reject("rational helicity swap", len(valid) != len(choices))
    c, f = valid[0]
    det = sub(ray2(b, c), ray2(a, f))
    for j in range(5):
        q = div(sub(ray2(c, r[0][j]), ray2(a, r[1][j])), det)
        z = div(sub(ray2(b, r[1][j]), ray2(f, r[0][j])), det)
        check((q, z) == (T[j + 2][2], T[j + 2][1]), "scalar inverse")
    reject(
        "row corruption",
        div(add(ray2(c, r[0][4]), sc(ray2(a, r[1][4]), -1), unit()), det) == None,
    )
    reject("rank one first row", sub(ray2(a, b), add(ab, {17: 1})))


def optical(g):
    H = [
        [screen(g, i, 1, 2), screen(g, i, 2, 2), screen(g, i, 1, 1), screen(g, i, 2, 1)]
        for i in range(7)
    ]
    T = swap(H)
    check(swap(T, True) == H, "inverse graph")
    check(
        T[2] == [{}, sc(B, -1), sc(A, -1), {}]
        and T[3] == [{}, sc(F, Q(-1, 2)), sc(C, Q(-1, 2)), {}],
        "low graph",
    )
    check(T[4][0] == sc(ray2(A, B), Q(6, 5)), "forced diagonal")
    check(all(z == w for z, x, y, w in T), "Lagrangian")
    decode(T)
    rebuilt = T[:2]

    def nullric(h):
        # L=H^{-1} t H', -(t^2 Ric_kk)=tr((Euler+1)L/2+L^2/4)
        n = len(h) - 1
        y = invseries(h)
        l = [[{}] * 4]
        for j in range(1, n + 1):
            z = [prod2(y[j - k], [sc(p, k) for p in h[k]]) for k in range(1, j + 1)]
            l.append([add(*q) for q in zip(*z)])
        r = sc(add(l[n][0], l[n][3]), Q(n + 1, 2))
        for j in range(1, n):
            a = prod2(l[j], l[n - j])
            r = add(r, sc(add(a[0], a[3]), Q(1, 4)))
        return r

    for n in range(2, 7):
        raw = rebuilt + [[{}, T[n][1], T[n][2], {}]]
        diagonal = sc(nullric(swap(raw, True)), Q(1, n * (n + 1) * (n - 1)))
        rebuilt.append([diagonal, T[n][1], T[n][2], diagonal])
        check(not nullric(H[: n + 1]) and rebuilt[n] == T[n], "diagonal solve")
    reject("optical trace", nullric(swap(T[:4] + [[{}, T[4][1], T[4][2], {}]], True)))
    U = [[d, sc(b, Q(1, 3)), sc(a, 3), d] for d, b, a, _ in T]
    for i, j in product(range(2, 7), repeat=2):
        check(cross(T[i], T[j]) == cross(U[i], U[j]), "scalar orbit")
    reject(
        "graph diagonal deletion",
        sub(swap(T[:4] + [[{}, T[4][1], T[4][2], {}]] + T[5:], True)[4][0], H[4][0]),
    )
    reject(
        "chirality sign",
        sub(cross(T[2], T[2]), cross([{}, B, sc(A, -1), {}], [{}, B, sc(A, -1), {}])),
    )
    reject("chart weight", any(m % 16 > 4 for m in add(T[2][2], {5: 1})))
    # null Ricci from the full coordinate curvature after removing all degree-four terms
    wrong = mat(lambda i, j: sub(g[i][j], part(g[i][j], 4)))
    err = geometry(wrong, 4)[0]
    k = (0, 16, 1, 17)
    y = add(
        *(ray2(sky(part(err[i][j], 2)), {k[i] + k[j]: 1}) for i, j in product(D, D))
    )
    check(y == sc(ray2(A, B), 8), "mixed Ricci residual")
    reject("no quartic metric", y)


def polarized(g):
    global free
    saved = free
    pieces = []
    for t in [0, 1]:
        free = {2: (A, {}) if t == 0 else ({}, B)}
        h = eta
        for i in [2, 3, 4]:
            h = ma(h, linear(i, geometry(h, i)[0]))
        check(flat(geometry(h, 4)[0]), "one-sided Ricci")
        pieces.append(mat(lambda i, j: part(h[i][j], 4)))
    free = saved
    mixed = ma(mat(lambda i, j: part(g[i][j], 4)), ma(*pieces), -1)
    f = {4 * X[i]: Q(1 + i % 2) for i in D}
    x = [{X[3 - i]: s[i]} for i in D]
    q = {X[0] + X[3]: 2, X[1] + X[2]: -2}

    def ansatz(i, j):
        return add(
            sc(mul(eta[i][j], f), Q(2, 5)),
            sc(add(mul(x[i], diff(f, j)), mul(x[j], diff(f, i))), Q(-1, 10)),
            sc(mul(q, diff(diff(f, i), j)), Q(1, 30)),
        )

    check(mixed == mat(ansatz), "bilinear tensor")
    residue = geometry(ma(g, mixed, -1), 4)[0]
    reject("delete only polarization", not flat(residue))
    check(
        residue == mat(lambda i, j: sc(diff(diff(f, i), j), Q(2, 3))),
        "full polarized Ricci",
    )


def audit(g, r, R, G, inv):
    check(flat(ma(mm(g, inv), Id, -1)), "inverse")
    rotate(g, G)
    bianchi(R, G)
    # vanishing through degree four implies contracted identity through degree three
    check(all(not diff(r[i][j], k) for i, j, k in product(D, repeat=3)), "contracted")
    gradients = []
    for w, base in [(1, A), (2, {0: 1, 4: 2})]:
        p, *q = quartic(R, w)
        check(p == sc(base, -3), "quartic")
        i, j, d, y = invariants(p, q)
        check(d != 0 and p, "Petrov I")
        gradients += y
        print("I J Delta", i, j, d, "gradients", [[str(v) for v in z] for z in y])
        reject("repeated roots " + str(w), invariants({2: 6}, q)[2] == 0)
    print("Killing determinant", determinant(gradients))
    check(determinant(gradients) != 0, "no translations")
    reject("gradient collapse", not determinant(gradients[:3] + [gradients[0]]))
    optical(g)
    polarized(g)


def basis_polarization():
    """Fourth powers at five distinct slopes are a basis of binary quartics.
    Test the full 5 by 5 bilinear tensor, not just the sample pair."""
    from math import comb

    global free
    hold = free

    def lift(alpha, beta):
        free[2] = (alpha, beta)
        h = ma(eta, linear(2, geometry(eta, 2)[0], False))
        return linear(4, geometry(h, 4)[0], False)

    free = {}
    slopes = range(-2, 3)

    def power(r, m):
        return {m * i: Q(comb(4, i) * r**i) for i in range(5) if r**i}

    left = {r: lift(power(r, 1), {}) for r in slopes}
    right = {r: lift({}, power(r, 16)) for r in slopes}
    for r, z in product(slopes, repeat=2):
        h = ma(lift(power(r, 1), power(z, 16)), ma(left[r], right[z]), -1)
        ell = [1, z, r, r * z]
        linear_form = {X[i]: Q(ell[i]) for i in D if ell[i]}
        y = mul(linear_form, linear_form)
        y3 = mul(y, linear_form)
        y4 = mul(y, y)
        coords = [{X[3 - i]: s[i]} for i in D]
        square = {X[0] + X[3]: 2, X[1] + X[2]: -2}

        def formula(i, j):
            return sc(
                add(
                    mul(eta[i][j], y4),
                    sc(mul(coords[i], y3), -ell[j]),
                    sc(mul(coords[j], y3), -ell[i]),
                    sc(mul(square, y), ell[i] * ell[j]),
                ),
                Q(2, 5),
            )

        check(mat(formula) == h, "basis polarization")
        defect = geometry(ma(eta, h, -1), 4)[0]
        check(
            defect == mat(lambda i, j: sc(y, 8 * ell[i] * ell[j])), "basis Ricci defect"
        )
    free = hold
    print("all 25 quartic basis pairs passed")


if __name__ == "__main__":
    main()
