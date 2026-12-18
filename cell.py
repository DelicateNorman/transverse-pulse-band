"""Enclose a single crossing on three active sites with two receiving sites.
Scaled time t runs from -k/2 to k/2. State ordering is (u,4u') at each site.
"""

from flint import arb as A, arb_mat as M, arb_series as series, ctx

ctx.prec = 160
order = 32
ctx.cap = order + 2
steps = 208


def generator(t, k):
    out = [M(10, 10) for _ in range(order)]
    for i in range(5):
        out[0][2 * i, 2 * i + 1] = A(1) / 4
    for i in range(1, 4):
        w = series([2 * (t - (i - 2) * k), 2]).exp()
        a = 4 * w / (1 + w) ** 2 + 1 / k.sinh() ** 2
        for j in range(order):
            out[j][2 * i + 1, 2 * i] = -16 * a[j]
            out[j][2 * i - 1, 2 * i] = 4 * a[j]
            out[j][2 * i + 3, 2 * i] = 4 * a[j]
    return out


def interval(k):
    if not (k >= A("12.89") and k <= 13):
        raise ValueError("outside checked parameter range")
    h = k / steps
    eye = M([[int(i == j) for j in range(10)] for i in range(10)])
    ratio = 4 * h
    rem = 700 * ratio ** (order + 1) / (1 - ratio)
    err = M([[A(0, rem.upper()) for j in range(10)] for i in range(10)])
    T = eye
    for i in range(steps):
        H = generator(h * i - k / 2, k)
        F = [eye]
        for n in range(order):
            a = M(10, 10)
            for j in range(n + 1):
                a += H[j] * F[n - j]
            F.append(a / (n + 1))
        Astep = F[-1]
        for p in F[-2::-1]:
            Astep = Astep * h + p
        T = (Astep + err) * T
    return T


def sub(A0, rows, J):
    return M([[A0[i, j] for j in J] for i in rows])


def block(T):
    # Output sites -3,...,1 (before comparing to corresponding input sites).
    full = M(
        [
            [T[i, j] * A(16) ** (i // 2 - 1 - j // 2) for j in range(10)]
            for i in range(10)
        ]
    )
    for rows, J, cap in [
        ([6, 7], [4, 5], "1.30"),
        ([6, 7], [0, 1, 2, 3, 6, 7, 8, 9], "0.28"),
        ([0, 1, 2, 3, 4, 5, 8, 9], [4, 5], "0.50"),
        ([0, 1, 2, 3, 4, 5, 8, 9], [0, 1, 2, 3, 6, 7, 8, 9], "0.28"),
    ]:
        for i in rows:
            if not sum(abs(full[i, j]) for j in J) < A(cap):
                raise ArithmeticError("block norm exceeds allowance")
    return sub(full, range(2, 10), range(8))


def schur(B, mu):
    c = [4, 5]
    o = [0, 1, 2, 3, 6, 7]
    if not abs(mu) > 1:
        raise ValueError("outside resolvent")
    C = sub(B, c, c)
    Y = sub(B, o, o)
    for j in range(2):
        C[j, j] -= mu
    for j in range(6):
        Y[j, j] -= mu
    F = C - sub(B, c, o) * Y.solve(sub(B, o, c))
    for i in range(2):
        for j in range(2):
            F[i, j] += A(0, A("1e-6"))
    return F.det()


def check(T):
    # Analyze det(I-zB), not det(zI-B).
    B = block(T)
    f = B.charpoly().coeffs()[::-1]
    a, b = f[1:3]
    rem = sum(abs(x) for x in f[3:])
    gap = 1 + b - a
    if not (
        a > 0
        and 0 < b < 1
        and a * a > 4 * b
        and abs(gap) > A("0.000060")
        and rem < A("1e-7")
    ):
        raise ArithmeticError("insufficient unit-circle separation")
    print("a b tail gap", *(v.str(11) for v in [a, b, rem, gap]), flush=True)
    return int(gap < 0), B


def certify(k, n_expected, lo=None, hi=None):
    if n_expected not in (0, 1):
        raise ValueError("expected count must be zero or one")
    print("kappa", k, flush=True)
    n, B = check(interval(A(k)))
    print("exterior count", n, flush=True)
    if n != n_expected:
        raise ArithmeticError("wrong exterior count")
    if lo is not None or hi is not None:
        if not (n == 1 and lo and hi and A(lo) < A(hi) < -1):
            raise ValueError("bad exterior bracket")
        x, y = schur(B, A(lo)), schur(B, A(hi))
        print(lo, x, hi, y, flush=True)
        if not x > 0 > y:
            raise ArithmeticError("bracket failed")
    return B


if __name__ == "__main__":
    import sys

    if len(sys.argv) in (3, 5):
        certify(sys.argv[1], int(sys.argv[2]), *sys.argv[3:])
        sys.exit(0)
    if len(sys.argv) != 1:
        sys.exit("usage: python cell.py [kappa expected_count [left right]]")
    for k, lo, hi in [
        ("12.91", None, None),
        ("12.911", "-1.0003", "-1.00001"),
        ("13", "-1.018", "-1.017"),
    ]:
        B = certify(k, int(lo is not None), lo, hi)
    for x, y in [("-1.04", "-1.03"), ("-1.016", "-1.015"), ("-1.003", "-1.002")]:
        if schur(B, A(x)) > 0 > schur(B, A(y)):
            raise RuntimeError("false bracket passed")
        print("rejected inaccurate bracket", x, y)
    for k in ("12.5", "13.1"):
        try:
            interval(A(k))
        except ValueError:
            print("rejected out of range", k)
        else:
            raise RuntimeError("range check failed")
