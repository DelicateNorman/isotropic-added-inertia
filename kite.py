"""Bounds on the full added-mass spectrum and reduced inertia of a kite."""

from flint import arb as R, arb_poly as P, ctx
from fractions import Fraction as Q
import argparse


def need(x):
    if not x:
        raise ArithmeticError("not certified")


def val(r):
    x = Q(r)
    return R(x.numerator) / x.denominator


def coefficients(h, t, N):
    c = t * (1 + h)
    a = (1 + h + c) / (2 + c)
    b = (1 + h - c) / (2 - c)
    g = 1 - (a + b) / 2
    w = (-c / 2).acos()

    def binomial(v):
        p = [R(1)]
        for j in range(N):
            p.append(p[-1] * ((j - v) / (j + 1)))
        return p

    p = binomial(g)
    C = P([x * (j * w).cos() for j, x in enumerate(p)])
    S = P([x * (j * w).sin() for j, x in enumerate(p)])
    D = P(binomial(a)) * P([(-1) ** j * x for j, x in enumerate(binomial(b))])
    D = D * (C * C + S * S)
    need(D[1].contains(0) and D[2].overlaps(-h))
    return [R(0), R(0), h] + [-D[j] / (j - 1) for j in range(3, N + 1)]


def bound(h, t, N):
    x = coefficients(h, t, N)
    E = (1 - sum((j - 1) ** 3 * v**2 for j, v in enumerate(x[2:], 2))).upper()
    need(E >= 0)
    E = E.min(R(1))

    def pad(a, b):
        return a.union(a + b)

    H = pad(1 + sum((j - 1) * v**2 for j, v in enumerate(x[2:], 2)), E / N**2)
    r = 2 * abs(h) / H
    dS = 6 * (N + 1) * E / N**3
    Y = P(x) * P(list(reversed(x)))
    v = [R(0)]
    for j in range(1, N + 1):
        d = (E / (N * max(1, N - j)) ** 3).sqrt()
        v.append(Y[N + j] + x[j] + R(0, d))
    S = pad(sum(j * u**2 for j, u in enumerate(v)), dS)
    L = v[1] + sum(j * v[j] * x[j + 1] for j in range(1, N)) + R(0, (dS * E).sqrt() / N)
    # Missing j=N term of the mixed moment also needs an enclosure.
    L += R(0, N * abs(v[N]) * (E / N**3).sqrt())
    return r, (S - L**2 / (H + 2 * h)) / H**2


def demo(N):
    target = R(5) / 8
    lo, hi = Q(".3879"), Q(".388")
    T = val("0.54")
    need(bound(-val(lo), T, N)[0] < target < bound(-val(hi), T, N)[0])

    def cover(lo, hi, sign, t, good):
        stack = [(lo, hi, 0)]
        done = matched = 0
        while stack:
            lower_edge, u, d = stack.pop()
            r, y = bound(sign * val(lower_edge).union(val(u)), t, N)
            if (r < target or r > target) and not good:
                done += 1
                continue
            if y > val(".3135") if good else y < val(".312"):
                done += 1
                matched += 1
                continue
            need(d < 28 and done < 20000)
            mid = (lower_edge + u) / 2
            stack.extend([(lower_edge, mid, d + 1), (mid, u, d + 1)])
        print(
            "partition",
            sign,
            t.str(6),
            "boxes",
            done,
            "inertia tests",
            matched,
            flush=True,
        )
        return done

    cover(lo, hi, -1, T, True)
    for t in (R(0), R(1)):
        for sign in (-1, 1):
            cover(Q(5, 16), Q(5, 8), sign, t, False)


def exclude(left, right, threshold, N, limit):
    need(0 <= left <= right < 1 and threshold > 0)
    a, b, y = map(val, (left, right, threshold))
    boxes = 0
    for sign in (-1, 1):
        cells = [(left / 2, right, Q(0), Q(1))]
        while cells:
            lower_edge, u, p, q = cells.pop()
            boxes += 1
            need(boxes <= limit)
            r, s = bound(sign * val(lower_edge).union(val(u)), val(p).union(val(q)), N)
            if r < a or r > b or s < y:
                continue
            need(max(u - lower_edge, q - p) > Q(1, 2**32))
            if 4 * (u - lower_edge) > q - p:
                mid = (lower_edge + u) / 2
                cells.extend([(lower_edge, mid, p, q), (mid, u, p, q)])
            else:
                mid = (p + q) / 2
                cells.extend([(lower_edge, u, p, mid), (lower_edge, u, mid, q)])
    print("comparison family excluded", boxes, "boxes examined")


def candidate(coeffs):
    from flint import acb as C, acb_poly

    x = [C(0), C(0)] + [C(val(u), val(v)) for u, v in coeffs]
    m = len(x) - 1
    D = acb_poly([C(1), C(0)] + [(1 - j) * x[j] for j in range(2, m + 1)])
    A = acb_poly([(1 - j) * D[j] for j in range(m + 1)])
    stack = [(Q(0), Q(2))]
    count = 0
    while stack:
        lower_edge, r = stack.pop()
        z = C(0, R.pi() * val(lower_edge).union(val(r))).exp()
        v = (A(z) * D(z).conjugate()).real
        count += 1
        if v > 0:
            continue
        need(not v < 0 and r - lower_edge > Q(1, 2**28) and count < 50000)
        mid = (lower_edge + r) / 2
        stack.extend([(lower_edge, mid), (mid, r)])
    H = 1 + sum((j - 1) * abs(x[j]) ** 2 for j in range(2, m + 1))
    y = [C(0)] + [
        x[j] + sum(x[i].conjugate() * x[i + j] for i in range(2, m - j + 1))
        for j in range(1, m + 1)
    ]
    S = sum(j * abs(y[j]) ** 2 for j in range(1, m + 1))
    L = y[1] + sum(j * y[j].conjugate() * x[j + 1] for j in range(1, m))
    h = x[2]
    delta = H**2 - 4 * abs(h) ** 2
    need(delta > 0)
    loss = (H * abs(L) ** 2 - 2 * (h.conjugate() * L**2).real) / delta
    return 2 * abs(h) / H, (S - loss) / H**2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=96)
    parser.add_argument("--bits", type=int, default=144)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--coeff", action="append", nargs=2, metavar=("REAL", "IMAG"))
    parser.add_argument("--exclude", nargs=3, type=Q, metavar=("LO", "HI", "Y"))
    args = parser.parse_args()
    try:
        need(args.bits >= 80 and args.modes >= 8)
        ctx.prec = args.bits
        if not (args.coeff or args.exclude):
            demo(args.modes)
        if args.coeff:
            r, y = candidate(args.coeff)
            print("candidate: anisotropy", r, "inertia", y, flush=True)
            if args.exclude:
                a, b, k = map(val, args.exclude)
                need(a <= r and r <= b and k < y)
        if args.exclude:
            exclude(*args.exclude, args.modes, args.limit)
            if args.coeff:
                print("strict counterexample certified")
    except (ArithmeticError, ValueError) as err:
        parser.exit(1, f"No certificate: {err}\n")


if __name__ == "__main__":
    main()
