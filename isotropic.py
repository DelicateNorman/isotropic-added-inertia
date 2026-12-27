"""Exact inequalities for the isotropic planar inertia theorem."""

from fractions import Fraction as Q

N = 375
L = Q(37, 100)


def check(x):
    if not x:
        raise ArithmeticError("uncertified")


def triangle():
    p = Q(2, 3)
    t = [Q(0)] * (N + 4)
    moment = [Q(0)] * (N + 4)
    g = mass = Q(0)
    for k in range(1, N // 3 + 2):
        n = 3 * k
        t[n] = p / (n - 1)
        g += k * p
        moment[n] = g / (n - 1)
        if n <= N:
            mass += p
        p *= Q(3 * k - 2, 3 * k + 3)
    ids = range(3, N + 1, 3)
    tail = t[N + 3]
    check(sum(t[i] for i in ids) + (1 - mass) / (N + 2) < L)
    d = sum((i - 1) * t[i] ** 2 for i in ids)
    overhead = tail * (1 - mass)
    low = high = Q(0)
    for i in ids:
        u = t[i] + sum(t[j] * t[i + j] for j in range(3, N - i + 1, 3))
        low += i * u**2
        high += i * (u + L * tail) ** 2
    high += (1 + L) ** 2 * Q(3, 2) * overhead
    check(
        low / (1 + d + overhead) ** 2 > Q(".23508")
        and high / (1 + d) ** 2 < Q(".23509")
    )
    check(2 * low / (1 + d + overhead) > Q(".575") and 2 * high / (1 + d) < Q(".577"))
    print(
        "triangle",
        float(d),
        float(d + overhead),
        float(low / (1 + d + overhead) ** 2),
        float(high / (1 + d) ** 2),
    )
    return t, moment


def far(r, lower, upper):
    check(r * r >= Q(".078") * (1 - Q(8, 9) * (1 - upper)))
    lam = Q(".576")

    def ratio(n):
        if n % 3:
            return Q(3, 4)
        return Q((n - 2) * (n - 1), (n + 3) * (n + 2))

    def cost(n):
        if n == 3:
            return (3 - 2 * lam + Q(3, 45)) / 8
        a = n - lam * (n - 1) + 2 * r * n + (Q(1, 3) + r) ** 2 * (n - 3)
        a += 15 if n == 6 else 0
        a += ((n + 3) * ratio(n) + (n / ratio(n - 3) if n >= 7 else 0)) / 3
        return a / (n - 1) ** 3

    z = [Q(0)] * 63
    front = Q(4, 60**2)
    total = front
    for n in reversed(range(3, 61)):
        f = Q(n * n, 4 * (n - 1))
        z[n] = max(Q(0), (cost(n) - total - (f - 1) * (z[n + 1] + z[n + 2])) / f)
        total += z[n]
    for n in range(3, 61):
        f = Q(n * n, 4 * (n - 1))
        check(front + f * sum(z[n : n + 3]) + sum(z[n + 3 :]) >= cost(n))
    h = total - z[3] * lower
    margin = lam - lam**2 / (4 * Q(".23508")) - h
    check(margin > Q(".00005"))
    print(
        "far",
        lower,
        upper,
        "sum",
        float(total),
        "first",
        float(z[3]),
        "margin",
        float(margin),
    )


def near(t, moment):
    e = Q(".02")
    K = 18
    A = moment.copy()
    B = moment.copy()
    A[3] = 0
    B[3] = Q(1, 5)
    for n in range(4, 25):
        if n == 6:
            A[n], B[n] = Q(2, 45), Q(4, 45)
            continue
        R = Q(2) + sum((i - 1) * (i - 2) * (t[i] + e * B[i]) for i in range(3, n - 2))
        f = (n - 5) * (n - 4)
        a = (R + f * A[n - 3]) / (n * (n - 1))
        b = (R + f * (B[n - 3] + Q(".51") * t[n - 3])) / (n * (n - 1))
        if n % 3:
            A[n] = a
            B[n] = b
        else:
            A[n] = min(A[n], a)
            B[n] = min(B[n], b)
    # n=4,5 have no previous term; force rational operations.
    check(all(isinstance(x, (int, Q)) for x in A + B))
    eta = Q(8, 9) + 2 * sum((i - 1) ** 3 * t[i] * B[i] for i in range(4, K))
    var = e * sum(i * A[i] ** 2 for i in range(4, K))
    var += Q(K, (K - 1) ** 3) * eta
    # sum_{k>125} (3k) t_(3k) A_(3k) <= (1/2) sum k^(-7/3)
    tail = Q(1, 2) * Q(3, 4) / 625
    var += 2 * (sum(i * t[i] * B[i] for i in range(K, N + 1, 3)) + tail)
    v = [i * (t[i] + L * t[i + 3]) for i in range(N + 1)]
    lin = Q(0)
    for i in range(6, N + 1, 3):
        g = (
            v[i]
            + Q("1.51") * t[i + 3]
            + sum(v[j] * t[i - j] for j in range(3, i, 3))
            - Q(".575") * (i - 1) * t[i]
        )
        lin += 2 * g * A[i]
    lin += 2 * 10 * tail
    print(
        "near: linear",
        float(lin),
        "variance",
        float(var),
        "total",
        float(lin + Q("2.5") * var),
    )
    check(lin + Q("2.5") * var < Q(".2"))


if __name__ == "__main__":
    t, moment = triangle()
    far(Q(".28"), Q(".08"), 1)
    far(Q(".12"), Q(".02"), Q(".08"))
    near(t, moment)
