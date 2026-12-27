"""An independent numerical check via boundary velocity and stream traces."""

import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt


def gram(z):
    # Unit rotation and the two linear streams: twice physical traces.
    c = np.fft.rfft(np.vstack((abs(z) ** 2, 2 * z.real, 2 * z.imag)), axis=1) / len(z)
    k = np.arange(len(z) // 2 + 1)
    G = ((c * k) @ c.conj().T).real
    M = G[1:, 1:]
    lam = np.linalg.eigvalsh(M)
    H = lam.mean()
    pivot = np.linalg.solve(M, G[1:, 0])
    inertia = G[0, 0] - G[0, 1:] @ pivot
    return np.array([1 - lam[0] / H, inertia / H**2, H]), pivot


def orbit(h, t, n):
    theta = (np.arange(n) + 0.413) * 2 * np.pi / n
    z = np.exp(1j * theta)
    c = t * (1 + h)
    w = np.arccos(-c / 2)
    a = (1 + h + c) / (2 + c)
    b = (1 + h - c) / (2 - c)
    g = 1 - (a + b) / 2
    # The exterior derivative evaluated directly as four powers.
    v = 1j * z
    for u, r in zip([0, np.pi, w, -w], [a, b, g, g]):
        v = v * (1 - np.exp(1j * u) / z) ** r
    err = abs(v.mean())
    d = np.fft.fft(v)
    k = np.fft.fftfreq(n, 1 / n)
    d[0] = 0
    d[1:] /= 1j * k[1:]
    f = np.fft.ifft(d)
    data, pivot = gram(f)
    return data, pivot, f, err


def match(t, sign):
    def fun(h):
        return orbit(h, t, 16384)[0][0] - 0.625

    return brentq(fun, 0.35 * sign, 0.46 * sign)


def check(x):
    if not x:
        raise ArithmeticError("diagnostic failed")


def examples():
    fig, axes = plt.subplots(1, 3, figsize=(10, 4.15))
    z = np.exp(2j * np.pi * np.arange(512) / 512)
    value, pivot = gram(z + (0.2 + 1j / 7) / z + (0.02 + 0.025j) / z**2)
    check(abs(value[1] - 0.1094357827855628) < 1e-12)
    print("complex polynomial", value[:2])
    tri = orbit(0, 1, 131072)[0]
    check(abs(tri[1] - 0.23508466) < 2e-7)
    print("equilateral", tri)
    for ax, label, t, sign, col in zip(
        axes,
        ["Isosceles", "Rhombus", "Kite"],
        [1, 0, 0.54],
        [1, -1, -1],
        ["#234768", "#286480", "#087267"],
    ):
        h = match(t, sign)
        data, pivot, shape, err = orbit(h, t, 131072)
        check(err < 1e-6 and abs(data[0] - 0.625) < 4e-6)
        check(data[1] > 0.3135 if t == 0.54 else data[1] < 0.312)
        print(label, h, data, pivot, err)
        turn = 1 if sign > 0 else 1j
        u = turn * shape[::16] / np.sqrt(data[2])
        a = turn * complex(*pivot) / np.sqrt(data[2])
        ax.fill(u.real, u.imag, color=col, alpha=0.13)
        ax.plot(np.r_[u.real, u.real[0]], np.r_[u.imag, u.imag[0]], color=col, lw=2)
        ax.scatter(a.real, a.imag, c="#cb552b", edgecolor="white", s=64, zorder=4)
        ax.set(aspect="equal", xlim=(-1.72, 1.72), ylim=(-1.25, 1.25))
        ax.axis("off")
        ax.set_title(label, color=col, fontsize=15, weight="bold", pad=0)
        ax.text(
            0.5,
            -0.005,
            f"R = {data[1]:.5f}",
            ha="center",
            color=col,
            fontsize=14,
            transform=ax.transAxes,
        )
    fig.suptitle(
        "Equal translational added masses   •   principal ratio 13 : 3",
        fontsize=17,
        weight="bold",
        x=0.5,
        y=0.98,
        color="#193149",
    )
    fig.text(
        0.5,
        0.043,
        "Common length scale   /   dots mark the minimizing rotation axes",
        ha="center",
        fontsize=13,
        color="#425567",
    )
    fig.subplots_adjust(wspace=0.04, left=0.02, right=0.98, top=0.86, bottom=0.135)
    fig.savefig("shapes.png", dpi=175)


if __name__ == "__main__":
    examples()
