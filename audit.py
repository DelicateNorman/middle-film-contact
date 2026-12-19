"""Solve the radial BVP directly. Independent of the pressure coefficient table."""

import numpy as np
from numpy.polynomial.legendre import leggauss

base = np.array([4.312, 4.781, 5.25])
ratio = np.array([0.5, 2.0, 1.0])
wall = 6.25
cap = np.array([25.0, 2.5, 2.5])
nodes, weights = leggauss(40)


def need(ok, tag):
    if not ok:
        raise ValueError(tag)


def radial(R, b):
    # Laplacian of w in annulus i is -ratio[i]*b[i].
    # w_i = -ratio[i]*b[i]*r^2/4 + a_i log(r) + c_i.
    T = np.zeros((6, 6), dtype=R.dtype)
    y = np.zeros(6, dtype=R.dtype)
    T[0, 0] = 1 / R[0]
    y[0] = ratio[0] * b[0] * R[0] / 2
    T[1, 4:] = [np.log(wall), 1]
    y[1] = ratio[2] * b[2] * wall**2 / 4
    for j in (1, 2):
        r = R[j]
        row = 2 * j
        T[row, 2 * j - 2 : 2 * j + 2] = [np.log(r), 1, -np.log(r), -1]
        y[row] = (ratio[j - 1] * b[j - 1] - ratio[j] * b[j]) * r**2 / 4
        T[row + 1, 2 * j - 2] = 1 / (r * ratio[j - 1])
        T[row + 1, 2 * j] = -1 / (r * ratio[j])
        y[row + 1] = (b[j - 1] - b[j]) * r / 2
    theta = np.linalg.solve(T, y)
    edges = np.r_[R, wall]
    layers = []
    for j in range(3):
        a, c = theta[2 * j : 2 * j + 2]
        left, right = edges[j : j + 2]
        d = (right - left) / 2
        r = left + (nodes + 1) * d
        W = -ratio[j] * b[j] * r**2 / 4 + a * np.log(r) + c
        layers.append(d * np.dot(weights, r * W))
    return np.cumsum(layers[::-1])[::-1]


def mob(R):
    return np.stack([radial(R, b) for b in np.tril(np.ones((3, 3))).T], axis=1)


def gravity(R):
    return radial(R, np.ones(3))


def eigenvalues(R, J, M, k, sign=np.ones(3)):
    # Here J differentiates by radii. Work in radius variables rather than areas.
    pressure = sign * cap * (1 / R**2 - k * k)
    return np.linalg.eigvals((1j * k * J + k * k * M * pressure) / R[:, None])


def normalized(R):
    h = (R[2] - R[1]) * (R[2] + R[1]) / 2
    B = np.array([[1, 0, 0], [0, 0.5, 0.5], [0, -1, 1]])
    T = B @ mob(R) @ B.T
    return (T[2, 2] - T[2, :2] @ np.linalg.solve(T[:2, :2], T[:2, 2])) / h**2


def ratios():
    for thickness in [
        0.469,
        0.25,
        0.1,
        0.05,
        0.02,
        0.01,
        0.005,
        0.002,
        0.001,
        0.0001,
        0.00001,
    ]:
        R = base.copy()
        R[1] = R[2] - thickness
        yield thickness, normalized(R)


def test():
    M = mob(base)
    need(
        np.max(abs(M - M.T)) < 1e-12 and np.linalg.eigvalsh(M)[0] > 0.03, "reciprocity"
    )
    print("radial mobility", M)
    J = np.stack([gravity(base + 1e-15j * e).imag / 1e-15 for e in np.eye(3)], axis=1)
    S = np.stack(
        [
            (gravity(base + 1e-5 * e) - gravity(base - 1e-5 * e)) / 2e-5
            for e in np.eye(3)
        ],
        axis=1,
    )
    need(np.max(abs(S - J)) < 2e-7, "real versus complex derivative")
    print("gravity derivative by area", J / base)
    print("max derivative shift", np.max(abs(S - J)))
    print("harmonic, leading growth, alternate pressure signs")
    for j in [*range(1, 13), 15, 60]:
        k = j / 15
        rates = eigenvalues(base, J, M, k).real
        other = eigenvalues(base, J, M, k, np.array([1, -1, -1])).real.max()
        print(j, rates.max(), other)
        need(sum(rates > 0) == (2 if j <= 3 else 1 if j <= 10 else 0), "count")
        if j == 2:
            need(abs(rates.max() - 0.04326505) < 1e-8, "growth")
        if j == 60:
            need(other > 90 and rates.max() < -4, "short waves")
    print("thickness, coefficient divided by area squared")
    for thickness, val in ratios():
        need(0.01 < val < 0.03, "normal mobility sample")
        print(thickness, val)


if __name__ == "__main__":
    test()
