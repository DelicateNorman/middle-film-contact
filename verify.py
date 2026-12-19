"""Check the integral mobility against Appendix B of arXiv:2608.19417v1."""

import sympy as sp
import numpy as np
from flint import arb as R, acb as C, arb_mat as mat, acb_mat, ctx

# x,y,z,w are squared radii. log12,m,n denote the logs R2/R1, R3/R2, a/R3.
x, y, z, w, log12, m, n, p, q = sp.symbols("x y z w log12 m n p q")


def need(ok, tag):
    if not ok:
        raise ValueError(tag)


def gram():
    radius = [x, y, z, w]
    result = sp.zeros(3)
    # Each integrand is (r^2-s)(r^2-t)/(4r) times the viscosity ratio.
    for j, (ratio, log) in enumerate([(p, log12), (q, m), (1, n)]):
        a, b = radius[j : j + 2]
        for i in range(j + 1):
            for k in range(j + 1):
                s, t = radius[i], radius[k]
                result[i, k] += (
                    ratio
                    * ((b * b - a * a) - 2 * (s + t) * (b - a) + 4 * s * t * log)
                    / 16
                )
    return result


def appendix():
    # Independent transcription of the coefficients (B4)-(B17); p=m1, q=m2.
    table = sp.zeros(3)
    table[0, 0] = (
        2 * q * (y * y + x * z - x * y - y * z + 2 * x * y * m - 2 * x * x * m)
        - p * (3 * x * x + y * y - 4 * x * y + 4 * x * x * log12)
        + 2 * (x - y) * (w - z - 2 * x * n)
    ) / 16
    table[0, 1] = (
        q * x * (-2 * y * m + z - y) / 8
        + x * (z - y) * n / 4
        - q * (y - z) ** 2 / 16
        + (y - z) * (w - z) / 8
    )
    table[0, 2] = (
        -w * w - z * z + 2 * w * x + 2 * w * z - 2 * x * z - 4 * x * z * n
    ) / 16
    g1 = (
        x * x * (3 * p / 4 + p * log12 + q * m + n) / 4
        + x * (q * (y - z) - p * y + z - w) / 4
        + (p * y * y + q * (z * z - y * y) + w * w - z * z) / 16
    )
    table[1, 0] = (
        q * (y * y + x * z - x * y - y * z - 2 * x * y * m + 2 * y * y * m)
        + (x - y) * (w - z - 2 * y * n)
    ) / 8
    table[1, 1] = (
        q * (4 * y * z - 3 * y * y - z * z - 4 * y * y * m)
        + 2 * (y - z) * (w - z - 2 * y * n)
    ) / 16
    table[1, 2] = (
        -w * w - z * z + 2 * w * y + 2 * w * z - 2 * y * z - 4 * y * z * n
    ) / 16
    g2 = (
        q * (y * y + z * z + 2 * x * y - 2 * x * z - 2 * y * z + 4 * x * y * m)
        + w * w
        - z * z
        + 2 * x * z
        + 2 * y * z
        - 2 * w * x
        - 2 * w * y
        + 4 * x * y * n
    ) / 16
    table[2, 0] = (x - y) * (w - z - 2 * z * n) / 8
    table[2, 1] = (y - z) * (w - z - 2 * z * n) / 8
    table[2, 2] = (-w * w - 3 * z * z + 4 * w * z - 4 * z * z * n) / 16
    g3 = ((w - z) * (w - 2 * x - z) + 4 * x * z * n) / 16
    return table, sp.Matrix([g1, g2, g3])


def verify_table():
    M = gram()
    A, G = appendix()
    E = sp.Matrix([[1, 0, 0], [1, 1, 0], [1, 1, 1]])
    need((A * E + M).applyfunc(sp.expand) == sp.zeros(3), "pressure")
    need((G - M[:, 0]).applyfunc(sp.expand) == sp.zeros(3, 1), "gravity")
    print("all 12 flux entries agree")
    bad = E * sp.diag(1, -1, -1)
    need((A * bad + M).applyfunc(sp.expand) != sp.zeros(3), "bad jumps")
    for i in (0, 1):
        B = A.copy()
        B[i, 1] = -B[i, 1]
        need((B * E + M).applyfunc(sp.expand) != sp.zeros(3), "bad row")
    print("rejected reversed jumps and two corrupted rows")
    return M


def jacobian(M):
    # Differentiate with respect to half the squared radius; include moving logs.
    dlogs = sp.Matrix([[-1 / x, 1 / y, 0], [0, -1 / y, 1 / z], [0, 0, -1 / z]])
    return (
        2 * M[:, 0].jacobian([x, y, z]) + M[:, 0].jacobian([log12, m, n]) * dlogs
    ).applyfunc(sp.cancel)


def base(M):
    radii = [R(4312) / 1000, R(4781) / 1000, R(21) / 4, R(25) / 4]
    vals = (
        [v * v for v in radii]
        + [(radii[i + 1] / radii[i]).log() for i in range(3)]
        + [R(1) / 2, R(2)]
    )

    def ball(expr):
        # Evaluate exactly in arb, avoiding generated floating-point rational constants.
        if expr.is_Rational:
            return R(int(expr.p)) / int(expr.q)
        if expr.is_Symbol:
            return vals[[x, y, z, w, log12, m, n, p, q].index(expr)]
        if expr.is_Add:
            return sum(map(ball, expr.args))
        if expr.is_Mul:
            a = R(1)
            for v in expr.args:
                a *= ball(v)
            return a
        if expr.is_Pow and expr.exp.is_Integer:
            return ball(expr.base) ** int(expr.exp)
        raise ValueError(expr)

    def ev(B):
        return mat(3, 3, list(map(ball, B)))

    return ev(M), ev(jacobian(M)), radii[:3]


def spectra(M, J, rad):
    for j in range(1, 4):
        minor = mat(
            [
                [M[a, b] - (R("0.03") if a == b else 0) for b in range(j)]
                for a in range(j)
            ]
        )
        need(minor.det() > 0, "Sylvester")
    need(sum(a * a for a in J.entries()) < 25, "gravity norm")
    B = mat([[1, 0, 0], [0, R(1) / 2, R(1) / 2], [0, -1, 1]])
    d = (rad[2] ** 2 - rad[1] ** 2) / 2
    mob = 1 / ((B * M * B.transpose()).inv()[2, 2] * d * d)
    print("normalized Schur", mob.str(17))
    Id = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    dist = R("1e-9")
    for j in range(1, 180):
        k = R(j) / 15
        b = [v * (1 / r**2 - k * k) / r for v, r in zip([25, R(5) / 2, R(5) / 2], rad)]
        L = acb_mat(
            [
                [C(k * k * M[r, c] * b[c], k * J[r, c]) for c in range(3)]
                for r in range(3)
            ]
        )
        tr = sum(L[r, r] for r in range(3))
        second = (tr**2 - sum((L * L)[i, i] for i in range(3))) / 2
        det = L.det()
        approx = np.linalg.eigvals(
            np.array([[complex(L[r, c]) for c in range(3)] for r in range(3)])
        )
        points = [
            C(v.real.item(), v.imag.item())
            for v in sorted(approx, key=lambda v: -v.real)
        ]
        points = [
            (
                a
                - (((a - tr) * a + second) * a - det)
                / (3 * a * a - 2 * tr * a + second)
            ).mid()
            for a in points
        ]
        need(len(points) == 3, "dimension")
        for i, a in enumerate(points):
            f = ((a - tr) * a + second) * a - det
            fp = 3 * a * a - 2 * tr * a + second
            need(
                abs(fp) * dist > abs(f) + abs(3 * a - tr) * dist**2 + dist**3, "Rouche"
            )
            for prev in points[:i]:
                need(abs(a - prev) > 2 * dist, "distinct")
            need(abs(a.real) > dist, "away from imaginary axis")
            need(a.real + dist < R(".037") or (j, i) == (2, 0), "other growth")
        count = sum(v.real > 0 for v in points)
        need(count == (2 if j <= 3 else 1 if j <= 10 else 0), "count")
        if j <= 11:
            print(j, count, "center real", points[0].real.str(13), "disk radius 1e-9")
        if j == 2:
            need(
                R(".04326504") < points[0].real - dist
                and points[0].real + dist < R(".04326506"),
                "fast rate",
            )
            lam = points[0] + C(R(0, dist), R(0, dist))
            adj = L * L + (lam - tr) * L + (lam * lam - tr * lam + second) * Id
            seed = acb_mat(3, 1, rad)
            projected = adj * seed
            need(abs(projected[0, 0]) > 0, "initial projection")
    print("all 537 root disks and initial projection passed")


if __name__ == "__main__":
    ctx.prec = 144
    spectra(*base(verify_table()))
