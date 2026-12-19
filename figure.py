"""Radial-flow checks, no time integration."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from audit import base, gravity, mob, eigenvalues, ratios

navy, teal, orange = "#172f4a", "#056457", "#b34919"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8498a8",
    }
)
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.15), layout="constrained")
for ax, title in [
    (a, "Relative motion at small gaps"),
    (b, "Three linear rates per harmonic"),
]:
    ax.set_title(title, weight="bold", loc="left", pad=14, color=navy)
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)

H, V = np.array(list(ratios())).T
a.semilogx(H, V, color=teal, lw=2, marker="o", ms=5)
a.set(
    xlabel=r"Middle thickness $R_3-R_2$",
    ylabel=r"Normal mobility divided by $h^2$",
    ylim=(0.014, 0.0191),
    xlim=(0.000006, 1),
)
a.annotate(
    "Reference state",
    xy=(H[0], V[0]),
    xytext=(0.0005, 0.0154),
    arrowprops=dict(arrowstyle="-", color=navy),
)
a.text(1.5e-5, 0.01855, r"$R_1=4.312,\ R_3=5.25$", color=teal)
M = mob(base)
J = np.stack([gravity(base + 1e-15j * e).imag / 1e-15 for e in np.eye(3)], axis=1)
for n in range(1, 14):
    R = eigenvalues(base, J, M, n / 15).real
    for sign, ink, marker in [(True, teal, "o"), (False, orange, "v")]:
        y = R[(R > 0) == sign]
        b.scatter([n] * len(y), y, c=ink, s=35, marker=marker, zorder=5)
b.axhline(0, color=navy, lw=1)
b.set(
    xlim=(0.4, 13.6),
    xticks=range(1, 14),
    xlabel=r"Harmonic $j$  ($k=j/15$)",
    ylabel="Real part of growth exponent",
)
b.set_yscale("symlog", linthresh=0.002)
b.set_ylim(-100, 0.13)
b.set_yticks(
    [-0.001 * 10000, -0.1, -0.002, 0, 0.002, 0.01, 0.1],
    ["−10", "−0.1", "−0.002", "0", "0.002", "0.01", "0.1"],
)
b.text(6, 0.054, "Fastest: 0.043265 at 2", color=teal)
b.text(1.1, -0.8, "Decaying", color=orange)
fig.savefig("layers.png", dpi=165)
