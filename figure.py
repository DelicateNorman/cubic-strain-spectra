"""Diagnostic for the nearly indistinguishable pair. Not a certificate."""

import mpmath as mp
import numpy as np
import matplotlib.pyplot as plt
from audit import raw

mp.mp.dps = 78


def lines(t, x, y):
    return [v / 46 for v in raw((1, 3, 6), [1, t, -1 - t], [x, y, 0])]


def f(t, x, y):
    w = lines(t, x, y)
    return tuple(mp.fsum(i**k for i in w) for k in (3, 5, 7))


w = lines(*mp.findroot(f, (-0.372, 1.05, 0.836)))


def spectrum(z, h):
    return mp.fsum(1 / (1 + (z - h * a) ** 2) for a in w) / 24


def gap(z, h):
    return float(abs(spectrum(z, h) - spectrum(z, -h)))


teal, orange, navy = "#027a73", "#ce592a", "#162f4c"
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.4, 3.8), layout="constrained")
for i, h in enumerate((0.4, -0.4)):
    z = np.linspace(-1.8, 1.8, 281)
    ax.plot(
        z,
        [float(spectrum(t, h)) for t in z],
        color=[teal, orange][i],
        lw=2.8 - i,
        ls=["-", "--"][i],
        label=["A", "B"][i],
    )
    for a in w:
        ax.vlines(
            h * float(a),
            0.135 - 0.071 * i,
            0.18 - 0.071 * i,
            color=[teal, orange][i],
            lw=1.2,
        )
ax.legend(ncol=2, frameon=False, loc="upper right")
ax.set(xlabel="Detuning / half-width", ylabel="Response", title="[136]   /   scale 0.4")
x = np.geomspace(0.005, 0.5, 60)
y = [gap(mp.mpf(1) / 8, mp.mpf(t)) for t in x]
bx.loglog(x, y, lw=2, color=teal, label="Absolute difference")
bx.loglog(x, 0.00213902527 * x**9, ls="--", color=orange, label="Ninth power reference")
bx.legend(frameon=False)
bx.set(
    xlabel="Tensor scale",
    ylabel="Difference at detuning 1/8",
    title="Sensitivity to a weak tensor",
)
for a in (ax, bx):
    a.grid(axis="y", alpha=0.2)
    a.spines[["right", "top"]].set_visible(False)
    a.title.set_color(navy)
fig.savefig("profiles.png", dpi=200)
