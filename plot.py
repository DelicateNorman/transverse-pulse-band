"""Plot a scattering prediction and separate open-window integration results."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from compare import np, threshold
from pathlib import Path

txt = Path("compare.out").read_text()
data = np.array(
    [
        [float(w) for w in line.split()[1:4]]
        for line in txt.splitlines()
        if line.startswith("edges ")
    ]
)
fig, (a, b) = plt.subplots(
    1, 2, figsize=(10.6, 5.1), gridspec_kw={"width_ratios": [1.1, 1]}
)
navy = "#162f4c"
pine = "#006c63"
red = "#bb4623"
fig.subplots_adjust(left=0.085, right=0.965, top=0.78, bottom=0.16, wspace=0.32)
fig.text(
    0.05, 0.905, "Transverse growth of a line pulse", color=navy, weight="bold", size=19
)
fig.text(
    0.05,
    0.832,
    "Lower and upper edges approach opposite ends of the transverse band as the pulse grows.",
    color=navy,
    size=11,
)
ell = np.linspace(0.1, 3.90, 601)
a.fill_between(ell, threshold(ell), 39, where=threshold(ell) < 39, facecolor="#cfe9e4")
a.plot(ell, threshold(ell), lw=2, color=pine, label="Scattering prediction")
a.scatter(
    data[:, 1:].flatten(),
    np.repeat(data[:, 0], 2),
    color=red,
    zorder=6,
    label="Finite-window roots",
    s=28,
    edgecolors="white",
)
a.text(
    2,
    29,
    "Predicted\\ngrowth".replace("\\n", "\n"),
    ha="center",
    weight="bold",
    color=pine,
)
a.set(
    xlabel=r"Transverse parameter $\ell=4\sin^2(q/2)$",
    ylabel=r"Pulse parameter $\kappa$",
    xlim=(0, 4),
    ylim=(0, 39),
)
a.legend(loc="lower center", fontsize=9, edgecolor="none", framealpha=0.94)
for val, color in [(12, red), (15, pine)]:
    b.axhline(val, color=color, linestyle=":", lw=1.5)
b.plot(
    data[:, 0], data[:, 0] * data[:, 1], "o-", lw=1.8, c=red, label=r"$\kappa\,\ell_-$"
)
b.plot(
    data[:, 0],
    data[:, 0] * (4 - data[:, 2]),
    "s-",
    lw=1.8,
    c=pine,
    label=r"$\kappa(4-\ell_+)$",
)
b.set(
    xlabel=r"Pulse parameter $\kappa$",
    ylabel="Rescaled edge distances",
    ylim=(11.55, 21),
    xlim=(8, 126),
)
b.set_yticks([12, 13, 14, 15, 16, 17, 18, 19, 20, 21])
b.legend(loc="upper right", frameon=False, ncol=2, fontsize=11)
for ax in (a, b):
    ax.set_axisbelow(True)
    ax.grid(axis="y", c="#e3e8ea")
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.tick_params(length=0, pad=6, colors=navy)
fig.savefig("band.png", dpi=150)
