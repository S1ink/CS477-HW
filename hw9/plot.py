"""Plot Kalman filter results. Usage: python3 plot.py [results.csv]"""
import sys
import numpy as np
import matplotlib.pyplot as plt

BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, MUTED, GRID = "#1a1a1a", "#5f5e58", "#e1e0d9"

path = sys.argv[1] if len(sys.argv) > 1 else "results.csv"
d = np.genfromtxt(path, delimiter=",", names=True, autostrip=True)
k = d["k"]

plt.rcParams.update({
    "font.size": 11, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False,
})

def plot_pair(true, est, ylabel, title, fname):
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(k, true, color=BLUE, lw=2, label="True")
    ax.plot(k, est, color=ORANGE, lw=2, ls="--", marker="o", ms=4,
            label="Kalman estimate")
    ax.set(xlabel="Time step $k$", ylabel=ylabel, xlim=(0, k[-1]))
    ax.set_title(title, loc="left", color=INK)
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(fname, dpi=200)

plot_pair(d["p"], d["p_hat"], "Population", "True vs. Estimated Wombat Population",
          "population.png")
plot_pair(d["f"], d["f_hat"], "Food supply", "True vs. Estimated Food Supply",
          "food.png")

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(k, d["sigma_p"], color=BLUE, lw=2, marker="o", ms=4, label=r"Population $\sigma_p$")
ax.plot(k, d["sigma_f"], color=ORANGE, lw=2, marker="s", ms=4, label=r"Food supply $\sigma_f$")
ax.set(xlabel="Time step $k$", ylabel="Std. dev. of estimation error",
       xlim=(0, k[-1]), ylim=(0, None))
ax.set_title("Estimation Error Standard Deviations", loc="left", color=INK)
ax.legend(loc="upper right")
fig.tight_layout()
fig.savefig("sigma.png", dpi=200)
print("wrote population.png, food.png, sigma.png")
