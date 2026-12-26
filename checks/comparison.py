"""Plot a rigorous envelope and Poisson comparison curves, without simulations."""
from pathlib import Path
from math import exp, expm1, log, sqrt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


def bounds(t):
    """Lower and upper bounds for D(t) in continuity.tex, equation (5).

    Drop the fast-decaying sign product F_t by Jensen for the lower bound.
    Its L1 cost is bounded by Cauchy-Schwarz and the second moment product.
    """
    r = exp(-t)
    if t >= 1:
        return r/2, r/2
    q = exp(-t/(100*(1-t)))
    lower = max(q, (q+(1-q)*r)/2)
    u = r*r
    log_second = exp(-12*t)*u*(1+u)/(1-u)**3
    error = (1-q)*min(1, sqrt(expm1(log_second))/2)
    return lower, min(1, lower+error)


def poisson_target(t, n):
    term = exp(-t)
    cdf = term
    for k in range(1, n):
        term *= t/k
        cdf += term
    return cdf


def draw():
    ink, muted, blue, rust, purple = "#142F44", "#466074", "#17608F", "#AE401D", "#704190"
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.35))
    fig.subplots_adjust(left=.067, right=.977, bottom=.221, top=.76, wspace=.215)
    for i, ax in enumerate(axes):
        ax.set_axisbelow(True)
        ax.set_ylim(-.015, 1.04)
        ax.set_yticks([0, .25, .5, .75, 1])
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.tick_params(length=0, pad=7, colors=muted, labelsize=10)
        ax.grid(axis="y", linewidth=.8, color="#DAE4EB")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#9BB0BE")
        x = ax.get_position().x0
        fig.text(x, .912, ["01   COMPACTNESS", "02   COSPECTRAL GRAPHS"][i],
                 fontsize=10, weight="bold", color=[blue, purple][i])
        fig.text(x, .833, ["A bound the limit violates", "One spectrum, two mixing scales"][i],
                 fontsize=16, weight="bold", color=ink)
    ax = axes[0]
    h = log(1.5)
    times = [.70+.0001*i for i in range(6001)]
    lo, hi = zip(*(bounds(t) for t in times))
    assert max(h2-l for l, h2 in zip(lo, hi)) < .001
    ax.set_xlim(.7, 1.301)
    ax.set_xticks([.7, .8, .9, 1, 1.1, 1.2, 1.3])
    ax.set_xlabel("Time in relaxation units", labelpad=10, color=muted, fontsize=11)
    ax.set_ylabel("Total variation distance", color=muted, fontsize=11, labelpad=10)
    ax.fill_between(times, lo, hi, color=blue, alpha=.5)
    ax.plot(times, lo, color=blue, lw=2.8)
    ax.plot(times, hi, color=blue, lw=1)
    ax.plot([2*h, 2*h], [8/9, bounds(2*h)[0]], color=rust, lw=2)
    ax.scatter([2*h], [bounds(2*h)[0]], color=blue, zorder=4, s=54)
    ax.scatter([2*h], [8/9], marker="s", color=rust, zorder=4, s=43)
    for value, position, label, color in [
        (bounds(2*h)[0], (.888, .69), "Limit > 0.95", blue),
        (8/9, (.723, .56), "Compact bound  8/9", rust)]:
        ax.annotate(label, (2*h, value), xytext=position, ha="center" if color == blue else "left",
                    arrowprops=dict(arrowstyle="-", color=color, shrinkB=5),
                    fontsize=11, color=color, weight="bold")
    ax.text(1.106, .267, r"$e^{-t}/2$", color=blue, fontsize=15)
    ax.text(.724, .106, r"$t=2\log(3/2)$", color=ink, fontsize=12)

    ax = axes[1]
    clock = [i/25 for i in range(1101)]
    ax.set_xlim(0, 44)
    ax.set_xticks([0, 8, 16, 24, 32, 40])
    ax.set_xlabel("Mean number of steps", color=muted, labelpad=10, fontsize=11)
    ax.plot(clock, [poisson_target(t, 24) for t in clock], color=purple, lw=2.9)
    ax.plot(clock, [poisson_target(t, 2) for t in clock], color=blue,
            dashes=[4, 2], lw=2.8)
    ax.text(24, .86, "Slow", color=purple, fontsize=12, weight="bold")
    ax.text(24, .78, r"$\Pr(N_t<24)$", color=purple, fontsize=13)
    ax.text(4.3, .40, "Fast", color=blue, fontsize=12, weight="bold")
    ax.text(4.3, .28, r"$\Pr(N_t<2)$", color=blue, fontsize=13)
    fig.text(.067, .043, "The blue curve shows both bounds on the smooth limit.",
             color=muted, fontsize=10)
    fig.text(axes[1].get_position().x0, .043, "Poisson targets in Theorem 1, shown for n = 24.",
             color=muted, fontsize=10)
    fig.savefig(Path(__file__).resolve().parents[1]/"comparison.png",
                dpi=144, facecolor="white", metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    draw()
