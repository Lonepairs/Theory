"""Draw a compact map of spherical-harmonic equivariant descriptors."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "equivariant_descriptor_pipeline.png"
OUT.parent.mkdir(parents=True, exist_ok=True)

INK = "#263238"
MUTED = "#65747b"
BLUE = "#2676a5"
TEAL = "#3b9388"
ORANGE = "#cf7d2c"
RED = "#c85b59"
PURPLE = "#7868a6"
PALE_BLUE = "#e9f2f7"
PALE_TEAL = "#e8f4f1"
PALE_ORANGE = "#fbf1e5"
PALE_RED = "#f9ece9"
PALE_PURPLE = "#f1edf7"
GRID = "#dce3e6"


def box(ax, xy, width, height, label, face, edge=INK, fontsize=9):
    patch = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle="round,pad=0.025,rounding_size=0.03",
        facecolor=face,
        edgecolor=edge,
        linewidth=1.0,
    )
    ax.add_patch(patch)
    ax.text(
        xy[0] + width / 2,
        xy[1] + height / 2,
        label,
        ha="center",
        va="center",
        color=INK,
        fontsize=fontsize,
    )


def arrow(ax, start, end, color=MUTED, label=None, label_offset=(0, 0.12)):
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.5},
    )
    if label:
        ax.text(
            (start[0] + end[0]) / 2 + label_offset[0],
            (start[1] + end[1]) / 2 + label_offset[1],
            label,
            ha="center",
            va="center",
            color=color,
            fontsize=8,
        )


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.2), constrained_layout=True)

    ax = axes[0]
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.axis("off")
    ax.set_title("From a local environment to an equivariant feature", loc="left", color=INK, weight="bold")

    box(ax, (0.25, 3.8), 1.65, 1.0, "neighbor vectors\n$r_{ij},\\hat{r}_{ij}, Z_j$", PALE_BLUE, BLUE)
    box(ax, (2.35, 3.8), 1.75, 1.0, "local density\n$\\rho_i(\\mathbf{r})$", PALE_TEAL, TEAL)
    box(ax, (4.55, 3.8), 2.0, 1.0, "radial $\\times$ angular\ncoefficients $c_{nlm}$", PALE_ORANGE, ORANGE)
    box(ax, (7.0, 3.8), 1.35, 1.0, "CG tensor\nproducts", PALE_PURPLE, PURPLE)
    box(ax, (8.75, 3.8), 1.0, 1.0, "$(L,P)$\nfeatures", PALE_RED, RED)

    arrow(ax, (1.9, 4.3), (2.35, 4.3), BLUE)
    arrow(ax, (4.1, 4.3), (4.55, 4.3), TEAL)
    arrow(ax, (6.55, 4.3), (7.0, 4.3), ORANGE)
    arrow(ax, (8.35, 4.3), (8.75, 4.3), PURPLE)

    ax.text(3.2, 3.25, "translation removed by relative coordinates;\nneighbor permutations removed by summation",
            ha="center", va="top", fontsize=8.2, color=MUTED)
    ax.text(5.55, 2.2, "$c^l \\to D^l(g)c^l$",
            ha="center", fontsize=11, color=BLUE)
    ax.text(7.7, 2.2, "$l_1\\otimes l_2\\to L$",
            ha="center", fontsize=11, color=PURPLE)
    ax.text(5.0, 1.45, "Radial weights encode distance; spherical harmonics encode direction.\nCG coupling preserves the known rotation law while changing angular order.",
            ha="center", va="center", fontsize=8.8, color=INK)

    ax = axes[1]
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.axis("off")
    ax.set_title("Rotation tests, irreps, and parity", loc="left", color=INK, weight="bold")

    box(ax, (0.35, 4.15), 2.0, 0.95, "coordinates $\\mathbf{r}$", PALE_BLUE, BLUE)
    box(ax, (3.15, 4.15), 2.0, 0.95, "rotate by $g$\nEuler angles or $Q$", PALE_ORANGE, ORANGE)
    box(ax, (6.0, 4.15), 2.0, 0.95, "recompute\nfeatures $F(g\\mathbf{r})$", PALE_TEAL, TEAL)
    arrow(ax, (2.35, 4.62), (3.15, 4.62), BLUE)
    arrow(ax, (5.15, 4.62), (6.0, 4.62), ORANGE)

    box(ax, (3.15, 2.55), 2.0, 0.95, "transform old\nfeatures $D(g)F(\\mathbf{r})$", PALE_PURPLE, PURPLE)
    arrow(ax, (1.35, 4.15), (3.3, 3.5), BLUE, "same input", (0.0, 0.13))
    ax.plot([5.15, 5.55, 5.55, 6.0], [3.02, 3.02, 4.2, 4.2], color=PURPLE, lw=1.3)
    ax.annotate("", xy=(6.0, 4.2), xytext=(5.55, 4.2),
                arrowprops={"arrowstyle": "-|>", "color": PURPLE, "lw": 1.3})
    ax.text(7.0, 3.2, "compare: equivariance error", ha="center", color=RED, fontsize=8.5)

    labels = [
        (0.5, 1.35, "0e  scalar\n1 component", PALE_TEAL, TEAL),
        (3.25, 1.35, "1o  polar vector\n3 components", PALE_BLUE, BLUE),
        (6.0, 1.35, "2e  quadrupole\n5 components", PALE_ORANGE, ORANGE),
    ]
    for x, y, label, face, color in labels:
        box(ax, (x, y), 2.15, 0.78, label, face, color, 8.5)
    ax.text(8.95, 1.75, "$(l,p)$\nparity $p=\\pm1$", ha="center", va="center", color=PURPLE, fontsize=9)
    ax.text(5.0, 0.55,
            "Two polar vectors couple to even-parity 0e, 1e, 2e channels.\nA pseudoscalar is 0o; e.g. the scalar triple product of three polar vectors.",
            ha="center", va="center", fontsize=8.6, color=INK)

    fig.suptitle("Spherical harmonics, Wigner D matrices, and Clebsch–Gordan coupling", fontsize=13, color=INK)
    fig.savefig(OUT, dpi=190, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
