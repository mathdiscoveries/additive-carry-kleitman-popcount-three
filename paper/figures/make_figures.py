"""Draw hero_graphic.png and proof_architecture.png for additive-carry-kleitman-popcount-three.

Panel A of the hero computes its matrix here.  The maxima plotted in panel B
are written below; compute.py computes the same values.
"""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

OUT = Path(__file__).resolve().parent


def make_hero() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.0,
            "axes.titlesize": 9.8,
            "axes.labelsize": 8.8,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(11.2, 2.95), gridspec_kw={"width_ratios": [0.98, 1.34, 1.12]}
    )
    fig.patch.set_facecolor("white")

    # Panel A: Sum popcount matrix w_2(a + b) on [0, 16) x [0, 16)
    n = 16
    mat = np.zeros((n, n), dtype=float)
    for a in range(n):
        for b in range(n):
            mat[a, b] = (a + b).bit_count()

    # Custom discrete colors: 0..3 cool blues/teals (allowed), 4..5 muted coral/red (forbidden)
    colors = {
        0: "#eef6fa",
        1: "#c7e4f2",
        2: "#8cc5e3",
        3: "#4895c7",
        4: "#e06c64",
        5: "#a82c2c",
    }
    rgb = np.zeros((n, n, 3), dtype=float)
    for a in range(n):
        for b in range(n):
            hex_c = colors[int(mat[a, b])]
            rgb[a, b] = [int(hex_c[i : i + 2], 16) / 255.0 for i in (1, 3, 5)]

    ax1.imshow(rgb, origin="lower", aspect="equal", interpolation="nearest")
    # Highlight carry extremizer S = {0,1,2,3,4,5,7,9}
    carry_s = {0, 1, 2, 3, 4, 5, 7, 9}
    for a in carry_s:
        for b in carry_s:
            if a != b:
                ax1.plot(b, a, "o", color="#102542", markersize=2.1, alpha=0.75)

    # Highlight anti-diagonal x + y = 15 (forbidden pairing involution) and excluded diagonal a = b
    xs = np.arange(n)
    ys = 15 - xs
    ax1.plot(xs, ys, "--", color="#7a0d0d", linewidth=1.15, alpha=0.9)
    ax1.plot([-0.5, 15.5], [-0.5, 15.5], ":", color="#334155", linewidth=1.05, alpha=0.85)

    # Highlight carry-cancellation pair (7, 9) and (9, 7): 7 + 9 = 16, w_2(16) = 1
    for (r, c) in [(7, 9), (9, 7)]:
        rect = mpatches.Rectangle(
            (c - 0.5, r - 0.5), 1, 1, fill=False, edgecolor="#f5b700", linewidth=1.8
        )
        ax1.add_patch(rect)

    ax1.annotate(
        "7+9=16\n$w_2=1$",
        xy=(9.3, 6.7),
        xytext=(10.2, 1.8),
        fontsize=7.5,
        fontweight="bold",
        color="#102542",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff8dc", ec="#d4a017", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#102542", lw=0.95, connectionstyle="arc3,rad=0.16"),
    )
    ax1.annotate(
        "$x+y=15$\n($w_2=4$)",
        xy=(3.55, 11.45),
        xytext=(0.45, 10.7),
        fontsize=7.3,
        color="#7a0d0d",
        bbox=dict(boxstyle="round,pad=0.2", fc="#fff0f0", ec="#c94a4a", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#7a0d0d", lw=0.9, connectionstyle="arc3,rad=-0.12"),
    )

    ax1.set_xticks([0, 3, 6, 9, 12, 15])
    ax1.set_yticks([0, 3, 6, 9, 12, 15])
    ax1.set_xlabel("$b \\in [0, 16)$")
    ax1.set_ylabel("$a \\in [0, 16)$")
    ax1.set_title("(A) Sum weight $w_2(a+b)$ on $[0,16)$", fontweight="bold", pad=6)

    from matplotlib.lines import Line2D

    p_ok = mpatches.Patch(color="#4895c7", label="$w_2 \\leq 3$ (edge)")
    p_no = mpatches.Patch(color="#e06c64", label="$w_2 \\geq 4$ (non-edge)")
    p_dot = Line2D(
        [0], [0], marker="o", color="w", markerfacecolor="#102542",
        markersize=4.5, label="Carry extremizer $S$"
    )
    p_diag = Line2D(
        [0], [0], linestyle=":", color="#334155", linewidth=1.1,
        label="$a=b$ (excluded)"
    )
    ax1.legend(
        handles=[p_ok, p_no, p_dot, p_diag],
        loc="upper right",
        fontsize=7.0,
        frameon=True,
        facecolor="white",
        framealpha=0.94,
        edgecolor="#cccccc",
        borderpad=0.26,
        handlelength=1.2,
        labelspacing=0.22,
    )

    # Panel B: Exact clique maxima across k = 3..7 vs linear bounds
    ks = np.array([3, 4, 5, 6, 7])
    ks_thm = np.array([4, 5, 6, 7])
    pop3 = np.array([8, 8, 10, 12, 14])
    ks_pop2 = np.array([3, 4, 5, 6, 7])
    pop2 = np.array([4, 5, 6, 7, 8])
    ms_spop3 = np.array([4, 5, 6])
    spop3 = np.array([8, 9, 10])

    # Distinguish k=3 extrapolation (dotted) from Theorem 1 range k>=4 (dashed on top of exact curve)
    ax2.plot([3, 4], [6, 8], ":", color="#64748b", linewidth=1.35, label="$2k$ extrapolated ($k=3$)", zorder=3)
    ax2.scatter([3], [6], s=32, facecolors="white", edgecolors="#64748b", linewidths=1.2, zorder=5)
    ax2.plot(ks, pop3, "o-", color="#006d77", linewidth=2.6, markersize=5.8, label="Exact $\\max |S|$ ($w_2(a+b) \\leq 3$)", zorder=4)
    ax2.plot(ks_thm, 2 * ks_thm, "--", color="#fbbf24", linewidth=1.5, dashes=(4, 2.5), label="Thm. 1 bound $2k$ ($k \\geq 4$)", zorder=5)
    ax2.plot(
        ms_spop3, spop3, "s-", color="#d97706", linewidth=1.6, markersize=5.0,
        label="Shifted $w_2(a+b+1) \\leq 3$ ($m+4$)", zorder=4
    )
    ax2.plot(
        ks_pop2, pop2, "^-", color="#6c5ce7", linewidth=1.5, markersize=4.8,
        label="Exact $w_2(a+b) \\leq 2$ ($k+1$)", zorder=4
    )

    # Highlight k = 3 overshoot
    ax2.scatter([3], [8], s=95, facecolors="none", edgecolors="#c1121f", linewidths=1.7, zorder=6)
    ax2.annotate(
        "$k=3$: $|S|=8 > 6$\n(below $k\\geq 4$ threshold)",
        xy=(3.06, 8.2),
        xytext=(3.35, 11.8),
        fontsize=7.3,
        color="#9b0d17",
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff2f2", ec="#c1121f", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#c1121f", lw=0.9),
    )

    ax2.set_xticks(ks)
    ax2.set_ylim(-1.6, 16.2)
    ax2.set_yticks([0, 2, 4, 6, 8, 10, 12, 14, 16])
    ax2.set_xlim(2.7, 7.3)
    ax2.set_xlabel("Bit-length $k$ (domain $[0, 2^k)$)")
    ax2.set_ylabel("Maximum clique cardinality")
    ax2.set_title("(B) Exact clique maxima and bounds", fontweight="bold", pad=6)
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(
        loc="lower right",
        fontsize=7.0,
        frameon=True,
        facecolor="white",
        framealpha=0.97,
        edgecolor="#cccccc",
        borderpad=0.25,
        labelspacing=0.20,
    )

    # Panel C: Pure-kernel Lean 4 & structural summary card
    ax3.set_xlim(0, 100)
    ax3.set_ylim(0, 100)
    ax3.axis("off")
    card = mpatches.FancyBboxPatch(
        (2, 3), 96, 94,
        boxstyle="round,pad=1.5,rounding_size=4.0",
        facecolor="#eef6fa", edgecolor="#1b4965", linewidth=1.2,
    )
    ax3.add_patch(card)
    ax3.text(
        50, 88, "(C) Key theorems & Lean 4",
        ha="center", va="center", fontsize=9.2, fontweight="bold", color="#102542",
    )
    bullets = [
        (r"$\bullet$ $\mathbf{Main}$: $|S| \leq 2k$ for all $k \geq 4$ (sharp)", 75, "#0f172a"),
        (r"$\bullet$ $\mathbf{Cutoff}$: $k=3$ attains $|S|=8 > 6$", 63, "#0f172a"),
        (r"$\bullet$ $\mathbf{Carry\ ext.}$: $k=4$, $7 \in S$, $7+9=16$ ($w_2=1$)", 51, "#0f172a"),
        (r"$\bullet$ $\mathbf{Bipartite}$: $m\!\geq\!3$, $E,O \subseteq [0,2^m)$, $|E|,|O|\!\geq\!2$,", 39, "#0f172a"),
        (r"    $w_2(x+y) \leq 2$ for all $x \in E$, $y \in O$", 30, "#0f172a"),
        (r"    $\Rightarrow |E|+|O| \leq 2m+2$", 21, "#0f172a"),
        (r"$\bullet$ $\mathbf{Lean\ 4}$: 9/9 theorems proved, no sorry in proofs", 9, "#102542"),
    ]
    for line, y_b, col in bullets:
        ax3.text(5.5, y_b, line, ha="left", va="center",
                 fontsize=7.3, color=col)

    plt.tight_layout(w_pad=1.2)
    fig.savefig(OUT / "hero_graphic.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_proof_architecture() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.0})
    fig, ax = plt.subplots(figsize=(7.4, 3.05))
    fig.patch.set_facecolor("white")
    ax.set_xlim(0, 10.0)
    ax.set_ylim(0, 4.35)
    ax.axis("off")

    def box(x, y, w, h, title, body, fc, ec, title_color="#102542"):
        p = mpatches.FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.06,rounding_size=0.12",
            facecolor=fc,
            edgecolor=ec,
            linewidth=1.2,
        )
        ax.add_patch(p)
        ax.text(
            x + w / 2,
            y + h - 0.24,
            title,
            ha="center",
            va="top",
            fontsize=7.9,
            fontweight="bold",
            color=title_color,
        )
        ax.text(
            x + w / 2,
            y + h - 0.50,
            body,
            ha="center",
            va="top",
            fontsize=7.0,
            color="#222222",
            linespacing=1.26,
        )

    def arrow(x1, y1, x2, y2, label=None, lx=None, ly=None):
        ax.annotate(
            "",
            xy=(x2, y2),
            xytext=(x1, y1),
            arrowprops=dict(arrowstyle="-|>", color="#334e68", lw=1.15, shrinkA=2, shrinkB=2),
        )
        if label:
            ax.text(
                lx if lx is not None else (x1 + x2) / 2,
                ly if ly is not None else (y1 + y2) / 2,
                label,
                ha="center",
                va="center",
                fontsize=6.8,
                fontweight="bold",
                color="#1b4965",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.9),
            )

    # Top: Parity split root + Base k=4
    box(
        0.15, 3.20, 2.55, 1.00,
        "Base Case k = 4 (Lemma 6)",
        "Involution x \u2194 15 \u2212 x on [0, 16)\nw_2(15) = 4 > 3  \u21d2  |S| \u2264 8",
        "#edf6f9", "#006d77",
    )
    box(
        3.15, 3.15, 6.70, 1.08,
        "Parity Split on S \u2286 [0, 2^(k+1))  (k \u2265 4)",
        "S = 2E \u222a (2O + 1),   E, O \u2286 [0, 2^k)\nE: pop3 clique   |   O: shifted pop3 (w_2(a+b+1) \u2264 3)   |   E \u00d7 O: w_2(x+y) \u2264 2",
        "#f0f4ff", "#2b59c3",
    )

    # Three branches
    box(
        0.15, 1.68, 2.55, 1.05,
        "Branch 1: |O| \u2264 2",
        "Inductive hypothesis for k on E:\n|E| \u2264 2k  \u21d2  |S| \u2264 2k + 2",
        "#eef8f0", "#2d6a4f",
    )
    box(
        3.02, 1.68, 3.18, 1.05,
        "Branch 2: |E| \u2264 1 (Prop. 9)",
        "Split O \u2192 pop2 (\u2264 k, Lem. 8)\n+ shifted pop2 (\u2264 4) \u21d2 |O| \u2264 k + 4\n\u21d2 |S| \u2264 k + 5 \u2264 2k + 2 (k \u2265 4)",
        "#fff7ed", "#c2410c",
    )
    box(
        6.52, 1.68, 3.33, 1.05,
        "Branch 3: |E|, |O| \u2265 2 (Thms. 5, 7)",
        "Coupled P(m) (c = 0), Q(m) (c = 1), m \u2265 3:\nE, O \u2286 [0, 2^m), w_2(x+y+c) \u2264 2 on E \u00d7 O\n\u21d2 |E| + |O| \u2264 2m + 2;  used with m = k, c = 0",
        "#fdf2f8", "#9d174d",
    )

    # Bottom engines supporting Branches 2 and 3
    box(
        0.15, 0.12, 4.55, 1.12,
        "Weight-\u2264 1 Rigidity (Section 2: R1\u2013R3)",
        "Doubling gap: w_2(u), w_2(v) \u2264 1, 0 < u < v \u21d2 2u \u2264 v\n(R1) clique \u2264 2   \u2022   (R2) degree in [0, 2^r) \u2264 r + 1\n(R3) any (\u22652) \u00d7 (\u22652) w_2 \u2264 1 biclique is strictly 2 \u00d7 2",
        "#f8fafc", "#475569",
    )
    box(
        5.00, 0.12, 4.85, 1.12,
        "Base m = 3 Involutions & Block Coupling",
        "c = 0: x \u2194 7 \u2212 x (sum 7);  c = 1: (0 6)(1 5)(2 4)(3 7) (sum + 1: 7, 11)\nStep r \u2192 r+1: two w_2 \u2264 2 blocks, (P, Q) if c = 0, (Q, Q) if c = 1,\n+ two w_2 \u2264 1 blocks  \u21d2  a + b + p + q \u2264 2r + 4",
        "#fefce8", "#a16207",
    )

    arrow(2.76, 3.70, 3.09, 3.70)
    arrow(4.20, 3.09, 1.45, 2.79)
    arrow(5.40, 3.09, 4.65, 2.79)
    arrow(7.70, 3.09, 8.15, 2.79)
    arrow(2.75, 1.30, 3.90, 1.62)
    arrow(4.30, 1.30, 6.80, 1.62)
    arrow(7.90, 1.30, 8.20, 1.62)

    plt.tight_layout(pad=0.2)
    fig.savefig(OUT / "proof_architecture.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    make_hero()
    make_proof_architecture()


if __name__ == "__main__":
    main()
