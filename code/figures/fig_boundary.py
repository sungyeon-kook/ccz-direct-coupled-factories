"""Fig. 4: boundary arrangement of D1 at the 120-cycle design (d_X = 15, d_Z = 7, d_X2 = 25, d_Z2 = 15).

Qubit 1 of each supplier (Litinski's 15-to-1 block, final steps) holds the distilled T state next to its out region.
The upper bank keeps Litinski's orientation, the lower bank is flipped upside down, so that the ancilla of one merge
P_v (x) Z_A (hatched: out region plus upper ancilla row) touches only Z boundaries of the T state and the core patches.
Drawn to scale in data-qubit sites. usage: python3 fig_boundary.py fig_boundary.pdf
"""
import sys
from style import plt, TEAL, PINK, PINK_E, BEIGE, BEIGE_E, NAVY, INK, ZC
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

dX, dZ, dX2, dZ2 = 15, 7, 25, 15
SW, BH = dX + 4 * dZ, 3 * dX
W, H = 3 * dX2 + dZ2, 2 * BH + 3 * dX2
OUTC = "#e9eef0"


def rect(ax, x, y, w, h, fc, ec, lw=0.6, z=2, ls="-"):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, ls=ls))


def patch(ax, x, y, w, h, fc, label=None, tc="white", fs=10):
    rect(ax, x, y, w, h, fc, fc, lw=0, z=3)
    for yy in (y, y + h):
        ax.plot([x, x + w], [yy, yy], color=ZC, lw=2.0, zorder=5, solid_capstyle="butt")
    for xx in (x, x + w):
        ax.plot([xx, xx], [y, y + h], color=INK, lw=0.7, ls=(0, (2, 1.5)), zorder=5)
    if label:
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=fs, color=tc, zorder=6)


def block(ax, x0, y0, flip):
    """15-to-1 block at its last steps; flip=True reflects it about a horizontal axis (out region on top)."""
    Y = (lambda r: y0 + BH - r - dX) if flip else (lambda r: y0 + r)
    rect(ax, x0, y0, SW, BH, BEIGE, BEIGE_E, lw=0.8, z=1)
    rect(ax, x0, Y(0), dX, dX, OUTC, "#8a99a6", z=2, ls=(0, (1.5, 1)))
    ax.text(x0 + dX / 2, Y(0) + dX / 2, "out", ha="center", va="center", fontsize=9, color=INK, zorder=6)
    patch(ax, x0, Y(dX), dX, dX, TEAL, "1")
    for k in range(4):
        patch(ax, x0 + dX + k * dZ, Y(dX), dZ, dX, "#d9c7a6")


fig = plt.figure(figsize=(2.45, 3.3))
ax = fig.add_axes([0.2, 0.27, 0.42, 0.66])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")
yL, yAl, yC, yAu, yU = 0, BH, BH + dX2, BH + 2 * dX2, BH + 3 * dX2
rect(ax, 0, yAl, W, dX2, PINK, PINK_E, lw=0, z=2)
rect(ax, 0, yAu, W, dX2, PINK, PINK_E, lw=0, z=2)
x = 0
for i, w in enumerate((dX2, dX2, dX2, dZ2)):
    patch(ax, x, yC, w, dX2, NAVY, str(i + 1))
    x += w
for k in range(2):
    block(ax, k * SW, yU, False)
    block(ax, k * SW, yL, True)
    ax.text(k * SW + SW / 2, H + 3, f"S{k + 1}", ha="center", va="bottom", color=INK)
    ax.text(k * SW + SW / 2, -3, f"S{k + 3}", ha="center", va="top", color=INK)
rect(ax, 0, 0, W, H, "none", "#9aa5b1", lw=0.7, z=7)
for yy, s, c in ((yU + BH / 2, "upper bank:\nLitinski\norientation", INK), (yAu + dX2 / 2, "upper\nancilla row", PINK_E),
                 (yC + dX2 / 2, "CCZ core", NAVY), (yAl + dX2 / 2, "lower\nancilla row", PINK_E),
                 (yL + BH / 2, "lower bank:\nflipped", INK)):
    ax.text(W + 4, yy, s, ha="left", va="center", color=c, linespacing=1.0)
# merge region of one rotation: out region of S1 plus the upper ancilla row
for r in ((0, yAu, W, dX2), (0, yU, dX, dX)):
    ax.add_patch(Rectangle(r[:2], r[2], r[3], fc="none", ec=ZC, hatch="////", lw=0, zorder=4, alpha=0.55))
ax.text(-3, yAu + dX2 / 2, r"$P_v\otimes Z_A$", ha="right", va="center", color=ZC)
handles = [Line2D([0], [0], color=ZC, lw=2.0, label="Z boundary"),
           Line2D([0], [0], color=INK, lw=0.7, ls=(0, (2, 1.5)), label="X boundary"),
           Rectangle((0, 0), 1, 1, fc="none", ec=ZC, hatch="////", lw=0, label=r"ancilla of one merge $P_v\otimes Z_A$")]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.12, 0.0), frameon=False, handlelength=2.2)
out = sys.argv[1] if len(sys.argv) > 1 else "fig_boundary.pdf"
fig.savefig(out)
print("saved", out, "W", W, "H", H)
