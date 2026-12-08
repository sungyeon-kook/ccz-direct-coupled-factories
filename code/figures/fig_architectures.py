"""Fig. 3: layouts of the three factories selected under a 120-cycle limit (Table 2/3), to scale in data-qubit sites.

(a) L: Litinski's interface, central level-2 region after Litinski, Quantum 3, 205 (2019), Fig. 17, with the
    suppliers on both sides; area from his component formula, Eq. (12).
(b) D1, (c) D2: suppliers attached to the two ancilla rows of the core; area from Eq. (7) (component sum).
The light rectangles only enclose the layouts; the qubit counts are component sums for all three factories.
usage: python3 fig_architectures.py fig_architectures.pdf
"""
import sys
from style import (plt, TEAL, TEAL_E, YEL, YEL_E, YEL_L, PINK, PINK_E, GREY, GREY_E, NAVY, BEIGE, BEIGE_E, INK)
from matplotlib.patches import Rectangle, Polygon

L = dict(n=4, dX=15, dZ=5, dm=7, dp1=5, dX2=25, dZ2=13, dm2=17, dp2=15)
D1 = dict(n=4, dX=15, dZ=7, dm=5, dp1=7, dX2=25, dZ2=15, dm2=13)
D2 = dict(n=4, dX=15, dZ=5, dm=7, dp1=5, dX2=25, dZ2=13, dm2=17, dp2=13)


def q_L(p):  # Eq. (12)
    n, dX, dZ, dp1, dX2, dZ2, dp2 = (p[k] for k in ("n", "dX", "dZ", "dp1", "dX2", "dZ2", "dp2"))
    return 2 * ((3 * dX2 + dZ2) * 3 * dX2 + n * ((dX + 4 * dZ) * (3 * dX + dp2 / 2) + 2 * dp1) + 20 * dp2 ** 2 + 2 * dX2 * dp2)


def width(p):  # Eq. (6)
    return max(3 * p["dX2"] + p["dZ2"], p["n"] // 2 * (p["dX"] + 4 * p["dZ"]))


def q_D(p):  # Eq. (7) and Q_D2 = Q_D1 + 2 n d_p2^2
    n, dX, dZ, dp1, dX2, dZ2 = (p[k] for k in ("n", "dX", "dZ", "dp1", "dX2", "dZ2"))
    q = 2 * (n * ((dX + 4 * dZ) * 3 * dX + 2 * dp1) + (3 * dX2 + dZ2) * dX2 + 2 * dX2 * width(p))
    return q + (2 * n * p["dp2"] ** 2 if "dp2" in p else 0)


QL, Q1, Q2 = round(q_L(L)), q_D(D1), q_D(D2)
assert (QL, Q1, Q2) == (38480, 29092, 27232), (QL, Q1, Q2)


def rect(ax, x, y, w, h, fc, ec=None, lw=0.7, z=2, ls="-"):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec or fc, lw=lw, zorder=z, ls=ls))


def txt(ax, x, y, s, color=INK, **kw):
    ax.text(x, y, s, color=color, ha="center", va="center", zorder=6, **kw)


def arrows(ax, W, H, wlab, hlab):
    kw = dict(arrowstyle="<->", lw=0.8, color=INK, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(W + 5, 0), xytext=(W + 5, H), arrowprops=kw, annotation_clip=False)
    ax.text(W + 12, H / 2, hlab, rotation=90, va="center", ha="center", color=INK)
    ax.annotate("", xy=(0, -5), xytext=(W, -5), arrowprops=kw, annotation_clip=False)
    ax.text(W / 2, -13, wlab, ha="center", va="center", color=INK)


def titles(ax, W, H, title, q):
    ax.text(W / 2, H + 10, f"{q:,} qubits", ha="center", color=INK)
    ax.text(W / 2, H + 27, title, ha="center", color=INK)


def draw_D(ax, p, title, q):
    W = width(p); dX, dZ, dX2 = p["dX"], p["dZ"], p["dX2"]
    sw, bank, b = dX + 4 * dZ, 3 * dX, p.get("dp2", 0)
    H = 2 * bank + 3 * dX2 + 2 * b
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    rect(ax, 0, 0, W, H, "#f5f7f9", GREY_E, z=1)
    y0 = bank + b
    rect(ax, 0, y0, W, dX2, PINK, PINK_E); txt(ax, W / 2, y0 + dX2 / 2, "ancilla", color=PINK_E)
    x = 0
    for i, w in enumerate((dX2, dX2, dX2, p["dZ2"])):
        rect(ax, x, y0 + dX2, w, dX2, NAVY, "white", lw=0.8); txt(ax, x + w / 2, y0 + 1.5 * dX2, str(i + 1), color="white")
        x += w
    rect(ax, 0, y0 + 2 * dX2, W, dX2, PINK, PINK_E); txt(ax, W / 2, y0 + 2.5 * dX2, "ancilla", color=PINK_E)
    for k in range(p["n"] // 2):
        xs = k * sw
        for yb, a_y, lab in ((H - bank, H - bank, f"S{k + 1}"), (0, bank - dX, f"S{k + 3}")):
            rect(ax, xs, yb, sw, bank, BEIGE, BEIGE_E, z=3)
            txt(ax, xs + sw / 2, yb + bank / 2 + (6 if yb else -6), lab)
            rect(ax, xs, a_y, dX, dX, TEAL, TEAL_E, z=4); txt(ax, xs + dX / 2, a_y + dX / 2, "A", color="white")
        if b:
            for yy in (H - bank - b, bank):
                rect(ax, xs, yy, b, b, YEL, YEL_E, z=4); txt(ax, xs + b / 2, yy + b / 2, "B")
    arrows(ax, W, H, f"W = {W}", f"H = {H}")
    titles(ax, W, H, title, q)
    return W, H


# Litinski, Quantum 3, 205 (2019), Fig. 17 (step 4), central level-2 region, in the units of that figure;
# d_X2 = 25 sites is 21.8 units.
U = 21.8 / 25
LIT = dict(
    patches=[(50.5, 390.6, 72.3, 412.4, "1"), (77.3, 390.6, 99.0, 412.4, "2"),
             (104.1, 390.6, 125.8, 412.4, "3"), (130.9, 390.6, 142.8, 412.4, "4")],
    out=[(50.5, 415.6, 72.3, 443.0), (77.3, 415.6, 99.1, 443.0)],
    ancilla=[(35.3, 365.6, 142.9, 387.3), (104.1, 415.6, 158.1, 437.3)],
    spots=[(20.1, 360.1, 32.1, 387.3, "m"), (20.1, 390.5, 47.3, 402.5, "m"), (20.1, 405.8, 47.3, 417.7, "0"),
           (146.1, 385.1, 173.3, 397.1, "0"), (146.1, 400.4, 173.3, 412.3, "m"), (161.3, 415.6, 173.3, 442.8, "m")],
    chan_left=[(16.8, 402.5), (16.8, 390.6), (16.9, 360.1), (4.9, 360.1), (4.9, 390.5), (1.9, 390.5), (1.9, 402.5), (4.9, 402.5)],
    chan_right=[(176.5, 400.4), (176.5, 412.3), (176.5, 442.8), (188.5, 442.8), (188.5, 412.3), (191.5, 412.3),
                (191.5, 400.4), (188.5, 400.4)],
    box=(1.4, 356.5, 191.9, 446.5))
BAND_L, BAND_R = (390.5, 402.5), (400.4, 412.3)


def draw_L(ax, p):
    bw, bh = (p["dX"] + 4 * p["dZ"]) * U, 3 * p["dX"] * U
    x_min, x_max = LIT["box"][0] - bw, LIT["box"][2] + bw
    y_top, y_bot = min(BAND_L[0], BAND_R[0]) - bh, max(BAND_L[1], BAND_R[1]) + bh
    X = lambda x: (x - x_min) / U
    Y = lambda y: (y_bot - y) / U
    W, H = (x_max - x_min) / U, (y_bot - y_top) / U
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    rect(ax, 0, 0, W, H, "#f5f7f9", GREY_E, z=1)

    def R(x0, y0, x1, y1, fc, ec=None, z=3, ls="-", lw=0.7):
        rect(ax, X(x0), Y(y1), (x1 - x0) / U, (y1 - y0) / U, fc, ec, lw=lw, z=z, ls=ls)

    C = lambda x0, y0, x1, y1: (X((x0 + x1) / 2), Y((y0 + y1) / 2))
    for a in LIT["ancilla"]:
        R(*a, PINK, PINK_E); txt(ax, *C(*a), "ancilla", color=PINK_E)
    for (*a, lab) in LIT["patches"]:
        R(*a, NAVY, "white", lw=0.8); txt(ax, *C(*a), lab, color="white")
    for a in LIT["out"]:
        R(*a, NAVY, "white", lw=0.8); txt(ax, *C(*a), "out", color="white")
    for poly in (LIT["chan_left"], LIT["chan_right"]):
        ax.add_patch(Polygon([(X(x), Y(y)) for x, y in poly], closed=True, fc=YEL_L, ec=YEL_E, lw=0.7, zorder=3))
    R(x_min + bw, BAND_L[0], LIT["chan_left"][5][0], BAND_L[1], YEL_L, YEL_E)
    R(LIT["chan_right"][5][0], BAND_R[0], LIT["box"][2], BAND_R[1], YEL_L, YEL_E)
    for (*a, kind) in LIT["spots"]:
        R(*a, YEL, YEL_E, z=4, ls=(0, (1.5, 1.2)), lw=0.9)
        txt(ax, *C(*a), r"$m$" if kind == "m" else "0")
    for x, y, k in ((x_min, BAND_L[0] - bh, 1), (x_min, BAND_L[1], 2), (LIT["box"][2], BAND_R[0] - bh, 3),
                    (LIT["box"][2], BAND_R[1], 4)):
        R(x, y, x + bw, y + bh, BEIGE, BEIGE_E, z=3); txt(ax, *C(x, y, x + bw, y + bh), f"S{k}")
    arrows(ax, W, H, f"W ≈ {W:.0f}   (enclosing rectangle)", f"H ≈ {H:.0f}")
    titles(ax, W, H, "(a) L", QL)
    return W, H


S = 0.0122  # inches per data-qubit site (common scale of the three panels)
bwL = (L["dX"] + 4 * L["dZ"]) * U
WL = (LIT["box"][2] - LIT["box"][0] + 2 * bwL) / U
HL = (max(BAND_L[1], BAND_R[1]) - min(BAND_L[0], BAND_R[0]) + 2 * 3 * L["dX"] * U) / U
W1, H1 = width(D1), 6 * D1["dX"] + 3 * D1["dX2"]
W2, H2 = width(D2), 6 * D2["dX"] + 3 * D2["dX2"] + 2 * D2["dp2"]
FW, FH, gap, base = 6.6, 3.0, 0.42, 0.3
fig = plt.figure(figsize=(FW, FH))
x0 = 0.02
axL = fig.add_axes([x0 / FW, (base + (H2 - HL) * S / 2) / FH, WL * S / FW, HL * S / FH]); draw_L(axL, L)
x1 = x0 + WL * S + gap
ax1 = fig.add_axes([x1 / FW, (base + (H2 - H1) * S / 2) / FH, W1 * S / FW, H1 * S / FH]); draw_D(ax1, D1, "(b) D1", Q1)
x2 = x1 + W1 * S + gap
ax2 = fig.add_axes([x2 / FW, base / FH, W2 * S / FW, H2 * S / FH]); draw_D(ax2, D2, "(c) D2", Q2)
out = sys.argv[1] if len(sys.argv) > 1 else "fig_architectures.pdf"
fig.savefig(out)
print("saved", out, "qubits L/D1/D2", QL, Q1, Q2, "W", round(WL), W1, W2, "H", round(HL), H1, H2)
