"""Fig. 5: sequence for one supplied T state in L, D1 and D2.

Example values: d_X = d_p2 = 15, d_m = 7, d_m2 = 13, R = 10, Y readout (t_Y = floor(d/2) + 2 = 9 cycles), no queueing.
L: output slot released at departure (Sec. IV-C), d_m2-cycle transport to a |m> spot; its decoding is hidden by the
correction patch. D1: the slot is held until merge, decoding and readout are finished. D2: the slot is held for the
handoff (d_p2 cycles); the buffer is held until its readout ends. A new distillation may start d_m cycles before the
slot is free. usage: python3 fig_timeline.py fig_timeline.pdf
"""
import sys
from style import plt, TEAL, TEAL_E, YEL, YEL_E, PINK, PINK_E, GREY, GREY_E, NAVY, BEIGE, BEIGE_E, INK, MUTED
from matplotlib.patches import Rectangle

dX = dp2 = 15
dm, dm2, R = 7, 13, 10
tY = dp2 // 2 + 2
att = 6 * dm
ROWS = ["Source slot", "Transport", "Spot / buffer", "Core merge", "Decode / readout", "Supplier"]
Y = {r: len(ROWS) - 1 - i for i, r in enumerate(ROWS)}
H = 0.56


def bar(ax, row, x0, x1, fc, ec=None, text=None):
    ax.add_patch(Rectangle((x0, Y[row] - H / 2), x1 - x0, H, fc=fc, ec=ec or fc, lw=0.9))
    if text:
        ax.text(x0 + 1.5 if x1 - x0 > 25 else (x0 + x1) / 2, Y[row], text, ha="left" if x1 - x0 > 25 else "center",
                va="center", color=INK)


def note(ax, row, x, s):
    ax.text(x, Y[row], s, color=MUTED, va="center")


def panel(ax, title, free):
    ax.set_xlim(0, 70); ax.set_ylim(-0.6, len(ROWS) - 0.45)
    ax.set_xticks(range(0, 71, 10)); ax.set_yticks([Y[r] for r in ROWS]); ax.set_yticklabels(ROWS)
    ax.tick_params(length=2.5)
    ax.grid(axis="x", color="#eeeeee", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(title, loc="left", pad=12, color=INK)
    ax.axvline(free, color=TEAL, ls=":", lw=1.2)
    ax.text(free + 1.2, len(ROWS) - 0.45, f"slot free: {free}", color=TEAL, va="bottom")
    ax.set_xlabel("Cycles from input readiness")


fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.2), sharey=True)
ax = axes[0]; panel(ax, "L", 0)
ax.plot([0, 0], [Y["Source slot"] - H / 2, Y["Source slot"] + H / 2], color=TEAL, lw=2.2)
note(ax, "Source slot", 1.2, "0 cycles (released at departure)")
bar(ax, "Transport", 0, dm2, YEL, YEL_E, f"{dm2}")
bar(ax, "Spot / buffer", dm2, 2 * dm2 + 1, YEL, YEL_E, "spot")
bar(ax, "Core merge", dm2, 2 * dm2, PINK, PINK_E)
bar(ax, "Decode / readout", 2 * dm2, 2 * dm2 + R, GREY, GREY_E)
note(ax, "Decode / readout", 2 * dm2 + R + 1.5, "decode (hidden)")
bar(ax, "Supplier", 0, att, BEIGE, BEIGE_E, "next attempt")

ax = axes[1]; free1 = dm2 + R + tY; panel(ax, "D1", free1)
bar(ax, "Source slot", 0, free1, TEAL, TEAL_E)
note(ax, "Transport", 2, "not used"); note(ax, "Spot / buffer", 2, "not used")
bar(ax, "Core merge", 0, dm2, PINK, PINK_E)
bar(ax, "Decode / readout", dm2, dm2 + R, GREY, GREY_E)
bar(ax, "Decode / readout", dm2 + R, free1, NAVY)
bar(ax, "Supplier", free1 - dm, free1 - dm + att, BEIGE, BEIGE_E, "next attempt")

ax = axes[2]; h = max(dX, dp2); panel(ax, "D2", h)
bar(ax, "Source slot", 0, h, TEAL, TEAL_E)
note(ax, "Transport", 2, "not used")
bar(ax, "Spot / buffer", h, h + dm2 + R + tY, YEL, YEL_E)
bar(ax, "Core merge", h, h + dm2, PINK, PINK_E)
bar(ax, "Decode / readout", h + dm2, h + dm2 + R, GREY, GREY_E)
bar(ax, "Decode / readout", h + dm2 + R, h + dm2 + R + tY, NAVY)
bar(ax, "Supplier", h - dm, h - dm + att, BEIGE, BEIGE_E, "next attempt")
for a in axes[1:]:
    a.tick_params(axis="y", length=0)
fig.subplots_adjust(wspace=0.07)
out = sys.argv[1] if len(sys.argv) > 1 else "fig_timeline.pdf"
fig.savefig(out)
print("saved", out, "D1 slot free", free1, "D2 slot free", h)
