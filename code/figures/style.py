"""Common style of Figs. 3-6: Times-like serif (Liberation Serif) at 10 pt, matching the body text."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "Liberation Serif",
    "mathtext.fontset": "cm",
    "font.size": 10,
    "pdf.fonttype": 42,
    "axes.linewidth": 0.8,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
})

TEAL, TEAL_E = "#247d83", "#195f64"
YEL, YEL_E = "#f5d998", "#a98433"
YEL_L = "#fbecc4"
PINK, PINK_E = "#f4d7d2", "#ad5b50"
GREY, GREY_E = "#e8ebef", "#b6bec8"
NAVY = "#304967"
BEIGE, BEIGE_E = "#f2e0c5", "#ab8959"
INK = "#253343"
MUTED = "#5b6b7c"
ZC = "#c2410c"          # Z boundary
