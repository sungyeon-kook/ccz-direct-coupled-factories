"""Fig. 6: physical qubits versus output period (validated fronts, p = 1e-3, target 5.3e-11, R = 10).
Each curve gives the shortest output period achievable with at most the given number of qubits.
usage (from code/): python3 figures/fig_fronts.py corrected_results fig_fronts.pdf"""
import csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from style import plt, INK

R = Path(sys.argv[1] if len(sys.argv) > 1 else "corrected_results")
out = sys.argv[2] if len(sys.argv) > 2 else "fig_fronts.pdf"
COL = {"L": "#1f3a5f", "D1": "#c0532b", "D2": "#1b8a83"}
fig, ax = plt.subplots(figsize=(3.1, 2.1))
for k in ("L", "D1", "D2"):
    rows = sorted(((float(r["qubits"]), float(r["cycles"])) for r in csv.DictReader(open(R / f"validated_front_lit_{k}.csv"))))
    xs, ys = [q / 1000 for q, _ in rows], [t for _, t in rows]
    ax.step(xs, ys, where="post", color=COL[k], lw=1.6, label=k)
ax.axhline(120, color="#8a8f96", ls=":", lw=0.9)
ax.text(59.5, 123, "120 cycles", ha="right", va="bottom", color="#5b6b7c")
ax.set_xlim(18, 60); ax.set_ylim(55, 300)
ax.grid(color="#eeeeee", lw=0.6); ax.set_axisbelow(True)
ax.set_xlabel("Physical qubits (thousands)"); ax.set_ylabel("Cycles per accepted CCZ")
ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.6, 1.02), handlelength=2.4, columnspacing=0.8, columnspacing=1.0)
ax.tick_params(length=2.5)
fig.savefig(out)
print("saved", out)
