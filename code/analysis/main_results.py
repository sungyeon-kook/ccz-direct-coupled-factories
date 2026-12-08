"""Tables 2 and 3 and the numbers of Sec. V-A from the validated fronts (p = 1e-3, target 5.3e-11, R = 10).
usage (from code/): python3 analysis/main_results.py corrected_results"""
import csv, sys
from pathlib import Path

R = Path(sys.argv[1] if len(sys.argv) > 1 else "corrected_results")
KEY = sys.argv[2] if len(sys.argv) > 2 else "lit"
NAMES = ("L", "D1", "D2")
num = lambda r: {k: float(v) for k, v in r.items()}
front = {k: [num(r) for r in csv.DictReader(open(R / f"validated_front_{KEY}_{k}.csv"))] for k in NAMES}
allv = {k: [num(r) for r in csv.DictReader(open(R / f"validated_{KEY}_{k}.csv")) if float(r["valid"]) == 1] for k in NAMES}


def best(rows, cap=float("inf")):
    c = [r for r in rows if r["cycles"] <= cap]
    return min(c, key=lambda r: (r["qubits"], r["cycles"])) if c else None


def dist(r, name):
    l1 = f"({int(r['dx1'])}, {int(r['dz1'])}, {int(r['dm1'])}); {int(r['dp1'])}"
    l2 = f"({int(r['dx2'])}, {int(r['dz2'])}, {int(r['dm2'])}); " + (str(int(r["dp2"])) if name != "D1" else "-")
    return l1, l2


print("Tables 2 and 3")
for label, cap in (("period <= 120", 120), ("period <= 160", 160), ("min. area", float("inf"))):
    b = {k: best(front[k], cap) for k in NAMES}
    for NAME in NAMES:
        r = b[NAME]
        l1, l2 = dist(r, NAME)
        ratio = r["qubits"] / b["L"]["qubits"]
        vol = r["qubits"] * r["cycles"] / (b["L"]["qubits"] * b["L"]["cycles"])
        print(f"  {label:14s} {NAME:2s} n={int(r['n'])}  L1 {l1:16s} L2 {l2:18s} {int(r['qubits']):>7,} qubits "
              f"{r['cycles']:6.1f} cycles  pout {r['pout'] / 1e-11:.2f}e-11  area/L {ratio:.2f} ({1 - ratio:+.0%} saving)"
              + (f"  volume/L {vol:.2f}" if cap < float("inf") else ""))

print("\nIdentical (15, 5, 7) suppliers, n = 4 (designs on the validated fronts)")
for NAME in NAMES:
    c = [r for r in front[NAME] if (r["n"], r["dx1"], r["dz1"], r["dm1"]) == (4, 15, 5, 7)]
    print(f"  {NAME:2s} " + ", ".join(f"{int(r['qubits']):,} qubits at {r['cycles']:.1f} cycles" for r in c))

b = {k: best(front[k], 120) for k in NAMES}
r = b["L"]
iface = r["n"] * (r["dx1"] + 4 * r["dz1"]) * r["dp2"] / 2 + 20 * r["dp2"] ** 2 + 2 * r["dx2"] * r["dp2"]
print(f"\nInterface share of L at 120 cycles: {2 * iface / r['qubits']:.1%}")
sup = lambda r: 2 * r["n"] * ((r["dx1"] + 4 * r["dz1"]) * 3 * r["dx1"] + 2 * r["dp1"])
print(f"D1 - D2 supplier area at 120 cycles: {sup(b['D1']) - sup(b['D2']):,.0f} qubits; "
      f"D2 buffers: {2 * b['D2']['n'] * b['D2']['dp2'] ** 2:,.0f} qubits")
