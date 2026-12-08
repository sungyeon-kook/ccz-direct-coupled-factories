"""Sec. V-B and App. B: area of D1 and D2 relative to L under the 120-cycle limit for every re-optimized condition.
usage (from code/): python3 analysis/sensitivity_summary.py"""
import csv
from pathlib import Path

CASES = [("reference", "corrected_results", "lit"), ("Y-readout fault", "sensitivity/y_fault", "lit"),
         ("R = 20", "sensitivity/y_fault_R20", "lit"), ("20% target margin", "sensitivity/y_fault_margin20", "lit"),
         ("Stim anchor q = p", "corrected_results", "q1_abs_d7"), ("Stim anchor q = 5p", "corrected_results", "q5_abs_d7"),
         ("merge-ancilla height 2 dX2", "sensitivity/hook2", "lit"), ("p = 1e-4", "corrected_results", "p4")]


def best(path, key, name, cap=120):
    rows = [r for r in csv.DictReader(open(Path(path) / f"validated_front_{key}_{name}.csv")) if float(r["cycles"]) <= cap]
    return min(rows, key=lambda r: float(r["qubits"])) if rows else None


for label, path, key in CASES:
    b = {k: best(path, key, k) for k in ("L", "D1", "D2")}
    s = "  ".join(f"{k} {int(float(r['qubits'])):>6,} @ {float(r['cycles']):5.1f}" if r else f"{k} -" for k, r in b.items())
    L = float(b["L"]["qubits"])
    rat = "  ".join(f"{k}/L {float(b[k]['qubits']) / L:.2f} ({1 - float(b[k]['qubits']) / L:.0%} smaller)" for k in ("D1", "D2") if b[k])
    print(f"{label:27s} {s}   {rat}")
