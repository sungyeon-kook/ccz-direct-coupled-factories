"""Sec. V-C: Litinski's published two-level (15-to-1)x(15-to-1) T factories [Table 1 of arXiv:1905.06903].
Area of L from his component-area formula (twolevel15to1.py); area of the same distances with the suppliers attached
directly to the level-2 ancilla rows as in D1, counted with the same component accounting as Eq. (7):
  Q_D1 = 2 [ n A_s + (dX2 + 4 dZ2) dX2 + 2 dX2 W ],  A_s = (dX + 4 dZ) 3 dX + 2 dm,  W = max(dX2 + 4 dZ2, n/2 (dX + 4 dZ)).
Timing and output error are not re-evaluated."""
rows = [("1e-3", (11, 5, 5), (25, 11, 11), 6), ("1e-3", (13, 5, 5), (29, 11, 13), 6), ("1e-3", (17, 7, 7), (41, 17, 17), 6),
        ("1e-4", (9, 3, 3), (25, 9, 9), 4)]
for p, (dx, dz, dm), (dx2, dz2, dm2), n in rows:
    core = (dx2 + 4 * dz2) * 3 * dx2
    As = (dx + 4 * dz) * 3 * dx + 2 * dm
    iface = n * (dx + 4 * dz) * dm2 / 2 + 20 * dm2 ** 2 + 2 * dx2 * dm2
    QL = 2 * int(core + n * As + iface)
    W = max(dx2 + 4 * dz2, (n // 2) * (dx + 4 * dz))
    QD = 2 * (n * As + (dx2 + 4 * dz2) * dx2 + 2 * dx2 * W)
    print(f"p={p} n={n} ({dx},{dz},{dm})x({dx2},{dz2},{dm2}): L {QL:,}, interface share {iface/(core+n*As+iface):.1%}, "
          f"direct {QD:,} (reduction {1-QD/QL:.1%}), W={W}")
