#!/usr/bin/env python3
"""Compare an integrated FES (czar_integrate output, column A_czar) or a Colvars
.czar.pmf with the analytic PMF of the harness distance double well,
A(r) = h((r-r0)^2/w^2 - 1)^2 - 2 kT ln r  (atom free in 3D around a fixed anchor).
Usage: pmf_check.py <file> [column] [T]   (column 3 = A_czar of czar_integrate; 1 for .czar.pmf)"""
import sys, math
col = int(sys.argv[2]) if len(sys.argv) > 2 else 3
T = float(sys.argv[3]) if len(sys.argv) > 3 else 300.0
kT = 0.001987191 * T; h, r0, w = 3.0, 4.0, 1.0
def A(r):
    s = (r - r0) / w
    return h * (s * s - 1) ** 2 - 2 * kT * math.log(r)
pts = []
for line in open(sys.argv[1]):
    if not line.strip() or line.startswith('#'): continue
    f = line.split(); r, a = float(f[0]), float(f[col])
    if 2.7 <= r <= 5.3 and math.isfinite(a): pts.append((r, a))
ref = [A(r) for r, _ in pts]
off = sum(a - b for (r, a), b in zip(pts, ref)) / len(pts)
dev = [a - b - off for (r, a), b in zip(pts, ref)]
print(f"{len(pts)} points in r=[2.7,5.3]: RMS vs analytic {math.sqrt(sum(x*x for x in dev)/len(dev)):.3f} kcal/mol, max|dev| {max(abs(x) for x in dev):.3f}")
