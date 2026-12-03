#!/usr/bin/env python3
"""Token-wise comparison like `spiff -r <rel>`: numbers within relative tolerance, text exact."""
import sys, re, math
num = re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$')
def toks(p): return open(p).read().split()
a, b = toks(sys.argv[1]), toks(sys.argv[2]); rel = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
if len(a) != len(b): print(f"DIFFER token count {len(a)} vs {len(b)}"); sys.exit(1)
worst = 0.0; bad = 0; first = None
for i, (x, y) in enumerate(zip(a, b)):
    if x == y: continue
    if num.match(x) and num.match(y):
        fx, fy = float(x), float(y)
        r = abs(fx - fy) / max(abs(fx), abs(fy), 1e-300)
        worst = max(worst, r)
        if r > rel and abs(fx - fy) > 1e-12:
            bad += 1; first = first if first is not None else (i, x, y)
    else:
        bad += 1; first = first if first is not None else (i, x, y)
print(("OK   " if bad == 0 else "FAIL ") + f"{sys.argv[1].split('/')[-1]:40s} max rel diff {worst:.2e}" + ("" if bad == 0 else f", {bad} tokens beyond {rel:g}, first {first}"))
sys.exit(1 if bad else 0)
