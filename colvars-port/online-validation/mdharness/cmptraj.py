#!/usr/bin/env python3
"""Compare two fkmd trajectories record by record (last evaluation per MD step wins: a run boundary
replays its step).  usage: cmptraj.py a.traj b.traj [label] [tol] [--steps FIRST:LAST]
Exit 0 iff both files are complete and agree: rows of one width in both files, integer step columns
and finite values, the same set of steps (with --steps, exactly FIRST..LAST), and every compared field
bitwise equal, or within tol.  Prints the verdict, the first divergence and max |diff|."""
import sys, math
args = sys.argv[1:]; steps = None
if "--steps" in args:
    i = args.index("--steps"); steps = tuple(int(x) for x in args[i + 1].split(":")); del args[i:i + 2]
pa, pb = args[0], args[1]
label = args[2] if len(args) > 2 else ""
tol = float(args[3]) if len(args) > 3 else 0.0
def bad(kind, why): print(f"{kind} {label}: {why}"); sys.exit(1)
def load(p):
    recs = {}; width = None
    with open(p) as fh:
        for n, line in enumerate(fh, 1):
            f = line.split()
            if not f: continue
            if width is None: width = len(f)
            if len(f) != width: bad("MALFORMED", f"{p} line {n} has {len(f)} fields, the first row {width}")
            try:
                [int(x) for x in f[:3]]; vals = [float(x) for x in f[3:]]
            except ValueError: bad("MALFORMED", f"{p} line {n} is not a trajectory row")
            if not all(math.isfinite(v) for v in vals): bad("MALFORMED", f"{p} line {n} has a non-finite value")
            recs[int(f[0])] = f   # later (re-)evaluation of the same step overrides
    if not recs: bad("INCOMPLETE", f"{p} has no rows")
    if width < 4: bad("MALFORMED", f"{p} has no value columns")
    return recs
a, b = load(pa), load(pb)
if len(next(iter(a.values()))) != len(next(iter(b.values()))):
    bad("MALFORMED", f"the files have rows of different widths")
sa, sb = set(a), set(b)
if sa != sb:
    oa, ob = sorted(sa - sb), sorted(sb - sa)
    bad("INCOMPLETE", f"{len(oa)} steps only in {pa}{f' (first {oa[0]})' if oa else ''}, "
                      f"{len(ob)} only in {pb}{f' (first {ob[0]})' if ob else ''}")
if steps is not None and sa != set(range(steps[0], steps[1] + 1)):
    bad("INCOMPLETE", f"steps {min(sa)}..{max(sa)} ({len(sa)} of them), expected every step "
                      f"{steps[0]}..{steps[1]}")
first = None; maxd = 0.0; nd = 0
for s in sorted(sa):
    # skip md_step (0), it (1), continuing flag (2)
    for x, y in zip(a[s][3:], b[s][3:]):
        if x != y:
            nd += 1
            d = abs(float(x) - float(y)); maxd = max(maxd, d)
            if first is None: first = s
if first is None:
    print(f"IDENTICAL {label}: {len(sa)} steps compared, bitwise equal"); sys.exit(0)
if maxd <= tol:
    print(f"WITHIN-TOL {label}: max|diff|={maxd:.3e} <= {tol:g} ({nd} fields differ, first at step {first})"); sys.exit(0)
print(f"DIFFER {label}: first divergence at step {first}, {nd} differing fields, max|diff|={maxd:.3e}, steps={len(sa)}")
sys.exit(1)
