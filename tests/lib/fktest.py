#!/usr/bin/env python3
"""Helpers for tests/run_tests.sh: synthetic CZAR-consistent kernel pools with exact free energies, PLUMED inputs, and the
checks that compare czar_integrate / FK output with the exact answers.

  fktest.py pool NAME OUT             write a synthetic kernel pool (see POOLS)
  fktest.py check NAME FEL [TOL]      compare a czar_integrate output with the exact free energy of pool NAME
  fktest.py t1-check FEL TOL_RMS TOL_BARRIER   compare a PLUMED T1 run (1D double well + entropic term)
  fktest.py t2-check FEL TOL_RMS      compare a PLUMED T2 run (2D periodic surface)
  fktest.py t3-check FEL TOL_RMS      compare a PLUMED T3 run (2D: one periodic and one bounded axis)
  fktest.py literal-equal A B TOL     default vs --colvars-literal outputs agree after min-shift
  fktest.py islands DEFAULT ALLCOMP   default keeps one island (others nan); --all-components fills both
  fktest.py gap-check FEL             the two sides of the "gap" pool stay separate islands (one is nan)
  fktest.py same-values A B TOL       two czar outputs have the same free energy column
  fktest.py traj OUT                  prescribed 2-atom driver trajectory (600 frames)
  fktest.py far-kernel SRC FAR WRAPPED   a 1D periodic pool plus one kernel at z = 1e12, and plus that kernel wrapped
  fktest.py width-check STATE         adaptive mode: sigma0 equals sigma0_anchor (the base width is the warmup estimate)
  fktest.py scale-check Q S SCALE TOL merge widths of q and of q' = SCALE q agree after rescaling
  fktest.py colvars-width STATE       Colvars text state: sigma0 equals the anchor width
  fktest.py colvars-units HARNESS OUT  Colvars exports inferred units only for linear CVs
  fktest.py namd-noapply TRAJ STATE PACE   Colvars run with apply_force off: the one kernel holds the plain total force
  fktest.py grid NAME                 the -g value used for pool NAME
Every command prints one line "measured ... (tolerance ...)" and exits 0 on pass, 1 on fail.
"""
import sys, math
import numpy as np

PI = math.pi


def write_pool(path, dim, centers, mus, sigs, nks, periodic, lo, hi, kappa=None, extra=()):
    kappa = kappa if kappa is not None else [100.0] * dim
    hdr = ["kernel_form standard_gauss", f"dim {dim}", "kT 1", "kappa " + " ".join(f"{k:g}" for k in kappa),
           "periodic " + " ".join("1" if p else "0" for p in periodic),
           "domMin " + " ".join(f"{v:.17g}" for v in lo), "domMax " + " ".join(f"{v:.17g}" for v in hi),
           "sigma0 " + " ".join(f"{v:g}" for v in sigs[0]), "sigma_min " + " ".join(f"{v:g}" for v in sigs[0]),
           *extra, f"nkernels {len(nks)}"]
    with open(path, "w") as f:
        f.write("\n".join(hdr) + "\n")
        for c, m, s, n in zip(centers, mus, sigs, nks):
            f.write(" ".join([f"{n:.10g}"] + [f"{v:.12g}" for v in c] + [f"{v:.12g}" for v in m] + [f"{v:g}" for v in s]) + "\n")


def lattice(lo, hi, spacing, periodic):
    axes = []
    for a, b, h, p in zip(lo, hi, spacing, periodic):
        n = int(round((b - a) / h))
        axes.append(a + h * (np.arange(n) + 0.5) if p else np.linspace(a, b, n + 1))
    return np.array(np.meshgrid(*axes, indexing="ij")).reshape(len(lo), -1).T


# Each pool: exact A(z) (to a constant), its gradient, ln of the sampled density and its gradient, the lattice, the kernel
# width, which axes are TI (no density term: mu = -dA/dz there), the comparison region and the tolerance (kT).
def _gauss_barrier(z): return 3.0 * np.exp(-2.0 * z ** 2)
def _gauss_barrier_d(z): return -12.0 * z * np.exp(-2.0 * z ** 2)

POOLS = {
    "1d_flat": dict(dim=1, lo=[-3.0], hi=[3.0], per=[False], h=[0.04], sig=0.06,
                    A=lambda Z: _gauss_barrier(Z[:, 0]), dA=lambda Z: _gauss_barrier_d(Z[:, 0])[:, None],
                    lr=lambda Z: 0 * Z[:, 0], dlr=lambda Z: 0 * Z, region=lambda Z: np.abs(Z[:, 0]) <= 2.0, tol=0.05, g=121),
    "1d_restrained": dict(dim=1, lo=[-3.0], hi=[3.0], per=[False], h=[0.04], sig=0.06,
                    A=lambda Z: _gauss_barrier(Z[:, 0]), dA=lambda Z: _gauss_barrier_d(Z[:, 0])[:, None],
                    lr=lambda Z: -(_gauss_barrier(Z[:, 0]) + 1.5 * Z[:, 0] ** 2),
                    dlr=lambda Z: -(_gauss_barrier_d(Z[:, 0]) + 3.0 * Z[:, 0])[:, None],
                    region=lambda Z: np.abs(Z[:, 0]) <= 1.5, tol=0.08, g=121),
    "1d_periodic": dict(dim=1, lo=[-PI], hi=[PI], per=[True], h=[0.05], sig=0.08,
                    A=lambda Z: 2 * np.cos(Z[:, 0]) + 0.5 * np.sin(2 * Z[:, 0]),
                    dA=lambda Z: (-2 * np.sin(Z[:, 0]) + np.cos(2 * Z[:, 0]))[:, None],
                    lr=lambda Z: 0 * Z[:, 0], dlr=lambda Z: 0 * Z, region=lambda Z: np.ones(len(Z), bool), tol=0.05, g=126),
    "1d_ti": dict(dim=1, lo=[-3.0], hi=[3.0], per=[False], h=[0.04], sig=0.06, ti=[0], kappa=[0.0],
                    A=lambda Z: _gauss_barrier(Z[:, 0]), dA=lambda Z: _gauss_barrier_d(Z[:, 0])[:, None],
                    lr=lambda Z: -0.5 * Z[:, 0] ** 2, dlr=lambda Z: -Z, region=lambda Z: np.abs(Z[:, 0]) <= 2.0, tol=0.05, g=121),
    "2d_periodic": dict(dim=2, lo=[-PI, -PI], hi=[PI, PI], per=[True, True], h=[0.1, 0.1], sig=0.12,
                    A=lambda Z: np.cos(Z[:, 0]) + np.cos(Z[:, 1]) + 0.5 * np.cos(Z[:, 0] - Z[:, 1]),
                    dA=lambda Z: np.stack([-np.sin(Z[:, 0]) - 0.5 * np.sin(Z[:, 0] - Z[:, 1]),
                                           -np.sin(Z[:, 1]) + 0.5 * np.sin(Z[:, 0] - Z[:, 1])], 1),
                    lr=lambda Z: -0.5 * (np.cos(Z[:, 0]) + np.cos(Z[:, 1]) + 0.5 * np.cos(Z[:, 0] - Z[:, 1])),
                    dlr=lambda Z: -0.5 * np.stack([-np.sin(Z[:, 0]) - 0.5 * np.sin(Z[:, 0] - Z[:, 1]),
                                                   -np.sin(Z[:, 1]) + 0.5 * np.sin(Z[:, 0] - Z[:, 1])], 1),
                    region=lambda Z: np.ones(len(Z), bool), tol=0.05, g=63),
    "2d_ti": dict(dim=2, lo=[-2.5, -2.5], hi=[2.5, 2.5], per=[False, False], h=[0.08, 0.08], sig=0.1, ti=[1], kappa=[100.0, 0.0],
                    A=lambda Z: _gauss_barrier(Z[:, 0]) + 0.5 * Z[:, 1] ** 2,
                    dA=lambda Z: np.stack([_gauss_barrier_d(Z[:, 0]), Z[:, 1]], 1),
                    lr=lambda Z: -0.3 * (Z[:, 0] ** 2 + Z[:, 1] ** 2), dlr=lambda Z: -0.6 * Z,
                    region=lambda Z: np.all(np.abs(Z) <= 1.8, axis=1), tol=0.06, g=61),
    "3d_periodic": dict(dim=3, lo=[-PI] * 3, hi=[PI] * 3, per=[True] * 3, h=[0.2] * 3, sig=0.2,
                    A=lambda Z: np.cos(Z).sum(1), dA=lambda Z: -np.sin(Z),
                    lr=lambda Z: 0 * Z[:, 0], dlr=lambda Z: 0 * Z, region=lambda Z: np.ones(len(Z), bool), tol=0.15, g=31),
    "4d_network": dict(dim=4, lo=[-2.5, -PI, -PI, -PI], hi=[2.5, PI, PI, PI], per=[False, True, True, True],
                    h=[0.1, 2 * PI / 6, 2 * PI / 6, 2 * PI / 6], sig=None,
                    A=lambda Z: _gauss_barrier(Z[:, 0]), dA=lambda Z: np.concatenate([_gauss_barrier_d(Z[:, 0])[:, None], 0 * Z[:, 1:]], 1),
                    lr=lambda Z: 0 * Z[:, 0], dlr=lambda Z: 0 * Z, region=None, tol=0.3, g=None),
}


def make_islands(out):
    """Two disconnected patches of kernels (a gap of 1 unit with no kernel): a small and a large island."""
    lo, hi = [0.0, 0.0], [4.0, 2.0]
    a = lattice([0.2, 0.2], [1.0, 1.8], [0.1, 0.1], [False, False])
    b = lattice([2.0, 0.2], [3.8, 1.8], [0.1, 0.1], [False, False])
    C = np.concatenate([a, b])
    MU = -np.stack([C[:, 0] - 2.0, C[:, 1] - 1.0], 1)          # A = |z - (2, 1)|^2 / 2, flat density
    write_pool(out, 2, C, MU, np.full_like(C, 0.08), np.full(len(C), 50.0), [False, False], lo, hi)
    print(f"{out}: {len(C)} kernels in two islands")


def make_gap(out):
    """Two runs that never crossed, pooled: kernels on both sides of an unsampled gap of 7 widths, heavy
    (Nk 74-100 on the left, 10 times more on the right) and each obeying the CZAR identity on its side.  The
    relative density of the sides says nothing about A, so the sides must stay separate islands."""
    sig = 0.12
    C = lattice([-2.0, -1.0], [2.0, 1.0], [sig / 2, sig / 2], [False, False])
    C = C[np.abs(C[:, 0]) >= 3.5 * sig - 1e-9]
    lr = -0.3 * C[:, 1] ** 2
    N = 100.0 * np.exp(lr) * np.where(C[:, 0] > 0, 10.0, 1.0)
    MU = -np.stack([0.5 + 0 * C[:, 0], 0.6 * C[:, 1]], 1) - np.stack([0 * C[:, 0], -0.6 * C[:, 1]], 1)
    write_pool(out, 2, C, MU, np.full_like(C, sig), N, [False, False], [-3.0, -1.5], [3.0, 1.5])
    print(f"{out}: {len(C)} kernels on two sides of a gap of 7 widths")


def make_pool(name, out):
    if name == "islands": return make_islands(out)
    if name == "gap": return make_gap(out)
    P = POOLS[name]
    C = lattice(P["lo"], P["hi"], P["h"], P["per"])
    if name == "4d_network":
        sig = np.tile([0.2, 0.6, 0.6, 0.6], (len(C), 1))
    else:
        sig = np.full_like(C, P["sig"])
    lr = P["lr"](C); N = 100.0 * np.exp(lr - lr.max())
    keep = N >= 0.05
    C, sig, N = C[keep], sig[keep], N[keep]
    ti = P.get("ti", [])
    dens = P["dlr"](C).copy()
    for a in ti: dens[:, a] = 0.0          # a TI axis has no density term
    MU = -P["dA"](C) - dens                  # the CZAR identity at every kernel: A' = -mu - kT (ln rho)'
    extra = ("axis_estimator " + " ".join("ti" if a in ti else "czar" for a in range(P["dim"])),) if ti else ()
    write_pool(out, P["dim"], C, MU, sig, N, P["per"], P["lo"], P["hi"], kappa=P.get("kappa"), extra=extra)
    print(f"{out}: {len(N)} kernels")


def read_fel(path, dim):
    F = np.loadtxt(path, comments="#")
    return F[:, :dim], F[:, -1]


def rms_offset(a, b):
    d = a - b; d = d - d.mean(); return float(np.sqrt(np.mean(d * d)))


def result(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg); sys.exit(0 if ok else 1)


def check(name, path, tol=None):
    P = POOLS[name]; tol = P["tol"] if tol is None else float(tol)
    if name == "4d_network":
        F = np.loadtxt(path, comments="#"); m = (F[:, 0] == 0) & np.isfinite(F[:, 2])
        z, a = F[m, 1], F[m, 2]; sel = np.abs(z) <= 2.0
        r = rms_offset(a[sel], _gauss_barrier(z[sel]))
        result(r <= tol, f"one-axis marginal of axis 0: RMS {r:.3f} kT from exact over |z| <= 2 (tolerance {tol})")
    Z, A = read_fel(path, P["dim"])
    Ae = P["A"](Z); m = np.isfinite(A) & P["region"](Z)
    if m.sum() < 10: result(False, f"only {m.sum()} finite nodes in the comparison region")
    r = rms_offset(A[m], Ae[m])
    result(r <= tol, f"RMS {r:.3f} kT from exact over {m.sum()} nodes (tolerance {tol})")


def t1_check(path, tol_rms, tol_bar):
    Z, A = read_fel(path, 1); x = Z[:, 0]
    Ae = 4 * (x ** 2 - 1) ** 2 + 0.5 * np.log(10 * (1 + 0.8 * np.tanh(2 * x)))
    m = np.isfinite(A) & (Ae - Ae.min() <= 6.0)
    w = np.exp(-Ae[m]); off = np.sum(w * (A[m] - Ae[m])) / w.sum()
    r = float(np.sqrt(np.mean((A[m] - Ae[m] - off) ** 2)))
    fin = np.isfinite(A); bar = np.interp(0, x[fin], A[fin]) - np.interp(-1, x[fin], A[fin]); ex = 4.0 + 0.5 * (np.log(10.0) - np.log(10 * (1 - 0.8 * np.tanh(2.0))))
    ok = r <= float(tol_rms) and abs(bar - ex) <= float(tol_bar)
    result(ok, f"RMS {r:.3f} kT over {m.sum()} nodes within 6 kT (tolerance {tol_rms}); barrier {bar:.2f} vs exact {ex:.2f} (tolerance {tol_bar})")


def t2_check(path, tol):
    Z, A = read_fel(path, 2); x, y = Z[:, 0], Z[:, 1]
    Ae = 1.5 * np.cos(x) + 1.2 * np.cos(y) + np.cos(x - y + 0.5) + 0.7 * np.sin(2 * x) + 0.5 * np.cos(2 * y - 1)
    m = np.isfinite(A) & (Ae - Ae.min() <= 5.0)
    r = rms_offset(A[m], Ae[m])
    result(r <= float(tol), f"RMS {r:.3f} kT over {m.sum()} nodes within 5 kT (tolerance {tol})")


def t3_check(path, tol):
    Z, A = read_fel(path, 2); x, y = Z[:, 0], Z[:, 1]
    Ae = 1.5 * np.cos(x) + 0.7 * np.sin(2 * x) + 2.0 * (y ** 2 - 1) ** 2 + 0.8 * np.cos(x) * y
    m = np.isfinite(A) & (Ae - Ae.min() <= 5.0) & (np.abs(y) <= 1.4)
    if m.sum() < 10: result(False, f"only {m.sum()} finite nodes in the comparison region")
    r = rms_offset(A[m], Ae[m])
    result(r <= float(tol), f"RMS {r:.3f} kT over {m.sum()} nodes within 5 kT, |y| <= 1.4 (tolerance {tol})")


def literal_equal(a, b, tol):
    A = np.loadtxt(a, comments="#")[:, -1]; B = np.loadtxt(b, comments="#")[:, -1]
    if A.shape != B.shape or not np.all(np.isfinite(A)) or not np.all(np.isfinite(B)):
        result(False, f"outputs differ in shape or contain nan ({A.shape} vs {B.shape})")
    d = float(np.max(np.abs((A - A.min()) - (B - B.min()))))
    result(d <= float(tol), f"max |difference| {d:.2e} kT (tolerance {tol})")


def islands(a, b):
    A = np.loadtxt(a, comments="#")[:, -1]; B = np.loadtxt(b, comments="#")[:, -1]
    na, nb = int(np.isfinite(A).sum()), int(np.isfinite(B).sum())
    ok = 0 < na < nb and nb >= 1.5 * na
    result(ok, f"finite nodes: default {na} (largest island), --all-components {nb}")


def gap_check(path):
    Z, A = read_fel(path, 2)
    def finite_near(x):
        d = (Z[:, 0] - x) ** 2 + Z[:, 1] ** 2
        return bool(np.isfinite(A[np.argmin(d)]))
    l, r = finite_near(-1.0), finite_near(1.0)
    result(not (l and r), f"left side {'finite' if l else 'nan'}, right side {'finite' if r else 'nan'} "
           "(must not both be finite: the sides were never connected)")


def same_values(a, b, tol):
    A = np.loadtxt(a, comments="#")[:, -1]; B = np.loadtxt(b, comments="#")[:, -1]
    m = np.isfinite(A)
    d = float(np.max(np.abs(A[m] - B[m]))) if A.shape == B.shape and np.array_equal(m, np.isfinite(B)) else float("inf")
    result(d <= float(tol), f"max |difference| {d:.2e} (tolerance {tol})")


def far_kernel(src, far, wrapped):
    lines = open(src).read().splitlines()
    head = dict((l.split()[0], l.split()[1:]) for l in lines if l and not l[0].isdigit() and not l.startswith("#"))
    lo, hi = float(head["domMin"][0]), float(head["domMax"][0])
    sig = [l for l in lines if l and l[0].isdigit()][0].split()[3]
    for path, c in ((far, 1e12), (wrapped, lo + math.fmod(1e12 - lo, hi - lo))):
        out = ["nkernels %d" % (int(l.split()[1]) + 1) if l.startswith("nkernels") else l for l in lines]
        open(path, "w").write("\n".join(out + ["500 %.17g 0 %s" % (c, sig)]) + "\n")


def traj(out):
    rng = np.random.default_rng(7)
    with open(out, "w") as f:
        for t in range(600):
            d = (1.0 + 0.25 * math.sin(2 * PI * t / 150.0) + 0.02 * rng.standard_normal())
            f.write("2\n10.0 10.0 10.0\nX 0.0 0.0 0.0\n" + f"X {d:.10f} 0.0 0.0\n")


def state_key(path, key):
    for line in open(path):
        p = line.split()
        if p and p[0] == key: return [float(v) for v in p[1:]]
    raise SystemExit(f"FAIL key {key} not found in {path}")


def width_check(path):
    s0, an = state_key(path, "sigma0"), state_key(path, "sigma0_anchor")
    ratio = max(abs(a / b) for a, b in zip(s0, an))
    result(abs(ratio - 1.0) <= 1e-12, f"base width / warmup width = {ratio:.6f} (must be 1: the base width stays at the warmup estimate)")


def same_noise(a, b, tol):
    """the same generator words and lambda (s_fict, v_fict) within tol: the noise stream continued"""
    def keys(p):
        return {l.split()[0]: l.split()[1:] for l in open(p) if l.split() and l.split()[0] in ("s_fict", "v_fict", "RNG")}
    A, B = keys(a), keys(b)
    if len(A) != 3 or set(A) != set(B): result(False, "s_fict, v_fict or RNG missing")
    words = A["RNG"][:625] == B["RNG"][:625]
    d = max(abs(float(x) - float(y)) for k in ("s_fict", "v_fict") for x, y in zip(A[k], B[k]))
    result(words and d <= float(tol), f"generator words {'equal' if words else 'DIFFER'}, max |lambda, v difference| "
           f"{d:.2e} (tolerance {tol})")


def scale_check(q, s, scale, tol):
    a, b = state_key(q, "sigma_merge_snapshot"), state_key(s, "sigma_merge_snapshot")
    r = max(abs(y / (float(scale) * x) - 1.0) for x, y in zip(a, b))
    result(r <= float(tol), f"merge width of q' / (scale x merge width of q) - 1 = {r:.1e} (tolerance {tol})")


def colvars_width(path):
    s0 = an = None
    for line in open(path):
        p = line.split()
        if not p: continue
        if p[0] == "sigma0" and s0 is None: s0 = [float(v) for v in p[1:]]
        if p[0] == "anchor_present" and an is None and p[1] == "1": an = [float(v) for v in p[2:]]
    if s0 is None or an is None: result(False, "sigma0 or the anchor not found in the state")
    ratio = max(abs(a / b) for a, b in zip(s0, an))
    result(abs(ratio - 1.0) <= 1e-12, f"base width / warmup width = {ratio:.6f} (must be 1)")


def colvars_units(harness, outdir):
    import subprocess
    from pathlib import Path
    cfgdir = Path(__file__).resolve().parents[2] / "colvars-port/online-validation/mdharness/cfg"
    out = Path(outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    harness = str(Path(harness).resolve())
    distance = (cfgdir / "dist.in").read_text()
    angle = (cfgdir / "phi.in").read_text()
    squared_distance = (distance.replace("lowerBoundary 2.5", "lowerBoundary 6.25")
                        .replace("upperBoundary 5.5", "upperBoundary 30.25")
                        .replace("extendedFluctuation 0.1", "extendedFluctuation 1.0")
                        .replace("distance {", "distance {\n    componentExp 2"))
    custom_distance = (squared_distance.replace("    componentExp 2", "    name d")
                       .replace("  name r\n", "  name r\n  customFunction d*d\n"))
    cases = [("distance", distance, "native_length"), ("angle", angle, "degree"),
             ("squared-distance", squared_distance, "native"),
             ("squared-angle", angle.replace("dihedral {", "dihedral {\n    componentExp 2"), "native"),
             ("custom-distance", custom_distance, "native")]
    checked, unavailable = [], []
    for name, conf, expected in cases:
        work = out / name
        work.mkdir(exist_ok=True)
        (work / "input.in").write_text(conf)
        with (work / "harness.out").open("w") as log:
            run = subprocess.run([harness, "input.in", "run.traj", "cont", "2"], cwd=work,
                                 stdout=log, stderr=subprocess.STDOUT, timeout=30)
        if run.returncode:
            module_log = (work / "run.log").read_text()
            if name == "custom-distance" and "customFunction keyword is used, but the Lepton library is not available" in module_log:
                unavailable.append("customFunction: Lepton unavailable")
                continue
            result(False, f"{name}: harness exited {run.returncode}; see {work / 'run.log'}")
        fields = {}
        for line in (work / "run.fk1.czar").read_text().splitlines():
            parts = line.split()
            if parts and parts[0] in ("cv_unit", "nkernels"):
                fields[parts[0]] = parts[1:]
        if fields.get("cv_unit") != [expected] or int(fields.get("nkernels", ["0"])[0]) == 0:
            result(False, f"{name}: cv_unit={fields.get('cv_unit')}, expected {expected}, "
                   f"nkernels={fields.get('nkernels')}; see {work / 'run.fk1.czar'}")
        checked.append(name)
    result(True, f"unit labels correct for {', '.join(checked)}"
           + (f" ({'; '.join(unavailable)})" if unavailable else ""))


def periodic_width(path, period, ncut):
    # Every kernel of a PLUMED lambda-kernel snapshot must end before the antipode of its centre:
    # NSIGMACUT x sigma <= period / 2 on each (periodic) axis.
    hdr = [l for l in open(path) if l.startswith("#") and " Nk " in l][0].split()[1:]
    k = np.loadtxt(path, comments="#", ndmin=2)
    sig = k[:, [i for i, n in enumerate(hdr) if n.startswith("sig_")]]
    reach = float(ncut) * sig.max()
    # widths are printed to 6 decimals, so allow their rounding
    result(reach <= 0.5 * float(period) * (1 + 1e-5),
           f"widest kernel {sig.max():.6f}: support {reach:.6f} vs half period {0.5 * float(period):.6f}")


def czar_width(path, period, ncut):
    # The same test on a .czar file (estimator kernels): rows Nk, dim centers, dim means, dim widths.
    dim, w = None, 0.0
    for line in open(path):
        p = line.split()
        if not p or p[0].startswith("#"): continue
        if p[0] == "dim": dim = int(p[1]); continue
        try: float(p[0])
        except ValueError: continue
        if dim and len(p) >= 1 + 3 * dim: w = max(w, max(float(x) for x in p[1 + 2 * dim:1 + 3 * dim]))
    reach = float(ncut) * w
    result(dim is not None and reach <= 0.5 * float(period) * (1 + 1e-9),
           f"widest estimator kernel {w:.6f}: support {reach:.6f} vs half period {0.5 * float(period):.6f}")


def colvar_fields(path):
    for line in open(path):
        if line.startswith("#! FIELDS"): return line.split()[2:]
    result(False, f"no FIELDS line in {path}")


def spring_rows(path, kappa, period="0"):
    """fk.<cv>_springforce is kappa(z - lambda) of the row's bias; fk.<cv>_fict is lambda after the step, one row on"""
    names = colvar_fields(path); A = np.loadtxt(path, comments="#", ndmin=2)
    k, P = float(kappa), float(period)
    cvs = [n[3:-len("_springforce")] for n in names if n.startswith("fk.") and n.endswith("_springforce")]
    if not cvs: result(False, f"no fk.<cv>_springforce column in {path}")
    z = A[:, [names.index(c) for c in cvs]]
    lam = A[:, [names.index("fk." + c + "_fict") for c in cvs]]
    F = A[:, [names.index("fk." + c + "_springforce") for c in cvs]]
    bias = A[:, names.index("fk.bias")]
    def delta(a, b):
        d = a - b
        return d - P * np.round(d / P) if P > 0 else d
    e_bias = np.max(np.abs((0.5 * F * F / k).sum(axis=1) - bias))
    on = np.any(F != 0, axis=1)[1:]   # rows after the unbiased warmup
    e_prev = np.max(np.abs(k * delta(z[1:], lam[:-1])[on] - F[1:][on]))
    e_same = np.max(np.abs(k * delta(z[1:], lam[1:])[on] - F[1:][on]))
    seam = int(np.sum(np.abs(z[1:] - lam[:-1])[on] > 0.5 * P)) if P > 0 else 0
    ok = (on.sum() > 10 and e_bias <= 1e-12 * max(1.0, bias.max())
          and e_prev <= 1e-9 * np.max(np.abs(F)) and (P == 0 or seam > 0))
    result(ok, f"{len(A)} rows, {len(cvs)} CVs: bias = sum F^2/2kappa within {e_bias:.1e}; F = kappa(z - lambda of the row "
               f"before) within {e_prev:.1e} on {on.sum()} rows{f', {seam} across the period' if P > 0 else ''} (lambda "
               f"of the same row: off by up to {e_same:.2g})")


def namd_noapply(traj, state, pace):
    """apply_force off: no force reaches the colvars, and the mean force of the one kernel is the mean of the delayed
    total force (reported one row later) over the deposited steps"""
    head = [l for l in open(traj) if l.startswith("#")][0].split()[1:]
    A = np.loadtxt(traj, comments="#", ndmin=2)
    fa = [i for i, n in enumerate(head) if n.startswith("fa_")]
    ft = [i for i, n in enumerate(head) if n.startswith("ft_")]
    if len(ft) != 1: result(False, f"expected one total-force column in {traj}")
    lines = open(state).read().split("fk_lambda_pool {")[1].split("}")[0].strip().split("\n")
    nk = int(lines[0].split()[0])
    if nk != 1: result(False, f"expected one kernel in the pool, found {nk}")
    row = [float(v) for v in lines[-1].split()]
    d = (len(row) - 3) // 3                       # id, d centres, d mean forces, d widths, count, weight
    axis = [n for n in head if "fa_" + n in head].index(head[ft[0]][3:])   # the colvars, in the order of the bias
    n = int(round(row[1 + 3 * d]))
    raw = float(np.mean([A[int(pace) * (k + 1) + 1, ft[0]] for k in range(n)]))
    stored = row[1 + d + axis]
    applied = float(np.abs(A[:, fa]).max())
    ok = applied == 0.0 and n >= 5 and abs(stored - raw) <= 1e-9 * abs(raw)
    result(ok, f"no applied force in {len(A)} rows; mean force of the kernel {stored:.9g} against {raw:.9g} for the total "
               f"force of its {n} samples")


def same_rows(a, b):
    """every data row of b equals the row of a at the same time; b repeats the replayed step"""
    def rows(p): return [line.split() for line in open(p) if line.strip() and not line.startswith("#")]
    A = {r[0]: r for r in rows(a)}; B = rows(b)
    bad = [r[0] for r in B if A.get(r[0]) != r]
    times = {r[0] for r in B}
    result(not bad and len(B) > len(times) and times == set(A),
           f"{len(B)} rows, {len(B) - len(times)} replayed, equal to the continuous run's" if not bad
           else f"rows differ at times {bad[:5]}")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "pool": make_pool(*args)
    elif cmd == "check": check(*args)
    elif cmd == "t1-check": t1_check(*args)
    elif cmd == "t2-check": t2_check(*args)
    elif cmd == "t3-check": t3_check(*args)
    elif cmd == "literal-equal": literal_equal(*args)
    elif cmd == "islands": islands(*args)
    elif cmd == "gap-check": gap_check(*args)
    elif cmd == "same-values": same_values(*args)
    elif cmd == "traj": traj(*args)
    elif cmd == "far-kernel": far_kernel(*args)
    elif cmd == "width-check": width_check(*args)
    elif cmd == "same-noise": same_noise(*args)
    elif cmd == "scale-check": scale_check(*args)
    elif cmd == "colvars-width": colvars_width(*args)
    elif cmd == "colvars-units": colvars_units(*args)
    elif cmd == "periodic-width": periodic_width(*args)
    elif cmd == "czar-width": czar_width(*args)
    elif cmd == "spring-rows": spring_rows(*args)
    elif cmd == "same-rows": same_rows(*args)
    elif cmd == "namd-noapply": namd_noapply(*args)
    elif cmd == "grid": print(POOLS[args[0]]["g"])
    else: raise SystemExit(f"unknown command {cmd}")
