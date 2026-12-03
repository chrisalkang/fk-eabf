# FK-eABF — inputs and settings reference

Complete option reference and working example inputs for **both** supported
front ends:

- **GROMACS + PLUMED** — the `FKERNELABF` bias action (`src/forcekernel.cpp`)
- **NAMD + Colvars** — the `fk` bias (`colvars-port/colvarbias_fk.{cpp,h}`)

Scope: what to write in an input file, what each option means and what the code
default is. **Failure modes and diagnosis** live in
[`FK_eABF_GOTCHAS_AND_TIPS.md`](FK_eABF_GOTCHAS_AND_TIPS.md) (symptom → cause → fix, plus a
condensed parameter table); **build/install** in [`README.md`](README.md),
[`colvars-port/README.md`](colvars-port/README.md) and gotchas §15. This file does not repeat those.

Option lists below are read off the source
(`registerKeywords()` in `src/forcekernel.cpp`; `get_keyval()` calls in
`colvars-port/colvarbias_fk.cpp`). If you change either, update this file.

---

## 0. The thing that bites first: defaults ≠ recommended

| | code default | what the campaigns use | why |
|---|---|---|---|
| `BIASFACTOR` / `biasFactor` | **1.0** (pure ABF) | **10** (PLUMED), 14 (λ-elABF) | γ=1 converges slowest: the *worst* RMSD at equal time in a sweep over γ; γ=2–64 plateaus. The converged FES barely depends on γ (tips §7) |
| `SIGMA` / `sigma0` | unset → adaptive warmup | **always set** | reproducibility; the adaptive warmup is a testing feature, not for production runs |
| `SIGMA_MIN` / `sigmaMin` | none (Silverman alone) | **always set**, and never left out from 3D up; at or above √(kT/κ) on spring axes | the only width floor, as in OPES; without it the results stay correct but from three CVs up the run slows and converges more slowly; before 2026-10-28 the widths also stopped at √(kT/κ) |

Everything else can usually be left alone. The three above change results.

---

## 1. Units and conventions — the two engines differ

| | PLUMED | Colvars |
|---|---|---|
| Angles | **radians** | **native degrees** |
| Lengths | nm | Å |
| Energy | kJ/mol | kcal/mol |
| Spring | `KAPPA` directly, energy/CV² | **implied**: `extendedFluctuation` σ_ext, κ = kT/σ_ext² |
| Extended mass | derived from `TAU`: m = κτ²/4π² | `extendedMass`, or via `extendedTimeConstant` |
| Non-periodic λ bounds | `LAMBDA_MIN` / `LAMBDA_MAX` (BAOAB walls) | **must** set `reflectingLowerBoundary` / `reflectingUpperBoundary` explicitly |
| Where the extended coord is declared | on the **bias** (`FKERNELABF`) | on the **colvar** (`extendedLagrangian on`) |

The last two rows are the usual porting bugs. PLUMED reflects a non-periodic
fictitious coordinate on its own; Colvars does not, and a missing reflecting
flag lets λ walk out of the domain.

A σ that is correct in one engine is wrong in the other by the unit factor:
σ = 0.2 rad (PLUMED) ≈ 11.5° (Colvars).

---

## 2. GROMACS + PLUMED

### 2.1 Options

**Extended-system coupling**

| keyword | type | default | meaning |
|---|---|---|---|
| `ARG` | required | — | the CVs to bias, 1 to 8. The action runs at every step: a `STRIDE` other than 1 is refused. |
| `KAPPA` | required in practice | — | spring constant(s), energy/CV². Coupling is ½κ(z−λ)²; equilibrium fluctuation √(kT/κ). One value or one per CV. |
| `TAU` | compulsory | `0.5` | oscillation period of the extended particle (PLUMED time). Mass m = κτ²/4π². |
| `FRICTION` | compulsory | `8.0` | Langevin friction on λ (1/PLUMED time). (Colvars' `extendedLangevinDamping` defaults to 1 ps⁻¹.) |
| `SEED` | compulsory | `123456789` | seed of λ's thermostat stream. Give each replica its own; the MD seed does not reach it. A restart continues the saved stream. |
| `TEMP` | compulsory | `-1` | −1 = take kT from the host engine (GROMACS 2024+ supplies it). Set only to override. |

**Kernel representation**

| keyword | type | default | meaning |
|---|---|---|---|
| `SIGMA` | optional | adaptive | base bandwidth(s), Gaussian σ (METAD/OPES convention, exp(−d²/2σ²)). **Set it in every production run.** Omit → measured from CV variance (a testing feature). |
| `ADAPTIVE_SIGMA_STRIDE` | optional | `500` | unbiased MD steps used to measure σ. **During warmup the action does nothing** — no spring, no deposition, no bias. Unused if `SIGMA` is given, but still part of the restart fingerprint. |
| `SIGMA_MIN` | optional | none | smallest kernel width, as in OPES; one value or one per CV. **Recommended: set it.** Without it the widths follow Silverman's rule with no floor (a warning with three or more CVs): correct, but from 3D up the kernel pools keep growing and the run slows down and converges more slowly, so set it there. Before 2026-10-28 the default was √(kT/κ) and the widths also stopped at √(kT/κ); a `SIGMA_MIN` at or above √(kT/κ) gives the same widths as then. |
| `SIGMA_MAX_FACTOR` | compulsory | `4.0` | per-kernel σ capped at this × σ₀_anchor (`SIGMA`, or the warmup value, fixed for the run). On a periodic CV every width is also capped at min(period/6, period/(2·`NSIGMACUT`)), π/4 rad for a dihedral at the default cutoff (since 2026-10-25; before, period/6), so that no kernel reaches the antipode of its centre, where its force would jump. A wider `SIGMA` (up to period/4) is kept as the anchor with a warning; `SIGMA_MIN` above the limit is rejected. With an explicit `SIGMA`, a `SIGMA_MIN` above `SIGMA_MAX_FACTOR` × `SIGMA` is refused too; only the warmup width has its cap raised. |
| `NO_SILVERMAN` | flag | off | disables Silverman n_eff shrinkage of σ_merge. Note: an explicit `SIGMA` pins σ₀ but σ_merge is *still* rescaled ~σ₀·n_eff^(−1/(d+4)) unless this flag is set. Ablation only; for a constant width set `SIGMA_MIN` = `SIGMA` instead. |
| `PACE` | compulsory | `5` | accumulate a force sample every PACE steps |
| `THRESH` | compulsory | `1.0` | merge threshold in Mahalanobis distance; new sample merges when Σ(dᵢ/σᵢ)² < THRESH². Higher → fewer kernels. 1.0 = OPES default; leave it there (gotchas §5). |
| `NSIGMACUT` | compulsory | `4.0` | radial cutoff of every kernel. The kernel is shifted so that its value and slope vanish there (φ = e^(−d²/2) − v_c − v_c(c² − d²)/2, v_c = e^(−c²/2)), so the force has no step at the cutoff. On a periodic CV it also sets the widest kernel allowed, min(period/6, period/(2·`NSIGMACUT`)). |

**Exploration (density boost on λ)**

| keyword | type | default | meaning |
|---|---|---|---|
| `BIASFACTOR` | compulsory | `1.0` | γ ≥ 1. γ=1 → pure ABF. γ>1 adds F_ex = −c·∇Z/(Z₀+Z) with c = kT(γ−1), pushing λ out of well-sampled basins. Z from the frozen λ-kernel field; Z₀ = spatial median of Z over frozen centres, refreshed every `REFRESH_STRIDE`. CZAR is unchanged, but the sampled ensemble is not. |
| `Z0_SAMPLE_CAP` | compulsory | `256` | centres used for the Z₀ median per refresh. 0 = all (exact median); ≥ 8 = deterministic splitmix64(id) sample. 1–7 are rejected (Z₀ needs 8 densities, so exploration could never start). |

**Dynamics cadence — not a cost knob**

| keyword | type | default | meaning |
|---|---|---|---|
| `REFRESH_STRIDE` | compulsory | `500` | period at which the applied field is re-frozen from the live pool. The bias is read **only** from that snapshot, so this sets the timescale on which F_ABF and F_explore update — **it changes the dynamics of λ and so the finite-time estimates**, though not the free energy CZAR estimates in the limit. Set it by how slow and fragile the system is (§4 below; gotchas §6). No bias is applied before the first freeze. A restart whose state file carries a different value is rejected. |

**Domain**

| keyword | type | default | meaning |
|---|---|---|---|
| `LAMBDA_MIN` / `LAMBDA_MAX` | required with a non-periodic CV | — | λ-domain bounds (BAOAB walls), one value per CV. The entries of periodic CVs are read and ignored: their domain is the period. |

**Safety caps** (rarely fire; check the log for their warning, gotchas §8)

| keyword | type | default | meaning |
|---|---|---|---|
| `MUXCLAMP` | compulsory | `500.0` | clamp on each λ-side force sample before deposition (\|f\| ≤ MUXCLAMP per component), so kernel means stay within it too; the z-side samples CZAR uses are not clamped. One warning is logged when more than 1% of the deposited sample components are clipped. Absolute PLUMED force units. Fine for O(1)-scaled CVs. |
| `MAXFORCE` | compulsory | `500.0` | cap on combined non-spring λ force (F_ABF + F_explore), applied in the BAOAB half-kick so the two can cancel before saturating. One warning is logged if it caps more than 1% of the axis-steps (since 2026-10-21). |

**Neighbour list** (expert)

| keyword | type | default | meaning |
|---|---|---|---|
| `NONLIST` | flag | off | disable the neighbour lists for evaluation and merging, and the k-d tree of the merge search (debug only) |
| `NLIST_PARAMETERS` | optional | `3.0 0.5` | cutoff_factor, skin_factor. Validated at parse: cutoff_factor > 1, cutoff_factor·NSIGMACUT² ≥ (2·THRESH)², skin_factor within the OPES bound 1.16 − 1/√cutoff_factor. |

**Output and restart**

| keyword | type | default | meaning |
|---|---|---|---|
| `CZARSTRIDE` | optional | — | write `{label}.czar_kernels_{step:08d}.dat`, consumed by `czar_integrate` to recover A(z). A snapshot of the last step is also written at the end of the run (with or without `CZARSTRIDE`) when samples were deposited after the last one. Snapshots are written to `.tmp` and renamed, so a failed write leaves no partial file. |
| `KERNELSTRIDE` | optional | — | λ-pool snapshot `{label}.kernels_{step:08d}.dat` (diagnostic) |
| `STATESTRIDE` | optional | CZARSTRIDE, else 10·REFRESH_STRIDE | restart state; overwrites `{label}.state.dat` (format 14; formats 11–14 are read). On RESTART the loaded file is kept as `bck.last.{label}.state.dat`, replaced at the next restart. A write that fails leaves the state file as it was and is retried at the next write. The state is also written at engine checkpoints and at the end of the run, and records the last processed step and its z, so a GROMACS `-cpi` restart that re-runs that step is exact. Those states are also kept as `{label}.state.cpt.dat` (the end-of-run one unless the engine wrote a checkpoint at its last step), and the one before as `{label}.state.cpt_prev.dat`; after a crash, when the state file is ahead of the checkpoint GROMACS resumes from, the one of that step is loaded instead. With PLUMED 2.11's `CHECKPOINT` action the state is also stored in PLUMED's checkpoint, and a restart from one takes it from there. With GROMACS 2025 every checkpoint gets a state with PLUMED 2.9.5+/2.10.1+, which clear the checkpoint flag after each step; with PLUMED 2.9.3, 2.9.4 or 2.10.0 only the first one does. A restart with no state matching the resume step is refused (gotchas §14); on a restart from a state of another time than the MD, a λ more than 5 thermal widths √(kT/κ) from z is reset to z. A run without a state (no RESTART, or RESTART_ALLOW_FRESH without a state file) moves an earlier run's FK files to `bck.<N>.<name>`, with PLUMED's own backups; with replicas the file names carry PLUMED's suffix. |
| `KERNELINFOSTRIDE` | optional | `REFRESH_STRIDE` | pool diagnostics in `{label}.kernelinfo.dat`, a PLUMED fields file (`time`, `step`, `M`, `neff`, σ_merge, nlist size, gauge; read the columns by name). Keep this on for any scaling study — it is what lets M(t) be separated from dimension afterwards. |
| `RESTART_ALLOW_FRESH` | flag | off | if RESTART is set but the state file is missing, warn and start fresh instead of erroring. Default OFF — a missing state file under RESTART is a hard error. Opt in for restartable job scripts. |
| `NOZEROMEAN` | flag | off | disables the zero-mean gauge fix on periodic axes. See §2.1a. |
| `ZEROMEAN` | flag | off | applies the gauge with more than two arguments, where it is off by default because its cost grows with the number of periodic axes and the dimension. Cannot be combined with `NOZEROMEAN`. |
| `NOKERNELINFO` | flag | off | suppress the kernelinfo stream |
| `WALKERS_MPI` | flag | off | multiple walkers: the replicas of a multi-replica run (`plumed driver --multi`, or GROMACS `-multidir` with an MPI build) share their samples and hold the same kernels; each applies the field to its own λ. Needs `SIGMA` and the same settings in all walkers (refused otherwise), and a different `SEED` per walker (`SEED=@replicas:{...}`; warned otherwise). Each walker writes its own files with the replica suffix; the CZAR files are the same in all of them. A restart takes all walkers from states of the same step, or all from one state without the suffix (refused otherwise). PLUMED only. |

**Output components:** `fk.bias`, `fk.force2` (|F_ABF + F_explore|² post-clamp),
`fk.Vex` (exploration potential c_ex·ln(1+Z/Z₀)), and, one per CV, `fk.<cv>_fict` (the
fictitious coordinate λ) and `fk.<cv>_springforce` (the spring force F = κ(z − λ) on λ).
`fk.bias`, `fk.<cv>_springforce` and the force on the atoms use λ at the start of the
step; `fk.<cv>_fict` and `fk.Vex` report λ after it (one step later), so a COLVAR row
pairs zₙ with λₙ₊₁. Walls on λ need that later λ. The λ of the row's own step is
λₙ = zₙ − F/κ (wrapped into the domain on a periodic CV).

`FKERNELABF` cannot be inside an `UPDATE_IF ... END` block; it is refused there (gotchas §16).
Other actions in the block, such as `PRINT`, are unaffected.

> **Print `fk.<cv>_springforce` in every production run.** It costs one column
> per CV and it is the *only* thing that makes eABF/MBAR reweighting possible
> after the fact — that estimator conditions on λ, and it needs λ of the same
> step as z, λₙ = zₙ − F/κ. `fk.<cv>_fict` is one MD step later, and at a print
> stride that cannot be undone. Several archived campaigns had to be re-run for
> want of a λ column.

### 2.1a The zero-mean gauge on periodic axes (`NOZEROMEAN`, `ZEROMEAN`)

By default, with one or two arguments, the mean of ĝ around each **periodic** axis,
on every slice of the other axes, is subtracted from ĝ before ĝ is applied (above two
arguments it is off unless `ZEROMEAN` is given, as in the Colvars port, because its cost
grows with the number of slices). The applied field then has no net circulation around
any periodic axis (∮dA = 0, to the accuracy of the quadrature on the grid slices), as the
gradient of a single-valued free energy has none; the estimator itself does **not**
ensure this. Without it a constant offset drives λ around the loop, the resulting drag is
read back as mean force, and the offset decays only slowly (not at all without friction
on λ). The correction is necessary for a single-valued free energy but not sufficient in
two or more dimensions: it removes the curl carried by the slice means, but not curl with
zero mean on every slice, which shrinks as the estimate converges but need not vanish at
a finite bandwidth. It is computed on the quadrature grid and interpolated between slices,
the one interpolated part of the applied force. In the kernel-info file, `<cv>_gauge` is
the mean over slices and `<cv>_grms` the RMS of the slice corrections (about zero); the
mean can be near zero while individual slices still carry a correction.

`NOZEROMEAN` reproduces runs made without the gauge; when comparing against one,
either set the flag or expect a constant offset on the affected axis.

**Colvars/NAMD:** the same per-slice gauge is the keyword `zeroMeanPeriodic`
(default `on` for at most 2 colvars, `off` above because the quadrature cost
grows as ~periodic axes × kernels × 13^d per refresh; `on` is honoured in any
dimension).

### 2.2 Example input — 2-CV ADP, the validated best case

```
# FK-eABF on alanine dipeptide (phi, psi). Validated parameter set.
LOAD FILE=./forcekernel.so
WHOLEMOLECULES ENTITY0=1-22

phi: TORSION ATOMS=5,7,9,15
psi: TORSION ATOMS=7,9,15,17

fk: FKERNELABF ...
    ARG=phi,psi
    KAPPA=500.0,500.0          # sqrt(kT/kappa) = 0.07 rad = 4 deg at 298 K
    SIGMA=0.17,0.17            # base width, set explicitly (no adaptive warmup)
    SIGMA_MIN=0.0705,0.0705    # just above sqrt(kT/kappa) = 0.07041 rad
    BIASFACTOR=10.0            # NOT the code default (1.0 = pure ABF)
    SEED=1                     # one per replica
    CZARSTRIDE=250000          # land a snapshot on the final step
    KERNELSTRIDE=1000000
    STATESTRIDE=1000000
    KERNELINFOSTRIDE=5000
...

PRINT STRIDE=500 ARG=phi,psi,fk.phi_fict,fk.psi_fict,fk.phi_springforce,fk.psi_springforce,fk.bias,fk.force2,fk.Vex FILE=COLVAR
```

Run it (the `LD_PRELOAD` is **mandatory** — without it GROMACS silently picks
up a different PLUMED kernel):

```bash
export PLUMED_KERNEL=/path/to/libplumedKernel.so
LD_PRELOAD=$PLUMED_KERNEL gmx mdrun -s md.tpr -plumed plumed.dat -deffnm md
czar_integrate -i fk.czar_kernels_01000000.dat -o pmf.dat -g 120
# 1D to 3D: deterministic running sum / Poisson integration, identical to Colvars ABF/eABF up to
# 2026-05-22 (NAMD 3.0.2) on a fully covered grid; above 3D the network route (marginals).
```

### 2.3 Example input — 6-CV, fixed widths

At four or more CVs fix the width (`SIGMA_MIN` = `SIGMA`, wider than in low
dimension) so that kernels merge and the pool stays bounded (gotchas §1). These
are the widths of the alanine-tripeptide 6D runs:

```
LOAD FILE=./forcekernel.so
WHOLEMOLECULES ENTITY0=1-42

phi1: TORSION ATOMS=5,7,9,15
phi2: TORSION ATOMS=15,17,19,25
phi3: TORSION ATOMS=25,27,29,35
psi1: TORSION ATOMS=7,9,15,17
psi2: TORSION ATOMS=17,19,25,27
psi3: TORSION ATOMS=27,29,35,37

fk: FKERNELABF ...
    ARG=phi1,phi2,phi3,psi1,psi2,psi3
    KAPPA=500.0,500.0,500.0,500.0,500.0,500.0
    SIGMA=0.3,0.3,0.3,0.3,0.3,0.3
    SIGMA_MIN=0.3,0.3,0.3,0.3,0.3,0.3
    BIASFACTOR=10.0
    SEED=1
    CZARSTRIDE=500000
    KERNELINFOSTRIDE=5000
    STATESTRIDE=500000
...
```

At a fixed σ the pool saturates near (2π/σ)^d kernels, so in a study across
dimensions, **dimension and pool size M are not separable** — keep
`KERNELINFOSTRIDE` on so M(t) can be recovered later.

---

## 3. NAMD + Colvars

The split matters: **the extended coordinate is a property of the colvar, the
kernel machinery is a property of the bias.** Where FK's force samples come from:
- **geometric extended CV:** FK computes the spring force κ(z−λ) itself, from λ and z of the
  same step (it does not read `total_force()`);
- **external/alchemical CV (κ = 0):** dU/dλ, a TI sample;
- **ordinary (non-extended) CV:** the total force, which Colvars reports one step late; FK pairs
  it with the coordinates of the step it belongs to.

### 3.1 Colvar-level settings of an extended axis

| keyword | why FK needs it |
|---|---|
| `extendedLagrangian on` | gives the colvar the fictitious coordinate λ that FK drives. **Required for an external (alchemical) colvar**: without it that is a hard error ("must use extendedLagrangian so FK can drive it"). An ordinary geometric colvar without it is accepted and biased directly (above; tips sheet §11). |
| `extendedFluctuation σ_ext` | sets the spring implicitly, κ = kT/σ_ext². A geometric extended CV must end up with a finite positive spring constant or FK errors out. |
| `extendedMass`, `extendedTimeConstant`, `extendedLangevinDamping` | the λ thermostat/inertia (Colvars' equivalents of `TAU`/`FRICTION`) |
| `subtractAppliedForce` | no effect on FK's samples on geometric extended axes (FK computes the spring force itself), but part of the restart fingerprint on every axis, and it sets what `colvars.traj` reports as `ft_<name>`: the spring force κ(z − λ) when on, the spring plus the applied force when off. On ordinary axes, `on` subtracts the forces of **all** biases on the colvar (walls included), so the walls are left out of the PMF; `off` makes FK subtract only its own force, so a wall acting inside the boundaries stays in the PMF. Outside `lowerBoundary`/`upperBoundary` (both set) FK applies no force and deposits nothing, so walls at the boundaries stay out either way. |
| `outputTotalForce` | not required: FK enables the total force itself on ordinary axes; on an alchemical axis it takes −dE/dλ from the engine, and Colvars enables the total force of such a colvar itself. Useful for diagnostics. |
| `width` | Colvars' CV scale; σ and boundaries are in these units |
| `reflectingLowerBoundary` / `reflectingUpperBoundary` | **explicit in Colvars.** PLUMED reflects non-periodic λ automatically; Colvars will not. |

### 3.2 `fk { }` bias options

| keyword | notes |
|---|---|
| `name` | bias label |
| `colvars` | which CVs this bias acts on (one FK bias can take several) |
| `updateBias` | default `on`; `off` freezes deposition (replay/analysis) |
| `CZARestimator` | omitted → resolves to `on` when ≥1 geometric non-external extended CV is present, else `off`. Explicit `on`/`off` always wins. |
| `outputFreq`, `historyFreq` | bias output and `.czar.hist` cadence |
| `pace` | PLUMED `PACE` |
| `refreshStride` | PLUMED `REFRESH_STRIDE` |
| `biasFactor` | PLUMED `BIASFACTOR` |
| `sigma0` | PLUMED `SIGMA`, **per CV**; recommended: set it |
| `sigmaMin` | PLUMED `SIGMA_MIN`, per CV, optional: the only width floor (none without it). Recommended: set it, and never leave it out from 3D up. Before 2026-10-28 the floor on an extended axis was max(`sigmaMin`, `extendedFluctuation`), and an ordinary axis without `sigmaMin` had none. A `sigmaMin` above the width cap raises the cap; above the periodic width limit min(period/6, period/(2·`nsigmaCut`)) on a periodic axis it is rejected (period/6 before 2026-10-25). |
| `sigmaMaxFactor` | PLUMED `SIGMA_MAX_FACTOR` |
| `thresh`, `nsigmaCut` | PLUMED `THRESH`, `NSIGMACUT` |
| `maxForce`, `muxClamp` | PLUMED `MAXFORCE`, `MUXCLAMP`, per CV |
| `noSilverman` | PLUMED `NO_SILVERMAN` |
| `adaptiveSigmaStride` | PLUMED `ADAPTIVE_SIGMA_STRIDE` |
| `nlistSkin`, `z0SampleCap` | `nlistSkin` (default 1.0) is added to the neighbour-list radius in kernel widths (nsigmaCut + nlistSkin; 2·thresh + nlistSkin for merging); it has no direct PLUMED equivalent (closest to `NLIST_PARAMETERS`' cutoff_factor, not its skin_factor) and changes speed only. `z0SampleCap` is PLUMED `Z0_SAMPLE_CAP` (0 or ≥ 8; 1–7 are rejected because exploration could never start) |
| restart from another time | Colvars itself refuses a restart in which a colvar has moved by more than half its `width` from the value saved in the state; PLUMED resets a λ more than 5 thermal widths from z instead. |
| `zeroMeanPeriodic` | inverse of PLUMED `NOZEROMEAN`; default on through 2D (see §2.1a). When the bias has a periodic colvar, a restart with the other setting is refused, as in PLUMED; without one the setting has no effect and is not checked. |
| temperature | A restart at a different temperature is refused, as in PLUMED: the pools hold mean forces and densities of the old temperature. The temperature checked is the target temperature when the bias is initialized; a change during the run that the engine passes to Colvars stops the run with an error. NAMD does not pass a `langevinTemp` changed between `run` commands (its proxy sets the temperature at start-up only), so FK cannot detect that change; only a later restart, through the fingerprint, refuses it. States of earlier development versions, which recorded neither, are refused, and so is a state with widths outside the floor and cap. |
| `smp` | Colvars SMP feature toggle |

### 3.3 Example input — two geometric extended CVs (angle + distance)

Note native units throughout: degrees for the angle, Å for the distance, so
`sigma0` carries one value in each.

```tcl
colvarsTrajFrequency    5000
colvarsRestartFrequency 5000

colvar {
  name hinge
  width 1.0
  lowerBoundary 0.0
  upperBoundary 180.0
  reflectingLowerBoundary on          # non-periodic: Colvars needs these
  reflectingUpperBoundary on
  extendedLagrangian       on
  extendedFluctuation      2.0      # degrees -> kappa = kT/2.0^2
  extendedTimeConstant     100
  extendedLangevinDamping  1.0
  subtractAppliedForce     on
  outputValue on
  outputTotalForce on
  outputAppliedForce on
  angle {
    group1 { atomNumbers 5 }
    group2 { atomNumbers 9 }
    group3 { atomNumbers 17 }
  }
}

colvar {
  name separation
  width 0.1
  lowerBoundary 0.0
  upperBoundary 50.0
  reflectingLowerBoundary on          # non-periodic: Colvars needs these
  reflectingUpperBoundary on
  extendedLagrangian       on
  extendedFluctuation      0.1        # Angstrom
  extendedTimeConstant     100
  extendedLangevinDamping  1.0
  subtractAppliedForce     on
  outputValue on
  outputTotalForce on
  outputAppliedForce on
  distance {
    group1 { atomNumbers 5 }
    group2 { atomNumbers 17 }
  }
}

fk {
  name          fk_angle_distance
  colvars       hinge separation
  updateBias    on
  CZARestimator on
  outputFreq    5000
  historyFreq   5000
  pace          5
  refreshStride 500
  biasFactor    10.0
  sigma0        5.0    0.5           # per CV: degrees, Angstrom
  sigmaMin      2.0    0.1           # always set it; here it equals extendedFluctuation
  maxForce      100.0  100.0
  muxClamp      100.0  100.0
  nsigmaCut     4.0
  thresh        1.0
}
```

### 3.4 Example input — alchemical λ plus a geometric CV (λ-elABF)

One FK bias on both axes, replacing native `abf` + `metadynamics`. The κ=0
alchemical axis is where `sigmaMin` matters most: it sets how well the steep
endpoint forces are resolved and how reproducible the ΔG is. This is the configuration λ-ABF requires — it has no PLUMED equivalent.

```tcl
colvarsTrajFrequency    5000
colvarsRestartFrequency 5000

# Alchemical lambda: external parameter, kappa = 0, mean force = dU/dlambda (TI).
colvar {
    name l
    extendedLagrangian      on
    extendedMass            150000
    extendedLangevinDamping 1000
    lowerBoundary 0
    upperBoundary 1
    reflectingLowerBoundary on
    reflectingUpperBoundary on
    width 0.01
    subtractAppliedForce on
    alchLambda { }
    outputTotalForce
    outputAppliedForce
}

# Geometric dihedral: real extended-Lagrangian spring, kappa = kT/5^2.
colvar {
    name theta
    width 5
    extendedLagrangian  on
    extendedFluctuation 5            # degrees
    subtractAppliedForce on
    dihedral {
        group1 { atomNumbers 4 }
        group2 { atomNumbers 3 }
        group3 { atomNumbers 2 }
        group4 { atomNumbers 1 }
    }
}

fk {
    name          fk_el
    colvars       l theta
    updateBias    on
    CZARestimator on
    historyFreq   250000
    biasFactor    14.0
    sigma0        0.03  7.0          # lambda-width, theta-width (deg)
    sigmaMin      0.01  5.0          # set it; it matters most on the kappa=0 axis
}
```

---

## 4. The `refreshStride` criterion

Set it by how slow and fragile the system is. A short stride hands the bias fresh
forces sooner; a long one gives the pool more time to reach a good estimate before
it pushes. The default 500 (PLUMED and Colvars) suits fast torsions (the paper used
1000). Slow or fragile systems need longer: membrane permeation ~1000 steps for a
small molecule and ~50,000 for a peptide, the RBP hinge 20,000 (it failed at 2000).
The CV's decorrelation time in an unbiased run is a guide. Raising
`extendedTimeConstant` does **not** substitute for it (gotchas §6).

---

## 5. Input-level checks before a production run

- `BIASFACTOR`/`biasFactor` set deliberately — the default is pure ABF; 5–20, start at 10.
- `SIGMA` and `SIGMA_MIN` (`sigma0`, `sigmaMin`) set on every CV; an adaptive `SIGMA` only for tests.
- `SIGMA_MIN`/`sigmaMin` set with three or more CVs and on κ=0 axes (never left to Silverman there); at or above √(kT/κ) on spring axes unless narrower kernels are meant.
- `CZARSTRIDE` set for intermediate snapshots (the final step gets one at the end of the run).
- `SEED` distinct for each replica (PLUMED), so the replicas' λ noise is independent.
- `fk.<cv>_springforce` in the `PRINT` line (PLUMED) — the only route to retrospective eABF/MBAR reweighting
  (λ of the same step as z, λ = z − F/κ) and to the coupling check.
- `KERNELINFOSTRIDE` on for anything where pool size might later need separating from another variable.
- `refreshStride` set for how slow and fragile the system is, not left at the default without thought.
- Coupling checked in the first few ns and over the run (mandatory): the histogram of z − λ fitted with a
  Gaussian and compared with N(0, √(kT/κ)), sd(z − λ)/σ_ext 1.0–1.3; the spread of κ(z − λ) ≈ √(κ·kT), with
  no tails at 10–20×. Path CVs: node spacing even and no sharp bends, before running. See
  `FK_eABF_GOTCHAS_AND_TIPS.md` §3, "Check the coupling in every run".
- Cap warnings checked in the log (`MAXFORCE` on more than 1% of axis-steps, `MUXCLAMP` on more than 1% of deposited sample components).
- Colvars: `outputAppliedForce on`, so the applied force is in the trajectory for diagnosis.
- Non-periodic CVs: `LAMBDA_MIN`/`LAMBDA_MAX` (PLUMED; one value per CV, periodic ones included) or
  `reflecting*Boundary` (Colvars), inside the range the CV can physically reach; no walls on the biased CV
  inside its range.
- Units converted when porting between engines (rad↔deg, nm↔Å, kJ↔kcal).
- `LD_PRELOAD=$PLUMED_KERNEL` on the GROMACS command line.
