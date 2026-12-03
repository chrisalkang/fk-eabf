# FK-eABF — failure modes and tips (user reference)

What breaks, how it shows, and how to fix it, plus parameter advice for running **FK-eABF**
(force-kernel extended ABF). FK-eABF deposits Gaussian force kernels, applies a *frozen*
(lagged) Nadaraya-Watson bias to the extended coordinate λ, and recovers the free energy
**offline** from a CZAR estimator pool.

Keywords are given for the PLUMED `FKERNELABF` action (UPPERCASE) and the Colvars `fk { }`
bias (lowercase) where they differ, e.g. `THRESH` / `thresh`. Settings reference:
[`FK_EABF_INPUTS_AND_SETTINGS.md`](FK_EABF_INPUTS_AND_SETTINGS.md).

---

## Quick triage

| Symptom | Likely cause | Fix |
|---|---|---|
| FES blurry, basins washed out, scatter between runs | σ too wide (automatic σ, or a broad σ on rich sampling) | set `SIGMA`/`sigma0` and `SIGMA_MIN`/`sigmaMin` explicitly (§1) |
| FES blurry in 2D/3D only: narrow basins rounded, barriers low, range short | the grid route's kernel averaging at a coarse σ | `--method nn` (128 × 3 is enough in 2D/3D), or a smaller σ (§10, choosing the route) |
| FES too sharp, spurious density spikes | sharp σ on thin sampling | broaden σ (§1) |
| Kernel pool explodes, run slows down | no `SIGMA_MIN` from 3D up; at d ≥ 4 a narrow σ that rarely merges | set `SIGMA_MIN`; pin σ at d ≥ 4 (§1) |
| Histogram of z − λ wider than the thermal Gaussian; sd(z − λ) above 1.3 σ_ext over the run | λ hot, not tracking z | check the spring and lower `biasFactor` (§2, §3, §7) |
| "Atoms moving too fast" crashes; spring-force spikes of 10–20 × √(κ·kT) | the CV jumps (e.g. a path CV with uneven or sharply bent nodes) under a stiff spring | read the pattern (§3); soften the spring, reparametrize the path, or shorten dt (§4) |
| Peptide shot through the membrane, lipids pulled out with it | refresh too frequent for a fragile system: the bias pushes before its estimate is good | lengthen `refreshStride` (§6) |
| Molecule pulled apart or crushed along R_g or another bounded CV | the λ domain reaches values the molecule cannot take | set the λ bounds inside the physical range (§2) |
| CZAR mean force equals the applied force; force at one place depends on the direction of travel | driving faster than slow orthogonal motions relax | lengthen `refreshStride`, lower `biasFactor`, soften a stiff, heavy λ (§2, §6, §7) |
| Cap warning in the log (`MAXFORCE` on more than 1% of axis-steps, or `MUXCLAMP` on more than 1% of deposited sample components) | something else is wrong, or a stiff spring or a sharp alchemical endpoint | §8 |
| FES distorted or inverted near a wall | a wall on the biased CV inside its range | confine λ instead (§2) |
| 2D/3D FES on a long, narrow domain: sharp or extra minima along the long axis, minima against a wall of the narrow axis, stripes, replicas far apart | a CZAR field with curl; the equal-weight Poisson fit moves the error of the noisy axis into the other profile | check the field and weight the axes (§10, Poisson solve) |
| Alchemical/temperature ΔG absurd (e.g. −100 kcal/mol) | CZAR density term applied to a κ = 0 axis | TI only on κ = 0 axes (§11) |
| Alchemical ΔG scatters ~1 kcal/mol across seeds | λ `sigmaMin` floor too coarse for steep endpoints | tighten the floor, run replicas, report pure TI (§11) |
| ΔG wrong at an alchemical endpoint | `maxForce`/`muxClamp` clipping the true peak mean force | raise the cap; watch the clip-fraction warning (§8) |
| Colvars restart refused: "calculated value of colvar ... differs greatly from the value last read from the state file" | `colvarsRestartFrequency` ≠ NAMD `restartfreq`, so the state is from an earlier step | set them equal (§14) |
| Colvars FK on a colvar without `extendedLagrangian`: stuck in the starting basin, log keeps saying `(not armed)` | the basin holds fewer than 8 kernels, so exploration never arms | smaller `sigma0` (§11) |
| Colvars FK without `extendedLagrangian`: profile bent near the walls | a wall acting inside `lowerBoundary`/`upperBoundary` is in the measured total force | walls at the boundaries, or `subtractAppliedForce on` in the colvar (§11) |
| Colvars FK writes no `.czar` file | no extended axis, so `CZARestimator` defaults to off | `CZARestimator on` (§11) |
| `No rule to make target 'obj/colvarbias_fk.o'` | no `make depends` after `update-colvars-code.sh` | `make depends && make` (§15) |
| Run far slower than expected | too many ranks for the system; a huge pool; frequent pool/state writes; stale processes | §16 |

---

## 1. Kernel width σ — the main resolution knob

- **Always set `SIGMA`/`sigma0` and `SIGMA_MIN`/`sigmaMin` explicitly, per CV.** Omitting `SIGMA`
  (automatic mode) measures σ over a short unbiased warmup. That width varies from run to run (2.7–18.6°
  across seeds on a torsion), over-smooths the FES and, at high dimension, lets the pool explode. Automatic
  mode is a testing feature (tests, or a first look at an unfamiliar CV with a warmup of ~500 steps); no
  production run should use it.
- **How the width evolves.** `SIGMA` is the base width. Silverman shrinkage narrows the merge width as data
  accrue, σ_merge = `SIGMA`·(n_eff·(d + 2)/4)^(−1/(d+4)), down to `SIGMA_MIN`, the only floor (as in OPES).
  n_eff = (ΣN_k)²/ΣN_k² over the kernels, recomputed at each refresh: it measures how evenly the samples are
  spread over the kernels, not the number of samples. With an explicit `SIGMA`, a `SIGMA_MIN` above
  `SIGMA_MAX_FACTOR` × `SIGMA` is refused (PLUMED).
  - **For a constant width, set `SIGMA_MIN` = `SIGMA`**, usually at the lower bound of the CV's fluctuations
    (where `SIGMA_MIN` would have gone). `NO_SILVERMAN`/`noSilverman` is for ablations.
  - A constant width over-smooths only when it is set too large.
- **The rule depends on dimension.**
  - **d ≤ 3:** set `SIGMA` above `SIGMA_MIN` and let Silverman shrink σ towards it. Examples: alanine
    dipeptide (φ, ψ) 0.15/0.10 rad; the paper's widths, which need converting (×√2), are in the appendix.
  - **d ≥ 4:** **pin σ** (`SIGMA_MIN` = `SIGMA`), wider than in low d (Ala3 6D: 0.3 rad). Merging needs a new
    sample within `THRESH`·σ of a centre; in 4D only ~9% of a Gaussian cloud lies within 1σ (2D: ~39%), so
    narrow kernels rarely merge and the pool runs away (an automatic-σ 4-dihedral ADP run reached 97k CZAR
    kernels in 2 ns and was still growing; 2D: under 2k). Don't go so wide that the evaluation radius
    (`NSIGMACUT`·σ) holds many kernels: cost grows with that count.
- **Never leave `SIGMA_MIN` out from 3D up.** Without it the widths follow Silverman's rule with no floor. The
  results stay correct, but the space cannot be covered at the shrinking widths, so nearly every sample opens a
  new kernel, the pools keep growing, each step gets slower, and the run converges more slowly (Ala3 6D without
  a floor: 15× the z-kernels of `SIGMA_MIN` 0.3 after 0.4 ns, still growing linearly). FK warns in that case.
  In 1–2D Silverman levels off by itself once the sampled region is covered, but at a width set by `SIGMA`,
  `THRESH` and the sampled area, not one you chose. Before 2026-10-28 the widths also stopped at the spring's
  thermal width √(kT/κ) (`extendedFluctuation` in Colvars); a `SIGMA_MIN` at or above √(kT/κ) gives the same
  widths as then.
- **Match σ to sampling quality.** Rich sampling: sharpen σ for resolution. Thin sampling: broaden σ to
  regularize; sharp kernels on thin data give spurious spikes. The smoothing of a width floor (an error of order
  σ²) does not shrink with run length, so validate a resolution claim by narrowing σ and comparing, not by
  running longer.
- **Periodic CVs:** σ_anchor above a quarter of the period is rejected, and every kernel width is capped at
  min(period/6, period/(2·`NSIGMACUT`)): π/4 rad (45°) for a dihedral at the default cutoff. A kernel reaches
  `NSIGMACUT` widths, and one reaching past the antipode of its centre would make the force jump there.
- **Automatic mode, for tests only.** The base width is the CV's standard deviation over the unbiased warmup,
  kept for the rest of the run. In PLUMED the warmup steps apply no force and deposit nothing, and λ starts on z
  at the last of them. If the spread measured on an axis is below 1% of √(kT/κ) (PLUMED) or of `sigmaMin`
  (Colvars; without it, below 10⁻⁶ of the colvar's `width`), that width (or the colvar's `width`) becomes σ0,
  with a warning. Colvars' `adaptiveSigmaStride` counts the steps on which the bias runs, so with
  `timeStepFactor` N the warmup spans about N × `adaptiveSigmaStride` MD steps.

## 2. The extended coordinate λ: spring, mass, friction and bounds

λ is tied to the CV z by a spring, κ = kT/σ_ext² (PLUMED `KAPPA`; Colvars `extendedFluctuation` σ_ext).
Its mass follows from the oscillation period τ: m = κτ²/4π² (PLUMED `TAU`; Colvars
`extendedTimeConstant`, or `extendedMass`). Friction on λ: PLUMED `FRICTION`, Colvars
`extendedLangevinDamping`.

- **Defaults differ between engines.** PLUMED FK: `TAU` 0.5 ps, `FRICTION` 8 ps⁻¹. Colvars:
  `extendedTimeConstant` 200 fs, `extendedLangevinDamping` 1 ps⁻¹. Both have worked; the stronger
  PLUMED friction is the safer choice when FK's force is large.
- **Stiff springs are fine on fast CVs; on slow systems keep σ_ext closer to the CV's natural spread.**
  The paper used κ = 3000 kJ/mol/rad² on dihedrals (σ_ext ≈ 1.7°) with τ = 0.5 ps and 8 ps⁻¹ (appendix),
  and that works for torsions. For slow, collective CVs measure the CV's standard deviation in a short
  unbiased run and stay within a few times of it; BFEE2's 1° on angles and 0.1 Å on distances is a good
  reference for binding.
- **A stiffer spring is not free.** Halving √(kT/κ) costs ~4× the sampling (the spring-force variance grows
  like κ·kT).
- **Stiff and heavy is not safer, and can be harmful.** A spring that is too stiff, or a λ that is too heavy,
  does not give the real system the freedom to fluctuate around λ, and friction then contaminates the measured
  forces. With springs 5–25× tighter than the CVs' natural spread (0.25°/0.025 Å) and τ = 1 ps, λ on a binding
  distance weighed ~10,000 amu (~25 amu with BFEE2's settings). The ligand was dragged along λ's path: the
  spring force carried drag (2–6 kcal/mol/Å between inbound and outbound passes), CZAR's density term vanished,
  and CZAR just returned FK's applied force.
- **Use a per-CV spring when axes differ in stiffness** (e.g. a stiff separation with a soft orientation):
  match each CV's natural force scale.
- **Global CVs such as R_g can be biased.** Watch for degeneracy (many structures share one value), and set
  the λ domain (PLUMED `LAMBDA_MIN`/`LAMBDA_MAX`, Colvars boundaries) inside the range the molecule can
  physically reach, so the spring never tries to pull it apart or crush it.

### Walls and boundaries

- **Confine λ, never the CV it biases.** A wall on the biased CV inside its range, or on anything that CV
  biases or is related to, enters the CZAR mean force and biases it; confined windows of that kind will not
  stitch into a correct global PMF (stratify as in §9 instead). Two cases are fine:
  - an edge wall on the real CV at or beyond the λ boundary, to stop z straying out (chignolin: `harmonicWalls`
    on s at 0.06 and 0.95, with reflecting λ boundaries at the same points);
  - restraints on orthogonal coordinates, such as a tube on a path CV's distance z or flat-bottom walls that
    hold the membrane's phosphates in place.
- **Non-periodic λ needs reflection at its domain.** PLUMED reflects λ at `LAMBDA_MIN`/`LAMBDA_MAX` itself.
  In Colvars, `lowerBoundary`/`upperBoundary` define the domain but do not reflect: set
  `reflectingLowerBoundary on` and `reflectingUpperBoundary on`. `harmonicWalls` (and old `lowerWall`/`upperWall`
  entries) act on the physical CV by default (`bypassExtendedLagrangian`), so they do not confine λ;
  `bypassExtendedLagrangian off` makes a soft wall on λ, but the reflecting boundaries are the robust fix.
  External axes such as `alchLambda` need them too: with no spring, an escaped one is never pulled back.
- **Walls on a periodic CV go on λ** (`fk.<cv>_fict` in PLUMED).
- **A partial window of a periodic colvar is a flat axis** (Colvars). Boundaries that cover only part of a
  period make the axis non-periodic; values are mapped onto one period centred on the window, so the colvar's
  own seam (±180° for a dihedral window [60, 180]) does not split nearby values. The window may be at most half
  a period wide, or the input is refused; for wrapped kernels use the full period. A window that contains the
  seam, such as [100, 260], is refused too: the reflecting boundaries cannot confine λ where it wraps. Move the
  seam with the component's `wrapAround` (180 for that window).

## 3. Check the coupling in every run (mandatory)

When λ is thermal and tracks z, the stretch z − λ is Gaussian with standard deviation σ_ext = √(kT/κ), and the
spring force F = κ(z − λ), the sample FK stores, spreads by √(κ·kT) = kT/σ_ext around the local mean force.
Check both in the first few ns of every run and again as it goes on. A failed check is a red flag to
investigate, not a reason to kill the run at once: early in a run it can be transient, so judge it over time.

- **Get z − λ of the same step.**
  - PLUMED: print `fk.<cv>_springforce` (F) in every run; z − λ = F/κ. Not z − `fk.<cv>_fict` from one row:
    that λ is one MD step later (the error per frame is about 2π·Δt/τ of σ_ext, 2.5% at 2 fs and `TAU` 0.5 ps).
  - Colvars: z is the column `<name>` and λ is `r_<name>` of the same row of `colvars.traj`; `outputAppliedForce on`
    adds `fa_<name>`, the applied force on λ. `ft_<name>` is κ(z − λ) only with `subtractAppliedForce on`;
    otherwise it also holds the applied force, and κ(z − λ) = `ft_<name>` − `fa_<name>`.
  - On a periodic CV, take the minimum image of z − λ.
- **The Gaussian check.** For each CV, histogram z − λ over the run and in windows of a few ns, fit a Gaussian,
  and overlay the thermal one, N(0, σ_ext). This is the quickest visual test of how well the system is coupled.
  - Healthy: a Gaussian centred near 0, with sd(z − λ)/σ_ext of 1.0–1.3 over the run.
  - Above 1.3, judged over time: λ is hot and not tracking z.
  - Also compute the ratio for (z − λ) + F_applied/κ, with F_applied the applied force on λ (Colvars
    `fa_<name>`), which removes the stretch the applied force alone explains.
  - Heavy tails or extra peaks: the CV jumps (next bullet).
- **The spring-force tails.** In windows of a few ns compare F with √(κ·kT): its standard deviation; its 99.9th
  percentile and maximum; where the large values occur, binned along z, and their sign.
  - Healthy: standard deviation ≈ 1–1.3 × √(κ·kT), with tails like a Gaussian (99.9% within ~3.3×, the maximum
    over a few thousand frames ~4–5×).
  - Extreme: tails at 10–20 × √(κ·kT), especially if they don't shrink as the run goes on. These are CV jumps,
    not thermal fluctuations.
- **Read the pattern before changing anything.**
  - Both signs about equally, at particular z values: the CV itself jumps there (geometry, §4). Clamps and
    `maxForce` don't fix that, and it is not a start-up transient.
  - One sign, near a boundary or growing with the bias: the bias is pushing λ too hard. Check `biasFactor` (§7),
    the refresh (§6), the caps (§8) and the boundaries (§2).

## 4. Path CVs

s is a nearest-node interpolation, so it is never as smooth as a torsion or a distance, and a spring that is
stiff in s is stiff on whichever atoms dominate the path at that point. When z jumps, a stiff spring turns each
jump into a large force on the few atoms that carry the CV's gradient; with light hydrogens and 4 fs steps that
can crash the run.

**Example: chignolin, NAMD/Colvars.** Path CV s ∈ [0, 1] with `extendedFluctuation` 0.002
(κ = 168,911 kcal/mol per unit², √(κ·kT) ≈ 340 at 340 K), HMR and 4 fs.
- **Path 1 crashed** with "Atoms moving too fast" about once per 12 ns, always on the donor N31 and its
  hydrogen, which both distances that define the path share. The standard deviation of F was normal
  (370–430), but the tails reached 1200–3400 at the 99.9th percentile and up to 6500 (19×), did not
  shrink over 60 ns, and came only from mid-path (s 0.4–0.8), with both signs equally.
- **The cause was the path's nodes:** spacing 1.07–1.38 Å, with sharp turns between s 0.44 and 0.78.
  Near a sharp bend a small move of the shared donor changes which nodes are nearest, so s jumps.
- **Path 2 did not crash** (29 ns): its nodes are evenly spaced (1.25–1.26 Å) and bend gently, and its
  tails were 1200–2400.

Remedies, in rough order of preference:
1. **Check the nodes before running.** Spacing should be even (max/min ratio close to 1) and
   consecutive segments should not turn sharply. Reparametrize uneven paths to equal spacing, with the
   path's smoothing parameter matched to that spacing.
2. **Soften the spring on s.** Doubling σ_ext cuts κ 4× and the force per unit jump 2×. CZAR still
   corrects for the spring. For chignolin path 1, 0.004 gives κ = 42,228 and √(κ·kT) ≈ 170 (the final runs
   used 0.006). Replicas with different springs do not pool.
3. **Shorten the time step** (2 fs) or leave HMR off on the atoms that crash. This is the most
   robust option, but it costs about 2× the time.
4. **Restart on crash with a new seed** (a retry count in the job script). This is a safety net,
   not a fix. Each crash loses at most one segment and is statistically harmless, but at one crash
   per 12 ns it is about 170 restarts per 2 µs.

Keep `muxClamp` (Colvars) above the spring-force spread (§8), and leave `maxForce` at its default:
raising it does not help with symmetric jumps. Path CVs ran with a lower `biasFactor` (§7).

## 5. Deposition and merging (pace, thresh)

- **Keep `pace` small (default 5).** The FES degrades as pace rises (~+28% at 50, ~+96% at 100,
  ~+600% at 500); the ceiling is about 50. The frozen field removes any stability cost of a small pace.
- **Set `pace` against what a sample costs and how much time a step covers.** AIMD, where every sample is
  expensive, deposits at every step (`PACE` 1). HMR at 4 fs halves the data per unit time (`pace` 5 is then
  20 fs between samples, against 10 fs at 2 fs), so use a smaller pace there (e.g. 2).
- **Leave `thresh` at 1.0** (the merge radius in σ_merge units, as in OPES). Don't change it unless you really
  know what you are doing: 2 over-merges (+118% error), 4 can collapse the pool to a few kernels, and below 1
  only costs memory and time (~6× more kernels). Raising it past the neighbour-list budget is a parse-time
  error (`cutoff_factor ≥ 4·(THRESH/NSIGMACUT)²`; `NLIST_PARAMETERS` would have to widen with it).

## 6. Applied-field refresh (refreshStride)

- **What the refresh does.** Deposits go into the pools every `pace` steps whatever the refresh; the refresh
  sets how often the applied field is rebuilt from them. A short stride hands the bias fresh forces sooner,
  which drives exploration harder (like a high hill rate in metadynamics). A long stride gives the pool more time
  to accumulate data and reach a better estimate before it pushes. FK has no per-kernel sample ramp (ABF's
  `fullSamples`), so a short stride applies one visit's worth of correlated samples at full strength.
- **Set it by how slow and fragile the system is.**
  - Fast CVs whose mean forces are reasonable from the start (ADP in water, torsions, not very degenerate):
    the default 500 steps with pace 5 is fine; the paper used 1000 steps (2 ps).
  - Slow or fragile systems need a longer stride. Membrane permeation: ~1000 steps for a small molecule such
    as ketoprofen, ~50,000 for a peptide. With a poorly conditioned bias a short stride can shoot a peptide
    through the membrane and pull lipids out with it. The RBP hinge failed at 2000 steps and needed 20,000; a
    6D binding set uses 30,000 (60 ps).
  - The CV's decorrelation time in an unbiased run is a guide: refresh more slowly than it. Raising
    `extendedTimeConstant` does not substitute for a longer stride.

## 7. Bias factor γ

- **Use 5–20 and start at 10.** γ = 1 is pure eABF and converges slowly. On fast CVs γ barely changes the FES
  (essentially unchanged for γ = 1–20) and mainly sets the exploration speed.
- **γ sets how gentle the method is.** Too high, and depending on the system it ruins the spring coupling
  (§3); above ~40 the returns diminish and λ runs ~5–11% warm. Stiff, jumpy CVs ran with a lower γ: the
  chignolin path CV used 4.
- **On systems with slow orthogonal motions, strong driving biases the estimate.** FK can push z faster
  than the surroundings relax (a protein hinge; a ligand at a pocket mouth with salt bridges and
  water). The estimator assumes those motions keep up; when they don't, the applied field locks in
  early and CZAR reports it back (RBP: well 4.3 kcal/mol deep against 16; 6D binding: bulk below bound).
  Try a low γ (e.g. 2), a long refresh (§6) and a well-coupled λ (§2, §3), and check whether the mean force at
  one place differs between inbound and outbound passes. This remedy is not yet validated.

## 8. Force caps (maxForce, muxClamp)

- **Check the log for the cap warning in every run.** Both engines log one warning when
  `maxForce`/`MAXFORCE` caps the applied force on more than 1% of the axis-steps, or `muxClamp`/`MUXCLAMP`
  clips more than 1% of the deposited sample components (each checked once more than 1000 have been counted).
  In Colvars the `maxForce` count covers one run segment and is not saved, so that warning can appear again
  after a restart; the `muxClamp` count is saved with the state. Frequent capping
  is a red flag: something else is probably wrong (the spring, the refresh, γ or the CV), and it can also
  hinder sampling, depending on the system and CV. Don't tighten the caps to fix sampling.
- **The defaults are 500 in native CV units, and the caps are absolute** (energy per CV unit): rescale them for
  CVs whose force scale is far from 1.
- **A very stiff spring needs a higher `muxClamp`.** `muxClamp` caps each spring-force sample, so it must sit
  well above √(κ·kT). A path CV with κ = 168,911 has a thermal spread of about 340, and the default 500
  clipped about 20% of the samples; 5000 was used there. `maxForce` caps the applied bias, which follows the
  mean force, not the spring's spread; keep it at the default.
- **A cap below the true peak mean force silently clips it** (alchemical endpoints, where dU/dλ spikes)
  and gives a wrong ΔG. Raise it above the peak.
- **The CZAR pool's mean force is never clamped**: the clamp acts on the bias-driving λ pool only.

## 9. Stratified windows for long CVs

Stratification is the standard and most efficient way to sample a long coordinate (membrane permeation,
unbinding).
- **Split the CV into overlapping windows** (Leu5 permeation: five windows over −45 to 45 Å, overlapping by
  5 Å).
- **Prepare each window unbiased.** Bring the system into the window and equilibrate it there with walls on
  the real CV holding it inside.
- **Run FK with λ confined to the window** (reflecting λ boundaries at the window edges: PLUMED
  `LAMBDA_MIN`/`LAMBDA_MAX`, Colvars reflecting boundaries) and remove the walls on the real CV.
- **Pool the z-kernels of all windows and replicas and integrate once** (§10). For a symmetric system (a
  symmetric bilayer) add the mirror images (z → −z) of the kernels to the pool. Integrate over the range of
  the other CVs that every window sampled.

## 10. Free-energy recovery (CZAR and czar_integrate)

- **The free energy comes from the estimator pool, offline.** Colvars writes
  `<outputName>.<fk name>.czar` (and `.czar.hist` frames); PLUMED writes `{label}.czar_kernels_<step>.dat`.
  Integrate with `czar_integrate`, which reads both.
- **Pool independent runs by concatenating raw kernels under one header with one common σ0, then integrate.**
  The mean force does not depend on the biasing history, so differently seeded runs pool without reweighting.
  Integrating each run and averaging the profiles works too.
- **Use the last frame of a history, never concatenate frames.** `czar_integrate -i` on a `.czar.hist`
  uses its last complete frame. `historyFreq` must be a multiple of `outputFreq` and needs
  `CZARestimator on`, because a frame is appended only when the output files are written.
- **A 1D profile from a 2D or 3D pool is the Boltzmann marginal of the integrated surface:**
  G(z) = −kT ln ∫ exp(−G(z, q)/kT) dq over the other CVs q. Never project the kernels to 1D.
- **ΔG from a hybrid (alchemical λ, θ) pool: take the TI route.** ΔG = ∫₀¹ ⟨∂A/∂λ⟩_θ dλ, with the θ average
  at each λ weighted by exp(−A(λ, θ)/kT). It does not depend on the grid (to 0.02 kJ/mol for ibuprofen),
  while the Poisson surface read at the λ boundary converges only as 1/g.
- **Per-axis estimators:** a κ = 0 axis (alchemical λ, temperature α, ordinary CVs) gets TI, a spring
  axis gets CZAR. `czar_integrate` takes this from the file's `axis_estimator` line (Colvars), from
  `--ti-dims`, or from κ = 0.
- **Domain:** for a non-periodic Colvars CV without boundaries, `domMin/domMax` in `.czar` is the kernel
  extent.
- **PLUMED writes a final CZAR snapshot at the end of the run** (with or without `CZARSTRIDE`), stamped
  with the last step, when samples were deposited after the last snapshot.
- **A history frame counts only if it is complete:** its `snapshot_end` line must repeat its
  `snapshot_begin` line, its kernel count must match its `nkernels` line, and no line may be
  malformed. A damaged frame is rejected with a warning and the last good frame is used. A plain
  `.czar` or PLUMED snapshot with fewer kernel lines than its `nkernels` line (cut off while it was
  written) is refused; `--allow-partial` uses the lines that were read.

### Using czar_integrate

**Build:** `g++ -O3 -fopenmp -o czar_integrate czar_integrate.cpp -lm` (the `build.sh` scripts also stamp
the source hash as a build ID, which the tool prints at startup, so a log shows which source made a PMF).
OpenMP matters for the network route; without it everything runs on one thread.

**Run:**

    czar_integrate -i run.fk.czar -o FEL.dat                     # one Colvars pool
    czar_integrate -i run.fk.czar.hist -o FEL.dat                # last complete frame of a history
    czar_integrate -i fk.czar_kernels_00500000.dat -o FEL.dat    # one PLUMED snapshot
    czar_integrate FELs -d /path/to/run -S 1000000               # every kernel file in a directory

Batch mode writes `FELs/FEL_<step>.dat` for PLUMED snapshots and `FELs/FEL_<file name>.dat` for
Colvars files; `-o <dir>` can name the output directory instead, and `-S` skips early snapshots.
Batch files hold only the CV values and A; the gradient and density columns are written only with
`-i`. PLUMED names depend only on the step (and replica), so two snapshots of one step in one
directory, from two runs say, would share a name: the whole batch is then refused and nothing is
written. Keep each run in its own directory.

**Output:** up to 3D, one row per grid node: the CV values, the CZAR gradient on each axis, the density
p̃, and the free energy A in the last column, zeroed at its minimum (above 3D: marginals, see the network
route below). Units are those of the input file:
kJ/mol and rad from PLUMED/GROMACS, kcal/mol and degrees or Å from NAMD. Bins outside the integration
domain are `nan`. With `-i` the header records kT and the method (batch files only the method); kT comes from the file (`-t`
overrides it).

**Which solver runs:** 1D: a running sum (on a fully covered periodic axis minus the mean gradient, so the profile closes; on a
partly covered one an open sum over the largest covered segment). 2D and 3D: the
Poisson solve. Above 3D: the network.

**Poisson solve (d ≤ 3)**: the least-squares projection Colvars ABF itself uses (Hénin 2021), with the
discretization of Colvars up to 2026-05-22 (commit `e552ada`, the version in NAMD 3.0.2), restricted to the
sampled region. Deterministic.
- *Domain:* bins within the kernel cutoff (`-s`, default 4σ) whose density reaches `--min-weight`
  sample equivalents (default 1; 0 keeps the whole kernel support) and that lie within
  `--support-sigma` widths of a kernel center (default 3; 0 drops this test). `-m f` also drops bins
  below a fraction f of the peak density. The support test stops heavy kernels (Nk ≳ 50 in a long run)
  from joining, by their tails, regions separated by an unsampled gap of 6–8 widths (e.g. two pooled runs
  that sampled different basins), whose offset would then be set by the tails. On connected pools it
  changes nothing.
- *Grid:* `-g 0` (default) gives spacing σ_min/2 on each axis, at least 72 nodes, coarsened evenly if
  the total passes 2 million nodes; `-g N` puts N nodes on every axis. A grid coarser than about σ_min
  smooths sharp features: at 2·σ_min it already costs several tenths of kT on sharp density features.
- *Solver:* conjugate gradient to a relative residual of `--cg-tol` (1e-12); the iteration cap
  (`--cg-iter`) is automatic. Colvars' own 1e-6 can stop early on stiff fields (a hydration ΔG came out
  0.24 kcal/mol off). A missed tolerance is warned and the result is still written, with exit status 4. With axes in different units
  (degrees and Å) plain CG needs tens of thousands of iterations; `--precond auto` (default) then
  solves slices of the grid exactly at each step (it switches on when 1/w² of two axes differ by 100× or
  more, and falls back to plain CG, with a note, if it would need more than 2 GB): a dense 3D pool on the default grid takes 215
  iterations and 15 s instead of 49,010 and 22 minutes, with the same free energy to within the
  tolerance (1e-6 kcal/mol). `--precond none` and `--colvars-literal` use the plain CG. Built with
  `-fopenmp`, large solves and the pass that adds the kernels to the grid run on `OMP_NUM_THREADS`
  threads (about 2× faster overall on a 2-million-node 3D grid with 6 threads), with the same output
  for any thread count.
- *Disconnected islands:* only the largest is integrated, the rest are `nan`. `--all-components`
  integrates each, zeroed at its own minimum, so their relative offsets mean nothing.
- *Curl and axis weights:* the solve weights the residual of every axis equally, in the file's units, and
  discards the part of the CZAR field that circulates (in 2D and above the field is not exactly a gradient). On a domain long in one CV and narrow in the other, the discarded part lies along the long axis, so
  the error of the narrow-axis gradient moves into the long-axis profile: sharp or extra minima, minima
  against a wall of the narrow axis, stripes, replicas far apart. A membrane permeation surface (z over
  90 Å, R_g over 2.5 Å) gained a spurious secondary minimum in G(z) this way.
  - *Check:* integrate each gradient component along straight grid lines and compare with the differences
    of the surface along the same lines (a well-behaved field matches to a few percent, a circulating one
    can miss by 100% or more); compare loop integrals of the field around small rectangles between
    independent replicas.
  - *Weight:* write the pool with the noisy axis stretched by s: centers, widths (`sigma0`, `sigma_min` and
    each kernel's σ) and the domain × s, the mean spring force ÷ s, κ ÷ s². The fit then weights that
    axis's residual by 1/s². Divide the axis by s again in the output. A gradient field gives the same
    surface for any s.
  - *Choosing s:* the ratio of the errors of the two gradient components, from independent replicas or an
    exact symmetry (z → −z in a symmetric membrane); on the permeation surface 20–30, on surface-binding
    pairs (height × end-to-end distance, distance × R_g) 2–21. Show that the profile is flat over a range
    of s (permeation: within 0.44 kJ/mol for s = 10–100). Without replicas or a symmetry there is no
    reliable choice: report the spread over s. Agreement with another integrator is no check, since every
    least-squares route needs the same weights.
- *Comparing with Colvars:* `--colvars-literal` treats bins outside the domain as zero gradient over the
  full grid with Colvars' solver settings (1e-6, 10000 iterations), like Colvars' own `.pmf` output;
  `--write-grad f` also writes the bin gradient in Colvars `.grad` format. It then agrees with Colvars
  up to 2026-10-06 (whose integrator is unchanged since 2026-05-22) to every printed digit. Colvars from
  2026-10-07 on (and the NAMD Git builds that carry it) uses a different integrator, and its 2D and 3D
  results differ:
  - on a non-periodic axis it solves for the interior nodes with another boundary condition and
    extrapolates the edge nodes. The difference is largest on the edge rows (0.002–0.006 kT RMS on smooth
    surfaces, up to 0.44 kT on a Müller–Brown pool); both are equally close to an exact surface;
  - on a periodic axis its results, ABF's own `.pmf` included, are shifted by one grid node (0.54 kT RMS
    on alanine dipeptide); rolled back by one node they equal those of Colvars up to 2026-10-06.

  Compare 2D and 3D periodic surfaces only with Colvars up to 2026-10-06.

**Network (d ≥ 4)**: a multilayer perceptron A(z) (4 hidden layers × 256 SiLU units; a periodic axis
enters as cos and sin, so A is periodic by construction) whose gradient is fitted to the CZAR gradient
at the kernel centers by least squares, so the cost follows the number of kernels instead of a grid
volume. It is a least-squares projection like the Poisson solve, but not the same one: it weighs kernel
centers (the distribution of centers, not uniform volume), in coordinates normalized per axis. By
default (`--nn-target own`) each center's target is its own mean force plus the CZAR density term,
weighted by its sample count, with early stopping; `--nn-target nw` fits the kernel-averaged gradient
with every center weighted equally. The network and the grid route differ by the grid route's smoothing:
its Nadaraya-Watson gradient is the gradient averaged over the kernel width, which blurs A by about (σ²/2)∇²A. On Ala3 in 3D at 500 ns with
σ_min 0.15 rad, the grid route was 2.1 kJ/mol RMS from converged WTM-eABF over the full space and the network
0.5 kJ/mol (Poisson and network 1.7 kJ/mol apart); a finer Poisson grid changes nothing. With noise or curl
they can differ further.
Reproducible (`--seed`, default 1) and the same for any thread count. `--method nn` is accepted in 2D and 3D
(not the default) and refused in 1D. In 3D a 128 × 3 network is enough (Ala3: 0.3 kJ/mol from the default
256 × 4, six times faster); `--marg 0,1,2` writes the whole 3D surface.
- *Choosing the route in 2D and 3D:* the kernel-averaged CZAR gradient is the sample-weighted average of
  the true gradient over the kernel width, so the grid route returns A blurred by about √(σ² + s²), with s
  the spread of each kernel's own samples; the network removes the averaging and keeps s (about 0.6σ per
  axis in 2D). On Ala3 (φ2, ψ2) at 10 ns, against WTM-eABF with 0.1 rad bins: at σ 0.3 rad the grid route
  matched it blurred by 0.33 rad and the network by 0.18 (5.3 and 2.6 kJ/mol RMS); at σ 0.1 by 0.10 and
  0.06 (0.7 and 0.5; the two routes 0.6 apart). Use the grid route when σ is small against the narrowest
  basin (deterministic, no training, and the routes agree); use the network when σ is coarse against the
  features. Do not sharpen a grid result afterwards: that amplifies noise, and the blur varies with the
  sample density. σ is not a bin width: a Gaussian of width σ has standard deviation σ, a bin of width h
  only h/√12 ≈ 0.29h, so FK at σ 0.1 rad with the network resolves like 0.3 rad bins.
- *Domain above 3D:* the rules of the grid routes, applied to kernel centers: a center counts if it
  is inside the box of the file (on a non-periodic axis, centers outside `domMin`/`domMax` are left out,
  so wall-region kernels with large forces cannot pull the network into spurious wells: set the domain
  to the region to integrate), has at least `--min-weight` sample equivalents and, with `-m f`, at
  least f of the largest density at a center. Counted kernels whose `--support-sigma` regions reach
  one another's centers or overlap form islands; the gradient cannot place islands relative to one
  another, so only the one with the most samples is fitted and integrated (with a warning).
  `--all-components` keeps them all, but their offsets then come from the network's extrapolation
  across the gaps, not from data. The quadrature uses the nodes within the cutoff of a counted kernel.
- *Fit points:* above 3D the kernel centers, with the analytic ∇ln p̃, because no grid of the whole
  domain fits in memory.
- *Targets above 3D:* the network is fitted to each kernel's own mean force plus the CZAR density term
  −kT∇ln p̃ at its center, weighted by sample count, with early stopping on the held-out tenth
  (`--nn-early-stop 250`). `--nn-target nw` averages the mean force over neighbouring kernels
  (Nadaraya–Watson at the kernel width); in 6D at σ = 0.3 rad that flattens barriers and raises narrow
  basins by about 3 kJ/mol rms in the one-axis marginals of a known surface, against 0.5 with the
  default (0.06 with TI axes, where there is no density term). The density term is still
  kernel-smoothed; it is about 1/γ of the gradient under well-tempered sampling.
- *Output above 3D:* the output file holds the one-axis Boltzmann marginals (`axis z A`, one block per
  axis); every pair goes to `<stem>_z<i>_z<j>.dat`; `--marg 0,2,4` (repeatable) adds the marginal over
  up to three axes; the network goes to `<stem>.nn`, a text file whose header gives the formula, for
  any other average (a radial PMF over orientations is the one-axis marginal of r). The marginals are
  summed on a grid of spacing σ_min (at least 12 and at most 2×10⁸ nodes in all; `-g` sets every
  axis; a grid above 10¹¹ nodes or with more than 2.5×10⁸ marginal values is refused, one above
  2×10⁸ nodes is warned). On Ala3 6D, 18 nodes per angle give the same marginals as 36.
- *Check the fit:* the log gives the gradient residual on the fit points and on a held-out tenth, next
  to the split-half spread of the CZAR gradient (how much it changes between two random halves of the
  pool; kernels are not independent samples, so this is a sensitivity check, not a statistical error).
  Held out ≈ fit ≲ spread is a good fit. With the own-force targets above 3D the spread describes the
  kernel average, not single kernels, so it is not printed; held out ≈ training is the check (a held-out
  residual 1.5× above training is warned). Held out well above both (warned) means too few points for the
  network (a few hundred kernels are too few). Training well above the spread (warned) means the
  network does not follow the gradient (too small, too few steps, or a field with curl). A warning also flags a network lower somewhere on the quadrature grid than at
  any fit point (an unsampled region extrapolated low). For error bars use independent replicas or time
  blocks, not this spread.
- *Cost:* minutes on six cores for a 6D pool of 618k kernels (Ala3). `--nn-width`, `--nn-depth`,
  `--nn-steps`, `--nn-batch` and `--nn-lr` change the network and its training; the defaults were
  chosen on Ala3 6D.

**Exit status:** 0 on success; 1 on usage or input errors, when a result could not be made (no usable
network, no covered quadrature node, colliding batch output names) and when an output file could not be
written completely; 4 when the Poisson solve did not reach its tolerance; 3 when the domain is
empty (no bin reaches the density threshold; check the header domain, lower `--min-weight`, or sample
longer). The all-`nan` file is still written, and batch mode carries on.

**Also:** `--ti-dims 0,2` or `--all-czar` override the per-axis estimator; `-v` prints progress. Files without a
`sigma0` or `kernel_form` line, written by older FK versions with the exp(−d²/4σ²) kernel, are refused.

## 11. Alchemical λ, plain colvars and other κ = 0 coordinates

- **Give a κ = 0 axis an explicit `sigmaMin`.** Without it Silverman alone sets the width; the floor's value
  controls how well the λ endpoints are resolved (next bullets).
- **Never apply the CZAR density term to a κ = 0 axis; use TI.** It gives absurd numbers (≈ −100 instead
  of ≈ −7). For a hybrid (λ, θ) surface: CZAR on θ, TI on λ (`czar_integrate` does this per axis, and ΔG comes
  from the TI route, §10).
- **The λ `sigmaMin` floor controls the ΔG and its reproducibility.** A coarse floor (0.02) under-resolves
  steep endpoint forces and scatters ΔG ~1 kcal/mol across seeds; 0.01 roughly halves that. Report the
  pure-TI value and run ≥ 3 replicas for the error bar.
- **Check that enough kernels survive at a tight floor for Z0 to arm**: the merge radius (≈ thresh·σ_min)
  must stay below the spread of a trapped λ.

### FK on a plain colvar, without the extended system (NAMD Colvars only)

**What it does:**
- Colvars `fk` also accepts colvars without `extendedLagrangian`. PLUMED's `FKERNELABF` always uses λ.
- On such an "ordinary" axis, FK deposits kernels on the real colvar with its projected total force, as
  classic ABF does, and applies the bias to the colvar directly.
- It integrates −μ_NW with no CZAR density term (`axis_estimator abf` in the `.czar` header).
- NAMD's one-step-late total force is paired with the coordinate it belongs to.

**Accuracy:** as accurate as extended FK at the same kernel width.

| system | ordinary FK | extended FK | classic ABF |
|---|---|---|---|
| deca-alanine end-to-end distance, 20 ns (RMSD to the five-method consensus, kcal/mol) | 0.05–0.12 | 0.07–0.18 | 0.17 |
| NANMA φ/ψ, 10 ns (RMSD to the six-method consensus) | 0.31–0.38 | 0.33 | — |

Exact profiles in the mini-MD harness give the same picture.

- **Set `CZARestimator on`.** It defaults to off when no axis is extended, and then no `.czar` file is
  written; the log says so.
- **Set `sigmaMin` on axes without a spring.** Without it, the `sigma_min` line of the `.czar` header
  holds the smaller of σ0 and the narrowest kernel width, not a real floor; it is written only so that
  `czar_integrate` can size its grid.
- **The colvar must provide a total force,** as for classic ABF; Colvars refuses components that cannot.
  Keep path CVs, coordination numbers and other CVs without a clean total force on an extended axis.
- **Use a 1 fs step and no constraints on the atoms that define the CV:** `rigidBonds water` in solvent,
  `none` in vacuum. NAMD does not remove constraint forces from the total force.
- **Coupled dihedrals need `oneSiteTotalForce on`,** as for 2D ABF. φ and ψ share atoms, so measure each on
  its unique terminal atom; write ψ as 17-15-9-7 so that atom 17 is `group1`.
- **Pick `sigma0` clearly below the CV's thermal spread in the starting basin.**
  - Exploration arms at a refresh once at least 64 samples have been deposited and at least 8 frozen kernels
    have a positive density (PLUMED uses the same rule). A narrow basin
    that holds only two or three kernels never arms, and the mean-force correction alone cannot carry the
    system over the barrier.
  - In the harness, a `sigma0` equal to the basin's spread (0.2 vs 0.16 Å) left 2 of 32 seeds trapped for
    the whole run; half that width trapped none.
  - Check the log: the `FK: freeze` line, printed at the first refresh and at every 200th, ends in
    `(not armed)` until exploration has armed.
- **Nothing keeps the colvar inside its boundaries.**
  - `lowerBoundary`/`upperBoundary` do not confine an ordinary axis. FK stops at them (no force, no samples
    beyond), so the colvar stays outside as long as the free energy there lets it, and can leave for good where it
    falls away (for example on dissociation).
  - Add `harmonicWalls` at the boundaries. As ABF outside its grid, FK applies no force and deposits nothing while
    the colvar is outside `lowerBoundary`/`upperBoundary` (both set), so the wall force stays out of the kernels.
  - A wall or another bias acting inside the boundaries needs `subtractAppliedForce on` in the colvar: otherwise
    kernels near it take in its force and distort the profile there. Where the total force arrives one step late
    (NAMD) and the keyword is off, FK logs a note at start-up.
- **Kernel width sets the accuracy,** as with extended FK. The remaining error is smoothing: about
  −0.25 kcal/mol at the barrier with 0.2 Å kernels on a steep double well, and halving the width removed
  most of it.
- **Not available:**
  - `hideJacobian`: a distance's profile includes −2kT ln r, as ABF's does by default;
  - `scaledBiasingForce` with a delayed total force;
  - a bias `timeStepFactor` different from the MD one.

Example (deca-alanine end-to-end distance):

```
colvar {
   name dist
   lowerBoundary 12.0
   upperBoundary 32.0
   subtractAppliedForce on
   distance {
      group1 { atomNumbers 10 }
      group2 { atomNumbers 92 }
   }
}
harmonicWalls {
   colvars       dist
   lowerWalls    12.0
   upperWalls    32.0
   forceConstant 10.0
}
fk {
   name          fk_dist
   colvars       dist
   CZARestimator on
   biasFactor    3.0
   refreshStride 2000
   sigma0        0.2
   sigmaMin      0.1
}
```

## 12. Temperature ABF (α coordinate)

- **α is not a clean TI axis**: each α slice lives at a different effective temperature.
- **Recover G(α) by TI and G(z) by conditioned CZAR** (z kernels only from frames with α ≈ 1). Reweighting
  all data collapses the effective sample size in explicit solvent.
- **Keep the geometric spring outside the temperature scaling** (`U/α + spring`).

## 13. Replicas and walkers

- **At equal compute, more short seeds beat fewer long ones**: coverage matters more than depth.
- **Target new seeds by mean-force roughness** (spread of neighbouring kernel means), not by visit
  density: ABF flattens the density, so it says nothing about where the estimate is poor.
- **For an independent replica, use fresh velocities, its own `SEED` and no inherited kernels** (the MD seed
  does not reach λ's noise; fresh pools keep the runs poolable). Run ≥ 3 replicas for honest error bars.
- **Multiple walkers (PLUMED `WALKERS_MPI`) share one estimate**: start them in different regions, each with its own
  `SEED`. They buy wall-clock time, not accuracy per sample. Alanine dipeptide in water (the `adp_demo` box), four
  walkers started one per φ/ψ quadrant: the whole surface sampled after 0.15 ns per walker against 0.45 ns for one
  walker, and a full-surface RMSD of 1.60 kJ/mol after 1 ns against 2.1 for one walker of 1 ns, but 1.62 for one
  walker of 4 ns, the same number of samples. Sharing costs time at each deposition: on two L40S GPUs, where one
  walker of that box runs 750 ns/day, the four shared walkers ran 546 ns/day each (about 0.5 ms more PLUMED time per
  deposition). Restart them all together (§14 and the `WALKERS_MPI` entry of the settings sheet).

## 14. Restarts

- **Restart from an FK state and an MD checkpoint of the same step.** The restart is then exact: in PLUMED
  bitwise; in Colvars the FK state is restored exactly but λ comes back about 1e-14 off, so the run differs
  from the continuous one by ~1e-12 from there and then diverges chaotically. PLUMED writes its state every
  `STATESTRIDE` steps, at engine checkpoints and at the end of the run (normal end or `-maxh`), so a restart
  from the final checkpoint is exact.
- **Colvars: set `colvarsRestartFrequency` equal to NAMD's `restartfreq`.** Otherwise a restart reads
  coordinates from one step and the FK state from an earlier one, and Colvars refuses it ("differs greatly").
  In large runs use a coarse common cadence (e.g. 250000) and binary states (§16).
- **Don't change the temperature or a setting that changes the dynamics on a restart.** κ, σ and σ_min,
  `pace`, `refreshStride`, `biasFactor`, `thresh`, `nsigmaCut`, bounds, periodicity and the like are in the
  restart fingerprint, and a mismatch is refused; start fresh to change one. PLUMED's fingerprint also holds τ,
  friction, the caps and the order of `ARG`. Colvars' holds κ and the temperature but not `extendedMass`,
  `extendedTimeConstant` or `extendedLangevinDamping` (these can change without a refusal), and it holds
  `subtractAppliedForce` on every axis; `maxForce` and `muxClamp` may change. NAMD does not pass a `langevinTemp` changed between `run`
  commands to Colvars, so never change the temperature inside an FK run.
- **Keep the step count on a continuation** (GROMACS: `gmx convert-tpr -extend` with `mdrun -cpi`, or
  `init-step` in the mdp; `plumed driver`: `--initial-step`). A continuation whose count starts again from 0 is
  refused.
- **Never rewrite a PLUMED state file in place** (`rsync --inplace`, `cp` over it): the loaded state is kept as
  `bck.last.{label}.state.dat`, a hard link to it. Copy states to a new name.
- **After a crash** GROMACS resumes from its last checkpoint, and FK loads the state of that step,
  `{label}.state.cpt.dat` (or `.state.cpt_prev.dat`, if the engine was killed while writing its checkpoint).
  When no state matches the resume step, the restart is refused: resume from a matching checkpoint or start
  the estimator afresh. With GROMACS 2025, FK sees every checkpoint only with PLUMED 2.9.5+ or 2.10.1+ (with
  2.9.3, 2.9.4 or 2.10.0 only the first). With PLUMED 2.11's `CHECKPOINT` action the state is stored in
  `plumed.cpt` and restored from it.
- **States from new builds do not load in older binaries**: don't roll a campaign back, and keep one build
  for a campaign that uses binary Colvars states.

## 15. Build and install

- **Colvars/NAMD**
  - Colvars 2026-05-22 to 2026-07-20, or 2026-09-04 and later (verified up to master of 2026-11-27, the patch base;
    2026-07-27 is not supported). Install through
    `update-colvars-code.sh` (run it with `bash`), not by copying `colvars/` over NAMD's tree: the
    `colvarproxy_namd` glue lives in NAMD's `src/`.
  - Run `make depends` after `update-colvars-code.sh`, or the build fails with
    `No rule to make target 'obj/colvarbias_fk.o'`. Don't run `make depends` in one build directory
    while another build of the same tree compiles: both rewrite the shared `Make.depends`.
  - After updating `colvarbias_fk.h`, recompile every Colvars object (`rm obj/colvar*.o`, then `make`):
    a stale object with the old class layout is silent memory corruption.
  - NAMD 3.1+/devel works as is; NAMD 3.0.2 needs a small proxy back-port (not FK-specific).
  - Stock NAMD `config`: pass an absolute `--tcl-prefix` and bare `--with-fftw3`. `GPUresident on` needs a
    build configured with `--with-single-node-cuda`.
  - FK is compiled in, not a plugin: source changes need a rebuild; config changes do not.
- **PLUMED:** build `src/forcekernel.cpp` with `plumed mklib` once per PLUMED version; the `.so` is
  tied to that version.
- **A statically linked MPI GROMACS** (`-DBUILD_SHARED_LIBS=OFF`) crashes in `MPI_Allreduce` when it loads the
  PLUMED kernel at run time: GROMACS opens the kernel with `RTLD_DEEPBIND`, so the kernel binds to an
  uninitialised copy of MPI's predefined communicators. Set `PLUMED_LOAD_NODEEPBIND=yes` (with `mpirun -x
  PLUMED_LOAD_NODEEPBIND`), or build GROMACS with shared libraries.
- **Verify a build** with the regression suite: `tests/run_tests.sh` (add `COLVARS_SRC`, and `NAMD_BIN`, for
  the Colvars harness and the NAMD tests). It compares with exact answers, so it passes on any machine; see
  `tests/README.md`.

## 16. Running and output

- **Use few ranks for small systems**: one core ran ~20× faster than six on a 2.5k-atom system.
- **Multi-rank PLUMED needs a real MPI build**: GROMACS thread-MPI refuses PLUMED on more than one rank.
  GROMACS 2025 tells only its main rank about a checkpoint; FK combines the flag over the ranks, so
  all of them enter its (collective) state write together.
- **Shells and flexible constraints (GROMACS's built-in PLUMED interface):** every relaxation iteration
  calls PLUMED as step 1, so the step goes backwards within the run; FK stops with an error rather than
  integrate λ once per iteration (PLUMED's own GROMACS patches call it once per step).
- **`FKERNELABF` cannot be inside an `UPDATE_IF ... END` block** (PLUMED). λ moves and samples are deposited
  at every step whatever the condition, and the update that `UPDATE_IF` skips reads the force of walls on λ,
  so the condition would change nothing and a wall on `fk.<cv>_fict` would act with a stale force. FK stops
  with an error on the first step whose update the block skips, the last step included. Other actions
  (`PRINT`, `DUMP_ATOMS`) can be inside the block; put the `FKERNELABF` line before it or after its `END`.
- **Keep file output coarse in large and high-D runs.** At ~4.5×10^5 kernels per pool (a 6D binding run after
  50 ns, pace 1) the text state is ~430 MB and the `.czar` pool file ~150 MB, and both keep growing; the
  `.czar.hist` file adds a whole pool per frame, so it grows roughly quadratically in time (`historyFreq` 1 ns
  reaches hundreds of GB over a 500 ns 6D run). Use `outputFreq` 0.5–1 ns, `historyFreq` 5–10 ns, a coarse
  common `colvarsRestartFrequency` = `restartfreq` (e.g. 250000), and binary Colvars states:
  `export COLVARS_BINARY_RESTART=1` in the NAMD job makes them about 3× smaller and 12× faster to write and read
  than text (at 552k kernels: 267 vs 781 MB, 0.7 vs 8.4 s to write); Colvars reads either kind.
- **`nlistSkin` changes speed only** (identical results for any value from 1D to 6D in the test
  harness; not part of the restart fingerprint, so it can change at a restart). The default 1.0 suits
  most runs. In 6D, 0.5 is fastest (FK 0.11 ms/step at 4×10^5 kernels, vs 0.28 ms at 2.0).
- **NAMD: `run N` must be a multiple of `stepsPerCycle`.**
- **NAMD GPU-resident: one job per GPU.** Jobs that share a GPU spin-wait on each other. ADP in water ran
  at 3.2 ms/step with three jobs on one GPU, against 0.7 ms alone. Put small vacuum systems on a CPU build
  (deca-alanine: 0.1 ms/step on one core, against 1.8 ms on a shared GPU).
- **FK needs a thermostat when `biasFactor` > 1** (Colvars). NAMD reports a target temperature of zero
  when it does not recognize the thermostat (NVE, for example), and GROMACS a negative one without a
  constant ensemble temperature; `biasFactor` > 1 then stops with an error. With `biasFactor` 1 FK only
  warns, and the `.czar` files have no usable kT (0 or negative): `czar_integrate` refuses them unless `-t`
  gives the temperature.
- **A non-finite value stops the run**, in both engines: a CV, λ, total force or bias force that is not
  finite ends it with an error that names it and the step. It means the simulation itself has failed;
  restart from the last state and checkpoint after finding the cause. Non-finite values at
  initialization or in a restart file are refused too.
- **PLUMED's Z0 pass uses `PLUMED_NUM_THREADS`** (default 1), not `OMP_NUM_THREADS`.
- **Watch for stale engine processes** silently eating cores.
- **HMR allows a 4 fs time step** for long alchemical or binding legs.
- **The optional Z0 parallelism (`smp`) is bit-identical across thread counts.** The spatial cell list
  pays off for narrow kernels (a slight loss for wide ones); it visits the same kernels as the full
  scan in a different order, so the two agree to rounding (~1e-10 in the mean force), not bit for bit.

---

## Appendix — parameter quick reference

| Concept | PLUMED | Colvars | Default | Advice |
|---|---|---|---|---|
| Deposit cadence | `PACE` | `pace` | 5 | keep small, ceiling ~50; 1 for AIMD, ~2 with HMR at 4 fs |
| Applied-field refresh | `REFRESH_STRIDE` | `refreshStride` | 500 | by how slow and fragile the system is: fast CVs 500–1000 (paper 1000); permeation ~1000 (small molecule) to ~50,000 (peptide) |
| Boost γ | `BIASFACTOR` | `biasFactor` | 1 (no boost) | 5–20, start at 10; lower for stiff, jumpy CVs (chignolin path: 4); ≈ 2 on slow systems; too high breaks the coupling |
| Merge radius | `THRESH` | `thresh` | 1.0 | leave it |
| Base kernel width | `SIGMA` | `sigma0` | automatic | **always set**; automatic only for tests |
| Width floor | `SIGMA_MIN` | `sigmaMin` | none (Silverman alone) | **always set**; never left out from 3D up; d ≤ 3 below `SIGMA`; d ≥ 4, or a constant width, equal to it |
| Width cap factor | `SIGMA_MAX_FACTOR` | `sigmaMaxFactor` | 4 | on a periodic axis at most min(period/6, period/(2·`NSIGMACUT`)) |
| Evaluation cutoff | `NSIGMACUT` | `nsigmaCut` | 4 | — |
| Silverman shrinkage | `NO_SILVERMAN` | `noSilverman` | on | leave on; for a constant width set `SIGMA_MIN` = `SIGMA` |
| Spring | `KAPPA` | `extendedFluctuation` | — | stiff is fine on fast CVs (paper: 3000 kJ/mol/rad²); slow CVs within a few times of the natural spread (BFEE2: 1°, 0.1 Å) |
| λ period | `TAU` | `extendedTimeConstant` | 0.5 ps / 200 fs | 0.5 ps (paper: 0.5 ps classical, 0.1 ps AIMD) |
| λ friction | `FRICTION` | `extendedLangevinDamping` | 8 / 1 ps⁻¹ | 8 ps⁻¹ (paper value) |
| λ domain | `LAMBDA_MIN` / `LAMBDA_MAX` | `lowerBoundary` / `upperBoundary` + `reflecting*Boundary on` | — | inside the CV's physical range; window edges when stratified |
| Force caps | `MUXCLAMP` / `MAXFORCE` | `muxClamp` / `maxForce` | 500 | check the log for cap warnings; raise `muxClamp` for stiff springs and the caps for sharp endpoint forces |

### Settings used in the paper (Kang et al., JCTC 22, 7313, 2026; SI "Simulation Details")

PLUMED 2.9.3 with the FK module of the time (kJ/mol, rad, ps for the classical systems; NANMA ran in
GROMACS 2024.3), and Quantum ESPRESSO for the AIMD system (biases in kcal/mol and Å). Convert to keywords as: κ →
`KAPPA`, τ → `TAU`, Langevin friction on λ → `FRICTION`, deposition → `PACE`, field rebuild → `REFRESH_STRIDE`,
γ → `BIASFACTOR`. Silverman shrinkage was on in all runs. **The widths need converting:** the paper's kernel was
exp(−d²/4σ²) (eq 3; standard deviation √2·σ), the current code's is exp(−½d²/σ²), so `SIGMA` and `SIGMA_MIN` are √2 ×
the σ0 and σ_min below (NANMA: 0.28 and 0.071 rad). The paper merged within θ/√2 standard deviations (eq 6, d² < θ²/4),
so its θ = 1 is `THRESH` ≈ 0.71 in current units.

| System | Engine, time step, T | CVs | κ | τ | friction | σ0 / σ_min | PACE | REFRESH_STRIDE | γ |
|---|---|---|---|---|---|---|---|---|---|
| NANMA (alanine dipeptide) in TIP3P, ff14SB | GROMACS, 2 fs, 298.15 K | φ, ψ | 3000 kJ/mol/rad² | 0.5 ps | 8 ps⁻¹ | 0.2 / 0.05 rad | 5 | 1000 (2 ps) | 10 |
| Alanine tripeptide, vacuum, ff99SB-ILDN | leap-frog, 2 fs, 298.15 K | φ1, φ2, φ3 | 3000 kJ/mol/rad² | 0.5 ps | 8 ps⁻¹ | 0.2 / 0.15 rad | 5 | 1000 (2 ps) | 8 |
| Abl1 kinase DFG flip, CHARMM36m, TIP3P, 150 mM NaCl | not stated in the SI | DFG φ, ψ | 3000 kJ/mol/rad² | 0.5 ps | 8 ps⁻¹ | 0.15 / 0.05 rad | 5 | 1000 (2 ps) | 8 |
| 1,3-butadiene ring closure, PBE-D3 | QE AIMD, 0.5 fs, 300 K | d1 (C1–C4), d2 (C2–C3) | 4000, 6000 kcal/mol/Å² | 0.1 ps | 8 ps⁻¹ | 0.03, 0.02 / 0.02, 0.01 Å | 1 | 200 (100 fs) | 12 |

The comparison WTM-eABF runs (PLUMED DRR) used τ = 0.5 ps and 8 ps⁻¹ with κ = 500 kJ/mol/rad² (NANMA,
tripeptide) and 6000 kJ/mol/rad² (Abl1), and κ = 4000/8000 kcal/mol/Å² with τ = 0.1 ps for butadiene.
The Müller–Brown benchmark (PLUMED `pesmd`, 10⁷ steps, γ = 1) has no listed spring settings.

---

## Developer note — drivers without an MD engine

For a standalone driver of the real `colvarbias_fk` behind a small proxy, such as the mini-MD harness
(`colvars-port/online-validation/mdharness/fkmd.cpp`):
- **The spring force of a geometric extended axis does not come from `total_force()`.** FK computes
  κ(z − λ) itself from λ and z of the same step with Colvars' `dist2_lgrad`, which applies the minimum
  image, so `total_forces_same_step()` does not affect those axes.  It only decides whether an ordinary
  (non-extended) axis is delayed: NAMD returns `false` (delayed), and so does the harness's proxy;
  Colvars' own stub proxy returns `true`, which makes such an axis current-step.
- **`b_simulation_running` must be `true`** for a dynamics driver, or the extended coordinate is never
  integrated (λ glued to z, and a shallow FES).
- **Do not hand-code κ(z − λ)** in a driver or analysis without the minimum-image wrap: it corrupts
  dihedral PMFs near the seam.
