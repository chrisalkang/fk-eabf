# Changes

## Since the July 2026 release

The July 2026 release is the version described in Kang et al., J. Chem. Theory Comput. 2026, 22, 7313.

### PLUMED action `FKERNELABF`

**Changes that affect results:**
- **Periodic CVs, gauge:** the applied force has a per-slice zero-mean gauge (`ZEROMEAN` / `NOZEROMEAN`; on by default
  up to two CVs). It subtracts the mean of the estimate along each periodic loop.
- **Periodic CVs, width cap:** no kernel reaches the antipode of its centre.
  - Widths are capped at min(period/6, period/(2·`NSIGMACUT`)), which is π/4 at the default cutoff.
  - A wider `SIGMA` is kept as the anchor, with a warning. A `SIGMA_MIN` above the cap is refused.
  - Runs with smaller widths, including the published alanine-dipeptide and Ala3 settings, are unchanged.
- **Width floor:** `SIGMA_MIN` is the only lower bound on the kernel widths, as in OPES; without it the widths follow
  Silverman's rule with no floor. The widths used to stop at the larger of `SIGMA_MIN` and the spring's thermal width
  √(kT/κ), which was also the default `SIGMA_MIN`. Runs with a `SIGMA_MIN` at or above √(kT/κ) are unchanged. With
  three or more CVs and no `SIGMA_MIN` the log warns: the results stay correct, but the kernel pools keep growing and
  the run slows down and converges more slowly.
- **Adaptive widths (`SIGMA` omitted):** the base width is the CV's standard deviation over the unbiased
  `ADAPTIVE_SIGMA_STRIDE` window, kept for the rest of the run. The July version let it drift up to twice that value
  under exploration, which over-smoothed the free energy. Runs with an explicit `SIGMA` are unchanged.
- **End of the width warmup (`SIGMA` omitted):** the last warmup step applies no spring force and deposits nothing,
  and λ starts on z at that step with a new velocity, as at the first step of a run with `SIGMA`. λ used to stay at
  the previous step's z there, which gave one step of spring force κ(zₙ − zₙ₋₁) and could deposit it. The measured
  width is unchanged; the steps after it differ. Runs with an explicit `SIGMA` are unchanged. The warmup is a
  convenience for tests: production runs set `SIGMA`.
- **Extended-system integrator:** BAOAB with the closing half-kick deferred to the next step, so split and restarted
  runs continue the λ dynamics exactly.
- **CV beyond `LAMBDA_MIN` / `LAMBDA_MAX` at the start:** λ starts on the wall, on the first step and at the end of
  the width warmup. It used to be reflected inside, which doubled the first spring force.

**Restarts:**
- State format 14: a split or restarted run continues exactly as an uninterrupted one, also after a change of the
  time step.
- **Crash restarts:** the state written at an engine checkpoint is also kept as `{label}.state.cpt.dat`, and the
  one before it as `{label}.state.cpt_prev.dat`. When the main state is ahead of the checkpoint the MD resumes from,
  the one written at that checkpoint is loaded; an engine killed while it writes a checkpoint resumes from the one
  before. A copy that fails is retried at the end of the run.
- **PLUMED 2.11 `CHECKPOINT`:** the state is also stored in PLUMED's checkpoint file, and a restart from it
  (`RESTART_FROM` included) continues exactly, also from a checkpoint written at the first step of a crash restart.
- A restart that ends before its first step (for example `plumed benchmark --nsteps 0`, or a script that creates and
  deletes its PLUMED object) writes nothing: the state and checkpoint-state files stay as they are.
- **End-of-run write from the destructor** (engines that never send `runFinalJobs`): the action keeps its own copy of
  the replica suffix. It used to read PLUMED's after PLUMED had destroyed it; with a suffix longer than 15 characters
  the final CZAR snapshot could be lost. With PLUMED 2.11 nothing is written after MPI is finalised.
- A restart that only computes the last step again and ends keeps both checkpoint states. It used to copy the
  newest one over the one before.
- **Checkpoints on consecutive steps (PLUMED 2.11):** each engine checkpoint keeps its state. Only the first of a
  series used to be kept, so with a checkpoint at every step no checkpoint state was written before the end of the
  run. With PLUMED 2.9 and 2.10 only a newly raised signal writes, as before (GROMACS 2025 never lowers it).
- A state write that fails (its `.tmp` cannot be written or renamed) leaves the state file as it was, with a warning,
  and is retried at the next write; no checkpoint state is made from the older file. The step-tagged `.alt` files
  are gone.
- Formats 11 (the July 2026 release) to 14 are read; the older formats of development builds are refused.
- **Backups:** the loaded state is kept as `bck.last.{label}.state.dat`, replaced at the next restart, instead of a
  new `.state.dat.bck.{N}` at each restart (up to 10,000 full copies). A run without a state, also with
  `RESTART_ALLOW_FRESH`, moves an earlier run's FK files aside with PLUMED's own backups; a non-numeric
  `PLUMED_MAXBACKUP` used to delete an earlier run's checkpoint state.
- Two restarts from one unchanged state no longer leave a `.tmp` of the checkpoint state behind.
- `RESTART_LAMBDA_TOL` is gone: on a restart from another time than the MD, λ is reset to z beyond 5 thermal
  widths, as before by default.
- A state written after the MD checkpoint it resumes from is refused, since its samples would be deposited twice;
  so is a state whose saved z the MD does not reproduce at the step it resumes from. When the MD's step count
  started again from 0, the message says how to carry it on.
- The restart fingerprint includes `ZEROMEAN` / `NOZEROMEAN` on periodic axes and the order of `ARG`.
- Replicas restarted from one shared state file get independent λ noise from their own `SEED`.
- **λ's noise with any C++ library:** FK draws and saves it itself: the `mt19937` sequence with normals from the
  polar method, in the order and the text libstdc++ uses. A state file now continues with the same noise whichever
  library built PLUMED. With libc++ (macOS), a state written on Linux used to load without an error and give a
  constant noise of 28 thermal widths per step. Linux results and state files are unchanged.
- **States of earlier versions:** a drifted adaptive width is reset, and periodic kernels wider than the cap are
  clamped (the frozen kernels' normalisation is scaled to match), with a note in the log.

**Input checks and messages:**
- Refused:
  - negative strides (`PACE`, `REFRESH_STRIDE`, `ADAPTIVE_SIGMA_STRIDE`, `Z0_SAMPLE_CAP`, `CZARSTRIDE`,
    `KERNELSTRIDE`, `KERNELINFOSTRIDE`, `STATESTRIDE`), which PLUMED would read as huge unsigned values;
  - non-finite numbers in any keyword, `LAMBDA_MIN` and `LAMBDA_MAX` included;
  - `KAPPA=`, `TAU=` or `FRICTION=` without a value: PLUMED 2.11 reads it as no value, and the run ended in a
    segmentation fault (earlier versions refuse it themselves);
  - `NUMERICAL_DERIVATIVES`: it ran the step again on shifted arguments, which moved λ and deposited there; with
    PLUMED 2.11 the atoms then received no force and no state file was written;
  - a vector argument with PLUMED 2.10, which biased its first element only (PLUMED 2.11 refuses it itself);
  - a step counter that goes backwards within a run. GROMACS calls PLUMED repeatedly at one step for shell and
    flexible-constraint relaxation;
  - `FKERNELABF` inside an `UPDATE_IF ... END` block. The condition had no effect on λ or the samples, and a wall
    on `fk.<cv>_fict` stopped acting, or kept its last force, while the condition was false.
- A CV, λ or biasing force that is not finite stops the run with an error naming it and the step. Such samples used to
  be dropped, a non-finite λ reset to the centre of its domain and a non-finite force applied as zero.
- One warning is logged when `MAXFORCE` or `MUXCLAMP` caps the force on more than 1% of the axis-steps, also with
  `NOKERNELINFO`.
- A failed state write reports the error of the call that failed.
- The log cites the FK-eABF paper in PLUMED's bibliography; PLUMED 2.11 also lists its DOI in the manual.
- Keyword and component descriptions are complete in PLUMED's manual, which shows each up to its first full stop.
- The manual's example with a wall on a periodic fictitious coordinate has both walls: PLUMED's walls (2.9.7, 2.10.3
  and later) do not wrap a periodic argument, so a single wall would act on one side of the period only.
- With PLUMED 2.10 and later, PLUMED's expanded input (`--shortcut-ofile`, the manual's hidden defaults) listed
  `TEMP=-1` even when `TEMP` was set; `TEMP` is now read once.

**Engines and parallel runs:**
- **Multiple walkers (`WALKERS_MPI`):** the replicas of a multi-replica run (`plumed driver --multi`, GROMACS
  `-multidir`) share their samples: at each deposition every walker deposits the samples of all, in replica order, so
  all hold the same kernels, and each applies the field to its own λ. The walkers need `SIGMA` and the same settings
  (checked at the start), and must start from the same kernels: all afresh, all from states of the same step, or all
  from one state without the replica suffix (checked at the first step). PLUMED only.
- Multi-rank GROMACS runs no longer hang at their first checkpoint.
- The periodic gauge also works with eight periodic axes.
- The same source builds against PLUMED 2.9, 2.10 and 2.11 (master), with identical results.
- **libc++ (macOS):** with two or more CVs, a keyword given one value (`KAPPA`, `TAU` also by default, `FRICTION`,
  `SIGMA`, `SIGMA_MIN`) was copied from freed memory, so such runs used values near zero or stopped with "Derived
  mass is non-positive". Builds with libc++ now give the same results as Linux, byte for byte. Linux (libstdc++) was
  not affected.

**Speed and output:**
- **New component `<cv>_springforce`:** the spring force κ(z − λ) on λ of each CV, from the z and λ of `bias`. The
  `<cv>_fict` components are λ after the step, one step later than the CV and `bias` in the same row (walls on λ need
  that λ); the λ of the row's step is z − F/κ. Print the new components for eABF reweighting and the spring-force
  check. Other outputs are unchanged.
- k-d trees and merge indices for large kernel pools, with identical results; faster refreshes and output.
- CZAR kernel files are written at full precision, and synced to disk before they are renamed. Their header names
  the estimator of each axis (`axis_estimator czar`), as the Colvars files do, so `czar_integrate` no longer decides
  it from `KAPPA` (a `KAPPA` below 1e-12 was read as a TI axis).
- `KERNELINFOSTRIDE` defaults to `REFRESH_STRIDE`, not `PACE` (a 2-million-step run wrote 100 MB of diagnostics).
- **Kernel-info file:** written with PLUMED's fields, with `time` as the first column (then `step` and the columns as
  before; read them by name). PLUMED 2.11 now trims it at a restart from the engine's step as it does its own files.
- **PLUMED 2.11:** PLUMED's checkpoint also holds the values of the components, as for PLUMED's other biases, and the
  log lines of the writing rank are no longer broadcast (the log is not collective there).
- Shorter start-up and restart logs and keyword descriptions.

### Colvars bias `fk` (`colvars-port/`)

- **New:** a patch for Colvars master (`0ee1bff0`, Colvars version 2026-12-03; `colvars-port/UPSTREAM_PATCH.md` says
  what an older version needs). The bias builds against Colvars 2026-07-27 and later, and `install_fk_into_namd.sh`
  adapts its `colvardeps` constructor call to 2026-05-22 to 2026-07-20.
  It comes with three NAMD regression tests, a NAMD interface test on the alchemical coordinate, the same three cases
  as library tests and a unit test of the input checks, and changes no other Colvars source than the bias
  registration, its citation and the registration of the unit test.
- **Kernel widths:** `sigmaMin` is the only lower bound on them, as `gaussianSigmaMin` is in OPES; without it there is
  none, with a warning at three or more colvars.
- **Force handling per axis, as in eABF:** geometric extended, external/TI (`alchLambda`) and ordinary axes,
  including total forces that arrive one step late.
- **Ordinary axes outside their boundaries:** as ABF outside its grid, FK applies no force and deposits nothing while
  an ordinary colvar with both `lowerBoundary` and `upperBoundary` is outside them, so walls at the boundaries are
  not learned (`subtractAppliedForce` is needed only for a bias acting inside them).
- **Restarts:**
  - version-4 text and binary states keep the live, estimator and frozen pools, and a restart or run boundary
    reproduces an uninterrupted run (to about 1e-12, since Colvars restores the extended coordinate about 1e-14
    off);
  - pools of more than 10 million kernels restart;
  - a restart at another temperature, or with the other `zeroMeanPeriodic` setting on a periodic colvar, is
    refused, and so is a change of the target temperature during the run;
  - states of earlier development builds, whose fingerprint differs, are refused, and so is a state with widths
    outside `sigmaMin` and the cap (it is not repaired);
  - `restartLambdaTolerance` is gone: Colvars itself refuses a restart whose colvar moved by more than half its
    `width` from the value in the state;
  - a state written after a single warmup sample loads (on a periodic colvar it was refused);
  - a state loaded into a running job (`cv load`) continues the `.czar` write counters from the loaded step.
- **Other biases on an ordinary colvar:** where the total force arrives one step late (NAMD), a note at start-up
  says that FK would learn and cancel the force of another bias acting where it samples, and to set
  `subtractAppliedForce on` in the colvar when one is used.
- **Shared with the PLUMED action:** the `zeroMeanPeriodic` gauge, the periodic width cap, k-d trees, the
  adaptive-width rule and the `maxForce` warning.
- Neighbour lists on periodic axes with few cells sum in a fixed order, so a rebuild gives bitwise-identical sums.
- A non-finite colvar, extended coordinate or force stops the run, on every axis type. On an extended axis Colvars
  moves the extended coordinate with the spring, so it used to stay non-finite for the rest of the run, with NaN
  forces on the atoms; elsewhere such samples were dropped and counted.
- **Refused:** a window on a periodic colvar that contains the point where the colvar wraps (reflecting boundaries
  cannot confine the extended coordinate there; the component's `wrapAround` moves the point), and `stepZeroData`
  without `sigma0` (the warmup that measures it counted a continued run's first step twice).
- **CZAR output:** `.czar` snapshots and framed, self-describing `.czar.hist` histories.
  - After a failed history frame, no further frames are written in that run. Reopening the file to retry moved the
    frames written so far to a backup, which a second failure overwrote.
  - NAMD's files identify energy as `kcal/mol` and distance as `angstrom`.
    Transformed coordinates use `native` rather than inheriting a potentially incorrect component unit.
- **Scripted switches:**
  - with `cv bias <name> set apply_force off` the force that was not applied is no longer taken off the total force
    of an ordinary colvar whose total force arrives one step late (the stored mean force was off by the FK force);
  - `cv bias <name> set history_dependent off` stops deposition, as in `abf` and `metadynamics`; it was ignored.
- **`stepZeroData` with geometric extended colvars only** now works where the total force arrives one step late
  (NAMD, LAMMPS): the bias asked for total forces it does not use there, and Colvars refused the combination. With an
  `alchLambda` axis the keyword is switched off, as for a delayed ordinary axis.
- **`calc_forces()` with given coordinates** returns the force of the frozen field there and leaves the records of
  the MD step alone; the coordinates used to be ignored.
- **Threads:** the density scale of the exploration term is computed through the proxy's parallel loop
  (`smp_loop`) in place of the bias's own OpenMP and CkLoop code, with identical results.
- **Speed:** the density gradient is no longer computed while the exploration term is off; the force evaluation and
  the deposit no longer allocate; a colvar without both boundaries is no longer given a domain from its placeholder
  boundary values, which put all its kernels in one cell.
- **Builds:** the test for `std::to_chars` is the same where the header is included and where it is used (they could
  disagree with MSVC).
- **Units label:** lengths in LAMMPS `metal` units are labelled `angstrom` in the `.czar` header.
- **Tests:** the three NAMD cases run on the runner's four threads (their `no_smp` markers are gone); the library
  versions of two cases refresh the applied field within their five steps.
- **Manual:** `maxForce`, `muxClamp`, `nsigmaCut`, `noSilverman`, `sigmaMaxFactor`, `nlistSkin`, `z0SampleCap` and
  `smp` have their own entries. The `.czar` header no longer says "NAMD-Colvars port".
- **Tests:** the NAMD two-dihedral case now reaches the exploration force (`biasFactor 1.5`, kernels of 0.15° at
  every step, 100 steps in the first run); it used to end before the force was switched on. Its 20-step restart
  computes the density scale on several threads (`smp inner_loop`) and reproduces the serial references. The test
  generator keeps `historyFreq` in the NAMD distance case (`tests/fk-namd.in`), which the reload test reads; the NAMD
  runner's clean-up removes `.czar.hist` and `fk-frames` files.
- **Loading a state at the step it was written** (into a new instance after `cv reset`, for example): that step's
  `.czar` event is not numbered again and its history frame is not appended again, as for a bias reloaded in place.
  The state records it in a version-4 field that was unused, so earlier version-4 builds still read the states.
- **Tests:** the distance case reloads its bias at history steps, in place and then, after `cv reset`, into a new
  instance: each history step appears once, and the new instance's trajectory and state are compared. The mixed case's distance has boundaries, walls at them and
  `subtractAppliedForce`, and leaves the boundaries in the restart. `010_lambda_dynamics_fk` runs FK on `alchLambda`.
  `tests/unittests/fk_input_errors.cpp` checks 16 refusals and their messages. The library versions of the three
  cases run without references (the test proxy applies no forces), and no FK tests are generated for LAMMPS.
- **Manual:** an external axis uses the thermodynamic force the back-end reports (NAMD's is of an earlier step); the
  automatic width is described as meant for tests.
- **Manual:** `adaptiveSigmaStride` counts the steps on which the bias runs; a bias with `timeStepFactor` above 1
  restarts exactly only at a multiple of it.
- Shorter set-up messages; no size reports for large states and histories.
- Without a positive engine temperature the warning says to give `czar_integrate` the temperature with `-t`.
- **Total forces missing on a step** (as at the start of a LAMMPS run): a sample that needs the total force of that
  step is no longer deposited with the zero Colvars puts in its place. A delayed sample waiting for it is dropped,
  with a log line. Runs where the engine provides them are unchanged (the NAMD tests bitwise).
- **`run 0`** writes no `.czar.hist` frame; it wrote one with no kernels.
- **Log:** the defaults of `maxForce` and `muxClamp` are echoed; they were blank.
- **Builds:** the bias initializes `colvardeps` with the object type. Its test for older Colvars, the presence of
  `colvars_system.h`, chose the wrong constructor for trees of 2026-07-20 that have the header; the installer now
  checks for the constructor itself.
- **Tests:** the mixed case's distance is between atoms apart from those of the dihedral, so its total force no
  longer contains the dihedral's spring force; it starts inside its boundaries (7.85 to 8.45 Å) and leaves them in
  the restart. The NAMD references come from Colvars master `0ee1bff0`.
- **Manual:** the paper describes the method (not this implementation); units in the engine's length unit;
  `zeroMeanPeriodic` acts on the loops the kernels cover; delayed axes need the back-end's `timeStepFactor` and no
  `scaledBiasingForce`; `historyFreq` needs `outputFreq` and a new process backs up `.czar.hist`; `noSilverman`
  fixes the merge width (CZAR kernels still widen); a larger `sigmaMin` raises the width cap; `maxForce` acts before
  `scaledBiasingForce`; how the cap warnings count; the keywords that may change at a restart.

### `czar_integrate`

- **Routes:**
  - **1D:** a running sum.
  - **2D and 3D:** Poisson integration as in Colvars up to 2026-05-22 (NAMD 3.0.2), restricted to the sampled
    domain. Points outside it are written as `nan`; `--colvars-literal` integrates the whole grid.
  - **Above 3D:** a network potential fitted to each kernel's own mean force, written as one- and two-axis
    Boltzmann marginals (`--marg` adds up to three axes).
- **Domain:**
  - a bin must lie within `--support-sigma` widths (default 3) of a kernel centre, so kernel tails no longer join
    regions that never connected;
  - disconnected regions are detected, and only the largest is integrated unless `--all-components` is given.
- **Refused** (exit 1, nothing written):
  - truncated or damaged kernel files (`--allow-partial` uses the usable lines);
  - two files joined with `cat`;
  - a non-positive `sigma0`;
  - kernel files without a `sigma0` or `kernel_form` line (older FK versions, whose kernel was exp(−d²/4σ²));
    the `--legacy` option that read them is removed;
  - an `axis_estimator` other than `czar`, `ti` or `abf` (a typo such as `CZAR` used to drop the density term
    from that axis);
  - a `periodic` line with fewer than `dim` values;
  - invalid options and values, and networks or `--nn-batch` values too large for `int`.
- **Fixed:** kernels far outside the domain are no longer dropped, and long batch output names are no longer cut
  short. Batch mode (`-d`) leaves out PLUMED's backups of an earlier run (`bck.*`): they used to stop the batch at
  an equal step, or enter the series at another. A file without a usable kT (Colvars without a thermostat writes 0) is integrated when `-t` gives the
  temperature, alone and in batch mode; it used to be refused before `-t` was applied.
- **Exit status:** 0 success, 1 error, 3 empty domain, 4 Poisson solve not converged. Output tables are written
  in `%.15g`.
- **Speed:** kernels are accumulated in parallel, with identical output for any thread count. A slice
  preconditioner speeds up Poisson solves on anisotropic grids.
- **Inputs:** PLUMED snapshots (including multi-replica names), Colvars `.czar` files and the last complete
  frame of a `.czar.hist`. `-d` processes a whole directory.
- **Network route on request from 2D:** `--method nn` is accepted from two axes; the automatic route is unchanged
  (Poisson in 2D and 3D, the network above). The network fits each kernel's own mean force, so it does not
  average the gradient over the kernel width as the grid route does. `--marg 0,1,2` writes the whole surface of
  a 3D file. In 1D `--method nn` exits 1 (the running sum is exact).
- **Removed:** the Monte Carlo route (`--method mc`, `--mc`). Requesting it exits 1. The old Monte Carlo options
  `-n`, `-h <num>`, `-f`, `--hill` and `--hill-factor` are accepted and ignored.

### Documentation and tests

- **`FK_EABF_INPUTS_AND_SETTINGS.md`:** every option of both front ends.
- **`FK_eABF_GOTCHAS_AND_TIPS.md`:** diagnosis and recommended settings.
- **`tests/run_tests.sh`:** a regression suite with exact references for the PLUMED action and `czar_integrate`,
  plus the Colvars mini-MD harness and the NAMD tests.
- **PLUMED module regtests** (`plumed-module/regtest/`, eight): besides the reference runs and restarts, replays
  with `--debug-forces` (history unchanged, the same forces, analytical against numerical derivatives), a two-rank,
  two-thread restart at steps above 2^32 compared bitwise with an uninterrupted one-rank run, two replicas with trial
  exchanges (`--debug-grex`), the k-d trees and merge index against the full scan past 4096 kernels, and a table of
  32 invalid inputs and restarts with their messages.
- **`czar_integrate`'s location:** the PLUMED and Colvars documentation link the FK-eABF repository, which
  distributes it.
