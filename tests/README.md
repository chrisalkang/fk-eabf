# FK-eABF regression tests

```bash
tests/run_tests.sh            # everything that the tools found allow
tests/run_tests.sh --quick    # skips the 2D PLUMED surface and the harness exactness suite
```

The runner prints one `PASS` / `FAIL` / `SKIP` line per test and a summary, and exits 1 if anything failed.
- **Where output goes:** into `$TEST_OUT` if set, otherwise a new temporary directory (printed at the start and the end). Nothing is written into the repository.
- **How checks work:** they compare with exact answers within tolerances, not byte for byte, so they pass on other machines and compilers.

## Requirements and environment

| Variable | Default | Needed for |
|---|---|---|
| `CXX` | `g++` | building `czar_integrate` (C++11; OpenMP used if available) |
| `PYTHON` | `python3` | input generation and checks; needs `numpy` |
| `PLUMED` | `plumed` on `PATH` | the PLUMED section (skipped if not found) |
| `COLVARS_SRC` | unset | the Colvars mini-MD harness: a Colvars checkout (master `0ee1bff0`, tested 2026-12-03) with `colvars-port/fk-eabf-colvars.patch` applied |
| `NAMD_BIN` | unset | the NAMD library tests (also needs `COLVARS_SRC`, which holds the tests and their reference outputs) |
| `CZAR_SRC`, `FK_SRC` | `src/czar_integrate.cpp`, `src/forcekernel.cpp` | testing another version of either source |
| `TEST_OUT` | a new temporary directory | where outputs go |

**PLUMED kernel.** The runner builds the module with `$PLUMED mklib` and runs it with the same `$PLUMED`. Both must belong to one PLUMED installation:
- `mklib` takes its headers from the kernel the environment points at (`PLUMED_KERNEL`, `LD_LIBRARY_PATH`).
- A mixed environment builds a module for one version and loads it into another, which fails with an undefined symbol.
- If several PLUMED versions are installed, set `PATH`, `LD_LIBRARY_PATH` and `PLUMED_KERNEL` to the same one.

## What is tested

**czar_integrate** (about 15 s)
- **Analytic pools.** Synthetic kernel pools with exact CZAR-consistent forces (`lib/fktest.py`). RMS from the exact free energy:

  | Pool | Measured | Tolerance |
  |---|---|---|
  | 1D, flat density | 0.008 | 0.05 kT |
  | 1D, restrained (sharper than Boltzmann) | 0.009 | 0.08 |
  | 1D, periodic | 0.012 | 0.05 |
  | 1D, TI axis (`axis_estimator ti`, κ = 0) | 0.008 | 0.05 |
  | 2D, periodic | 0.014 | 0.05 |
  | 2D, one TI axis (file and `--ti-dims 1`) | 0.023 | 0.06 |
  | 3D, periodic (σ = 0.2: mostly NW smoothing) | 0.077 | 0.15 |

  Applying the density term to the TI axes (`--all-czar`) fails these tests with 0.3–0.6 kT.
- **`--colvars-literal`** equals the default route on a fully covered grid (1.5e-7, tolerance 1e-5 kT).
- **Islands:** the default keeps the largest island and writes nan elsewhere; `--all-components` integrates both.
- **Gap:** two heavily sampled regions that never connected, with an unsampled gap of 7 widths between them, stay
  separate islands (the kernel tails must not join them).
- **Truncated file:** a `.czar` cut to 60% of its lines is refused (exit 1, nothing written) and used with `--allow-partial`.
- **Damaged kernel line:** a negative width in the last line, and a last line cut in the middle,
  are refused the same way although the `nkernels` count still matches the lines; `--allow-partial` skips
  the line.
- **kT 0 in the file** (Colvars without a thermostat): refused without `-t` (exit 1, nothing written); with `-t 1`
  the same free energy as the file with kT 1, alone and in batch mode.
- **The network route above three axes:** 4D pool, small network, `--seed 7`. One-axis marginal 0.02 kT (0.02–0.08 across seeds), tolerance 0.3. Identical on 1 and 4 threads.
- **The network route on request in 3D:** `--method nn` on the 3D periodic pool, small network, `--seed 7`; the whole surface (`--marg 0,1,2`) 0.05 kT from exact, tolerance 0.15.
- **Invalid command lines:** 19 cases exit 1 and write nothing:
  - bad numbers;
  - misspelled single-dash options (`-seed`, `-grid`, `-ti-dims`);
  - out-of-range values;
  - axes that do not exist;
  - the removed Monte Carlo route;
  - the network route in 1D;
  - a `--nn-batch` or a network too large for `int`.

  The old Monte Carlo options `-n`, `-h` are accepted and ignored.
- **Exit statuses:**
  - empty domain: 3;
  - Poisson solve not converged: 4;
  - missing batch directory: 1;
  - batch output-name collision: 1, with nothing written.
- **Batch and history files:**
  - multi-replica batch names (`FEL_<step>.<replica>.dat`);
  - a framed `.czar.hist` with a truncated last frame (the last complete frame is used);
  - PLUMED's backups of an earlier run (`bck.<N>.<name>`) in the directory are not read.
- **Invalid kernel files** exit 1 and write nothing: two files joined with `cat`, a zero `sigma0`, a misspelt
  `axis_estimator` (`CZAR`, which would otherwise drop the density term from that axis) and a `periodic` line
  with fewer than `dim` values.

**PLUMED** (about 1 min, 2 min without `--quick`)
- **T1:** 1D double well with an entropic term (pesmd, 0.5 M steps). RMS 0.10 kT, tolerance 0.3; barrier 4.60 against the exact 4.74, tolerance 0.45.
- **T2:** 2D periodic surface with the zero-mean gauge (1 M steps). RMS 0.15 kT, tolerance 0.35. Skipped with `--quick`.
- **T3:** 2D surface with one periodic and one bounded axis, so the gauge acts per slice of the bounded one (1 M steps). RMS 0.15 kT, tolerance 0.35. Skipped with `--quick`.
- **Adaptive width (`SIGMA` omitted):** the base width stays at the warmup estimate, and the warmup steps (50 in the
  driver run) apply no spring force.
- **`MAXFORCE`:** one saturation warning with `MAXFORCE=2` (also with `NOKERNELINFO`), none at the default.
- **Driver restart:** a run split at step 300 ends in the same `fk.state.dat` as a continuous run. A state ahead of the MD step is refused.
- **Restarts that run no step:** after a crash at step 321 (state file of step 300, checkpoint state of step 200), two
  restarts that end before their first step (`plumed benchmark --nsteps 0`) leave both files alone, and the restart
  from step 200 ends in the same `fk.state.dat` as the continuous run. Skipped with PLUMED 2.9, which has no
  `benchmark`.
- **Restart that only replays the last step:** after runs to step 300 and on to step 599, a restart on the one frame
  of step 599 leaves the checkpoint states of steps 599 and 300 in place.
- **Checkpoints on consecutive steps:** with the engine's checkpoint signal at every step, the two checkpoint states
  at the end are those of the last two checkpoints. Skipped before PLUMED 2.11, whose driver gives the signal.
- **`<cv>_springforce`:** on every printed step F²/2κ equals `bias`, and F = κ(z − λ) with λ from the row before's
  `<cv>_fict` (λ after that step): in the driver run, through the warmup, and on a 2D periodic surface across the
  period. The split run's rows, the replayed step 300 included, equal the continuous run's.
- **λ noise across C++ libraries:** a state written on Linux with libstdc++ (`fixtures/plumed_libstdcxx_20261124.state.dat`,
  the driver run's first 300 steps) continues to the same generator words, and to the same λ within 1e-9, as this
  build's continuous run. An `RNG` line in libc++'s form is refused.
- **Unit scaling:** q and 10⁻⁷ q give the same widths after rescaling.
- **`UPDATE_IF`:** `FKERNELABF` inside a block is refused on the step whose update the block skips: from the first
  step, and when only the last step is skipped. Inside an always-true block it ends in the same `fk.state.dat` as
  without the block.
- **State write failures:** with the temporary files blocked by directories, the errors name their own errno; a
  restart whose `.tmp` cannot be written keeps the older `fk.state.dat` untouched, and no checkpoint state is made
  from it.
- **Backups:** the loaded state is kept as `bck.last.fk.state.dat` (and no `fk.state.dat.bck.N`); a run with
  `RESTART_ALLOW_FRESH` and no state moves an earlier run's checkpoint state and CZAR snapshot to `bck.0.*` and
  continues as the continuous run; a non-numeric `PLUMED_MAXBACKUP` stops the run and deletes nothing.
- **Refusals:** an undocumented negative `TEMP`, a non-finite `LAMBDA_MAX` and `MAXFORCE`; a CV that turns infinite at step 251 stops the run there;
  a state of format 10; `NUMERICAL_DERIVATIVES`; a vector argument (not with PLUMED 2.9, which has none); `KAPPA=`,
  `TAU=` or `FRICTION=` without a value.
- **Kernel-info file:** written with PLUMED's fields, starting with `time` and `step`.
- **CZAR snapshot header:** it names the estimator of each axis (`axis_estimator czar`).
- **CV beyond a λ wall at the start:** with `LAMBDA_MAX` below the starting CV, λ starts on the wall: with a fixed
  `SIGMA` the first spring force is κ(z − wall), and with an automatic width `<cv>_fict` stays inside through the
  warmup.
- **No `SIGMA_MIN`:** a one-CV input runs without a width floor (its CZAR file says `sigma_min_mode none`); with three
  CVs the log warns.
- **Periodic width limit:** with `SIGMA=1` rad on a 2π period, and with an automatic width on a
  flat periodic surface, every kernel of the snapshot ends at or before the antipode of its centre
  (`NSIGMACUT`·σ ≤ π; capped at π/4). A `SIGMA_MIN` above the limit is refused. A state of an earlier development
  version with wider
  kernels (`fixtures/plumed_wide_20261023.state.dat`, a copy restamped to step 0, where `pesmd` starts) restarts with
  every estimator kernel clamped.

**Colvars**
- **Always:**
  - the source audit `colvars-port/online-validation/run_online_validation.sh` (83 checks, python only);
  - the trajectory comparator `mdharness/cmptraj.py`: an empty trace, a trace that stops early,
    a short row and a non-finite value fail; a step evaluated twice (a run boundary) counts once.
- **With `COLVARS_SRC`:**
  - the mini-MD harness build;
  - unit labels for linear distance/angle CVs and their squared forms; also `customFunction` when Lepton is available;
  - `run_exactness.sh` (run boundaries and restarts; skipped with `--quick`): every harness run must succeed,
    in an emptied directory, and every trace must hold each step 0–2000;
  - the adaptive width staying at the warmup estimate;
  - a one-sample periodic warmup state loading with roundoff in its second moment, and a damaged second moment being refused;
  - without `sigmaMin`: one colvar runs without a width floor (`sigma_min_mode none`), four colvars are warned about;
  - the `maxForce` saturation warning;
  - a non-finite colvar stopping the run at that step, on an ordinary (delayed) axis and on an extended one;
  - a window that contains the colvar's wrapping point refused, and running once `wrapAround` moves the point out;
  - `stepZeroData` without `sigma0` refused;
  - restarts: a state written at 300 K on an axis without a spring is refused at 600 K (text and
    binary) and continues at 300 K; a change of the target temperature between two run statements stops the
    run; a state written with `zeroMeanPeriodic` on is refused with it off and the reverse, and without a
    periodic axis either setting continues; a state of an earlier development version with 60-degree
    kernels (`fixtures/colvars_wide_20261023.state`) is refused for its older fingerprint, and with this run's
    fingerprint put in its place for its widths above the 45-degree limit;
  - `fkprobe` on saved states: with `sigma0 60` (degrees) the kernels are capped at 45, so no
    kernel reaches past its antipode; with three periodic cells, neighbour lists built at two points within
    the skin give bitwise-identical sums (the check reports "not tested", and fails, unless the dense cell
    list is in use and the stencil wraps).
  - `calc_forces()` with given coordinates (`fkprobe ... values`): the force of the frozen field at those
    coordinates, with the applied force, the counters and the call count of the MD step unchanged.

**NAMD** (with `NAMD_BIN` and `COLVARS_SRC`)
- **The tests:** the three FK library tests (`000_distance-extended_fk`, `000_dihedral2-extended_fk`, `000_dihedral-extended-distance_fk`). Each runs as the Colvars `run_tests.sh` runs it (four threads, original and restart). The distance fixture also reloads the bias in place and then, after `cv reset`, into a new instance, both at history steps, and compares the CZAR history steps and indices; the two-dihedral restart runs with `smp inner_loop`; the mixed case's distance has boundaries and walls and leaves the boundaries in the restart. Each case is compared with its reference outputs at 1e-6 relative.
- **`stepZeroData`** with geometric extended colvars only: the run starts and samples the first step (one sample more
  than without the keyword).
- **Exploration force:** the two-dihedral case (narrow kernels at every step, 100 steps, `biasFactor 1.5`) passes
  the 64 samples and 8 kernels that switch the exploration force on in its first run, and keeps it on in the 20-step
  restart.
- **Scripted switches,** on the mixed case (the distance's total force arrives one step late): after
  `cv bias fk1 set apply_force off` no force reaches the colvars and the kernel holds the plain total force of its
  samples; after `cv bias fk1 set history_dependent off` nothing is deposited.
- **CPU builds** match at the tolerance. The references were written on four threads, the Colvars runner's default;
  runs on several threads differ from each other in the last digits.
- **CUDA builds** differ by up to ~1e-4 on a few tokens and are not expected to pass.
