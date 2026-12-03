# FK online semantics compared with Colvars eABF

This is the parity oracle used by the tests.  “Parity” means the same Colvars
coordinate, force sign, time alignment, and user-visible CV support.  It does
not mean replacing FK's gridless kernel estimator with eABF's histogram grid.

| Item | FK behavior | Conventional eABF comparison |
|---|---|---|
| 1. Per-axis force handling | Classify each scalar axis independently as geometric extended, external/TI, current ordinary, or delayed ordinary. Supported combinations stay supported. | `colvarbias_abf` also queries force capability per colvar. An extended geometric colvar supplies its restraint force; an external colvar supplies a current thermodynamic force; an ordinary colvar supplies projected total force. FK must not turn one extended axis into a global mode for every axis. |
| 2. Time alignment and own-force subtraction | Store the whole sampled coordinate, its immediate per-axis estimators, and the FK force actually applied on that step. Complete delayed ordinary force on the next valid update. If `subtractAppliedForce` is off, subtract the stored sampled-step FK force; if on, do not subtract it again. | eABF keeps `force_bin` for delayed total force and in `update_system_force()` uses total force unchanged when `f_cv_subtract_applied_force` or current-step force is enabled; otherwise it subtracts the previous ABF force. FK delays the full joint kernel sample when any axis is delayed, because a kernel is one joint observation; eABF can update per-axis grid indices independently. |
| 3. Native periodic geometry and fluctuation | Use `0.5*dist2_lgrad(lambda,z)` for signed periodic displacement. Keep NAMD/Colvars native degrees and ångströms. The only width floor is the user's `sigmaMin`, as in OPES (none without it). Full intrinsic periods wrap; bounded partial windows do not become periodic kernel topology. | eABF delegates binning and extended spring force to Colvars. In `colvar::update_extended_Lagrangian()`, the geometric system force is `(-0.5*k)*dist2_lgrad(x_ext,x)`, so a `179/-179` degree pair uses `-2 degrees`, not `358` and not radians. The FK oracle uses the identical expression. |
| 4. Per-axis estimator meaning | Geometric extended: estimator position is real `z`, force is `k(z-lambda)`. External/TI: estimator position is lambda, force is the current thermodynamic force (`-dE/dlambda` for `alchLambda`). Ordinary: estimator position is its aligned CV value, force is aligned system force. | eABF's CZAR data uses actual values for extended coordinates and the system-force channel; ordinary ABF accumulates system force. External `alchLambda` converts `dE/dlambda` to force with a minus sign in Colvars. FK uses distinct metadata/formulas because the CZAR entropic correction only belongs to geometric extended axes. |
| 5. Gridless frozen online force | Evaluate the direct Nadaraya-Watson force from the frozen kernel snapshot. Each step: complete a delayed tuple from an earlier step, update adaptive state, refresh the frozen field on a refresh step (at most once per processed step, as in the PLUMED action), evaluate the force, and finally schedule/deposit the current sample. No Poisson/grid projection is added. | Conventional eABF applies a binned mean-force estimate and WTM-eABF obtains its exploration boost from metadynamics. It does not require an online Poisson solve for ordinary ABF. FK intentionally differs in representation (kernels, frozen refresh cadence) while retaining the ABF sign and “do not let the sample being accumulated change the force already applied to that same sample” causality. |
| 6. Exact restart | Serialize live and frozen pools, stable IDs/counters, real empty-vs-present sigma snapshots, adaptive statistics/anchor, Z0 and ready flag, current applied force, and any pending aligned sample. Use an immutable configuration fingerprint. Restore the frozen field exactly rather than re-freezing it from live state. | eABF serializes the accumulated grids that determine the resumed bias. FK has two online fields (live and frozen), so serializing only live kernels and regenerating frozen state changes the next force and is not equivalent restart behavior. |
| 7. Optimized-path validation | Invalidate merge/frozen neighbor caches on every mutation that changes their coverage assumptions; size frozen cells from actual frozen sigmas; reject non-finite or impossible state/config values and allocation overflow. Optimized evaluation must equal a full frozen-pool scan. | eABF's grid lookup has no kernel neighbor-list cache. Its relevant parity property is that an optimization cannot change which observations contribute. FK therefore needs stronger cache invariants than eABF, but no new sampling restriction. |
| 8. Framed history | Write every `.czar.hist` snapshot between `snapshot_begin`/`snapshot_end`, including zero-kernel snapshots, and include energy/CV unit fields, period, and per-axis estimator type. Current NAMD headers use `native`/`native_length` because its printable proxy-unit name is unset; numerical kcal/mol/ångström semantics are unchanged. | eABF writes self-contained count/gradient history artifacts. FK appends multiple variable-length kernel snapshots to one stream; framing is the equivalent unambiguous record boundary and prevents a stale nonempty file from masquerading as a current empty snapshot. |

## Key angle-plus-distance oracle

For `lambda_angle = 179 deg`, `z_angle = -179 deg`, and
`kappa_angle = 0.5 kcal mol^-1 deg^-2`:

```text
0.5 * dist2_lgrad(lambda,z) = -2 deg
k(z-lambda)                 = +1 kcal mol^-1 deg^-1
```

For a second distance axis, its displacement and sigma remain in ångströms.
The joint kernel distance is the sum of the two per-axis dimensionless squared
ratios.  No degree/radian or ångström/nanometre conversion couples the axes.

Offline, `czar_integrate` applies the geometric CZAR density correction only to
axes marked `czar` on the `axis_estimator` line, not to ordinary/TI axes.

## Retained differences and limits

- FK freezes the kernel population that drives the applied field at
  `refreshStride`; eABF updates its histogram/grid through its own accumulation
  and ramp schedule.
- If any FK axis has a delayed ordinary force, FK delays the whole joint tuple
  because one kernel is one multidimensional observation. eABF can retain
  component/bin timing separately.
- Omitted `CZARestimator` follows conventional eABF: it resolves to `on` when
  at least one restrained geometric extended coordinate is present and to
  `off` otherwise. Explicit `on` or `off` wins.
- The direct multidimensional NW mean-force field may have finite-sample curl.
  This is acceptable for the online exploration force because free-energy
  recovery uses the separately accumulated estimator kernels. No online
  Poisson/grid projection is part of the FK method.
- The PLUMED action always reflects a non-periodic fictitious coordinate at
  its configured domain. Colvars requires explicit
  `reflectingLowerBoundary`/`reflectingUpperBoundary` flags; merely setting
  `lowerBoundary`/`upperBoundary` does not constrain the extended coordinate.
  Conventional eABF additionally gates accumulation and applied force outside
  its grid. The port warns at startup for a non-periodic extended or external
  axis without both reflecting boundaries; it does not gate.
- NAMD exposes a single global alchemical derivative, so more than one
  `alchLambda` axis is rejected. This backend limit is not a general rejection
  of geometric/external/ordinary mixtures.
