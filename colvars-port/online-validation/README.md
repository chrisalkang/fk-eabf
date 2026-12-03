# FK online correctness validation

This directory validates the online semantics of the Colvars FK bias (the items of
`EABF_PARITY_ORACLE.md`). `mdharness/` holds the deterministic mini-MD harness used for
bitwise run-boundary/restart and physics checks; see its README. The offline
integrator (`../../src/czar_integrate.cpp`) reads a framed `.czar.hist` by its last
complete frame.

The harness has three layers:

1. `test_semantics.py` is a numerical oracle for Colvars/eABF force semantics.
   It includes the degree-valued periodic seam, a mixed angle/distance metric,
   geometric/external/ordinary per-axis estimators, delayed-force alignment,
   old-frozen-field timing, and exact online restart state.
2. `audit_online_source.py` checks that the compiled implementation follows
   those semantics and remains gridless.  They catch errors that compile and
   run but, for example, pair a previous force with a current coordinate.
3. `validate_czar_history.py` validates real `.czar.hist` output, including
   complete frame delimiters, required per-axis metadata, kernel row sizes,
   finite values, and empty snapshots.

The source and numerical checks also pin the high-dimensional sparse-cell
crossover (exact full-scan fallback before exponential stencil enumeration),
canonical sparse-kernel accumulation order, defensive truncated-text restart
handling, and dimensionless `tilt` metadata.

Run all dependency-free checks from anywhere:

```bash
cd /path/to/fk-eabf/colvars-port/online-validation
./run_online_validation.sh
```

Audit another source directory:

```bash
./run_online_validation.sh /path/to/colvars/src
```

Also validate a history produced by NAMD:

```bash
CZAR_HISTORY=/path/to/run.fk_name.czar.hist \
  ./run_online_validation.sh /path/to/colvars/src
```

Compare two FK state blocks written at the same MD step (for example, a
continuous branch and a restarted branch):

```bash
python3 compare_fk_state.py \
  continuous.colvars.state restarted.colvars.state
```

The state comparison ignores whitespace only. Every serialized value, stable
ID, live/frozen kernel, snapshot flag, counter, pending sample, and fingerprint
must otherwise match.

The numerical oracles and validator unit tests can be run while the C++ code is
being edited. The source audit is an acceptance test and passes for the current
source. Compilation and short NAMD continuation tests are still
required for a release; a source audit cannot prove the engine call order.

Two ready-to-embed Colvars configurations are under `fixtures/`:
`namd_angle_distance.colvars` exercises a native-degree/native-length
geometric pair, and `namd_mixed_delayed.colvars` exercises one
geometric extended axis plus one delayed ordinary axis.

## Required NAMD continuation checks

For release validation, run each case continuously and as an interrupted
restart at a step that is not a `pace` or `refreshStride` boundary:

- geometric extended angle alone, crossing `+180/-180`;
- geometric extended angle plus distance;
- ordinary non-extended CV, with `subtractAppliedForce` both off and on;
- one geometric extended plus one ordinary CV;
- external/alchemical CV where available;
- `biasFactor 1` and `biasFactor > 1`;
- empty state, adaptive-sigma warmup state, and populated live/frozen state.
- pre-warmup adaptive state keeps both sigma snapshot and anchor absent, and its
  first later deposit receives a positive bandwidth;
- live state newer than frozen state resumes with the exact lagged frozen force;
- an empty frozen reload clears every SoA, neighbor-list, and cell-list cache;
- mixed delayed pending state is kept across a re-evaluated sampled step (new run
  statement or restart) when the configuration reproduces, and completed on the next
  step; otherwise it is dropped, never paired to a new coordinate; and
- text and binary v4 preserve IDs, next-ID counters, and Z0 state.

Run boundaries and restarts are exact: in the mini-MD harness, two run statements
reproduce a continuous run bitwise (refresh-aligned or not, including a delayed
axis), and binary and text restarts agree to ~1e-11, the two kinds alike (Colvars
restores the extended coordinate about 1e-14 off).  On the CUDA NAMD builds, which are not bit-reproducible, compare freeze
counts, deposit counts and the absence of dropped pending samples instead.

See `EABF_PARITY_ORACLE.md` for how every check relates to conventional eABF.
