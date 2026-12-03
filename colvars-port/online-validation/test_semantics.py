#!/usr/bin/env python3
"""Small, dependency-free oracles for the FK online semantics.

These tests do not reimplement the kernel estimator. They pin the parts that
are easiest to regress at the Colvars boundary: native periodic geometry,
per-axis estimator meaning, delayed-force alignment, frozen-field timing
(PLUMED order, once per processed step), and the restart state that controls
the next online force.
"""

from __future__ import annotations

import copy
import json
import math
import unittest
from dataclasses import asdict, dataclass
from typing import List, Optional


def native_periodic_delta(a: float, b: float, period: Optional[float]) -> float:
    """Reference for 0.5*dist2_lgrad(a,b), in the CV's native unit."""
    delta = a - b
    if period is None:
        return delta
    delta -= period * math.floor(delta / period + 0.5)
    return delta


def geometric_extended_force(
    lambda_value: float, actual_value: float, kappa: float, period: Optional[float]
) -> float:
    """The eABF spring/system-force estimator kappa*(z-lambda)."""
    return -kappa * native_periodic_delta(lambda_value, actual_value, period)


def ordinary_system_force(
    reported_total: float, applied_at_sample_step: float, subtract_applied_force: bool
) -> float:
    """Mirror colvarbias_abf::update_system_force() for delayed ordinary CVs."""
    if subtract_applied_force:
        return reported_total
    return reported_total - applied_at_sample_step


@dataclass(eq=True)
class PendingSample:
    step: int
    lambda_values: List[float]
    estimators: List[float]
    forces: List[Optional[float]]
    applied: List[float]


@dataclass(eq=True)
class OnlineState:
    live_field: List[float]
    frozen_field: List[float]
    pending: Optional[PendingSample]
    next_lambda_id: int
    next_estimator_id: int
    z0: float
    z0_ready: bool

    def round_trip(self) -> "OnlineState":
        raw = json.loads(json.dumps(asdict(self), sort_keys=True))
        if raw["pending"] is not None:
            raw["pending"] = PendingSample(**raw["pending"])
        return OnlineState(**raw)


def snapshot_or_absent(values: Optional[List[float]]) -> Optional[List[float]]:
    """Compatibility rule: legacy all-zero snapshots meant 'not present'."""
    if values is None or not values or all(value == 0.0 for value in values):
        return None
    return values


def complete_pending_or_drop(
    pending: Optional[PendingSample], can_accumulate: bool
) -> Optional[PendingSample]:
    """A tuple from an earlier step is completed only on an eligible step; never mispaired."""
    if pending is None or not can_accumulate:
        return None
    return pending


def keep_pending_on_reevaluation(
    pending: Optional[PendingSample],
    step: int,
    can_accumulate: bool,
    lambda_values: List[float],
    estimators: List[float],
    applied_now: List[float],
    periods: Optional[List[Optional[float]]] = None,
    tolerance: float = 1.0e-9,
) -> Optional[PendingSample]:
    """A re-evaluated sampled step (new run statement / restart) keeps its tuple when it
    reproduces the same configuration, and records the force actually applied now."""
    if pending is None or pending.step != step or can_accumulate:
        return None
    if periods is None:
        periods = [None] * len(lambda_values)
    for now, then, period in zip(lambda_values + estimators,
                                 pending.lambda_values + pending.estimators,
                                 list(periods) + list(periods)):
        if abs(native_periodic_delta(now, then, period)) > tolerance * max(1.0, abs(then)):
            return None
    kept = copy.deepcopy(pending)
    kept.applied = list(applied_now)
    return kept


def refresh_due(step: int, refresh_stride: int, last_snap_at_entry: int, live_nonempty: bool) -> bool:
    """Once-per-processed-step guard: read last_snap BEFORE this evaluation can seed it
    (the first deposit may happen while completing a delayed tuple, ahead of the refresh)."""
    return step % refresh_stride == 0 and live_nonempty and last_snap_at_entry != step


def online_step(
    state: OnlineState,
    *,
    refresh: bool,
    deposited_live_force: Optional[float] = None,
    already_processed_step: bool = False,
) -> float:
    """PLUMED order: refresh (at most once per processed step), apply the frozen
    field, then deposit.  A sample never modifies the field that biased it."""
    if refresh and not already_processed_step:
        state.frozen_field = copy.deepcopy(state.live_field)
    applied = state.frozen_field[0] if state.frozen_field else 0.0
    if deposited_live_force is not None:
        state.live_field = [deposited_live_force]
    return applied


def sparse_stencil_allowed(dimensions: int, reach: int, frozen_count: int) -> bool:
    """Sparse-stencil crossover: fall back to a full scan before the stencil nears its cost."""
    if reach < 0:
        return False
    stencil = 1
    span = 2 * reach + 1
    for _ in range(dimensions):
        stencil *= span
        if stencil * 4 >= frozen_count:
            return False
    return True


def relative_density_median(values: List[float]) -> float:
    """FK Z0: median density, with a floor relative to the sampled peak."""
    kept = sorted(value for value in values if value > 0.0 and math.isfinite(value))
    if len(kept) < 8:
        raise ValueError("density gate not met")
    middle = len(kept) // 2
    median = kept[middle]
    if len(kept) % 2 == 0:
        median = 0.5 * kept[middle - 1] + 0.5 * median
    floor = max(kept[-1] * 1.0e-18, 1.0e-300)
    return max(median, floor)


class NativeGeometryTests(unittest.TestCase):
    def test_degree_angle_seam_matches_colvars_metric(self) -> None:
        # lambda=179 deg and z=-179 deg are separated by -2 deg, not +358.
        self.assertEqual(native_periodic_delta(179.0, -179.0, 360.0), -2.0)
        self.assertAlmostEqual(
            geometric_extended_force(179.0, -179.0, 0.5, 360.0), 1.0
        )

    def test_angle_and_distance_keep_independent_native_units(self) -> None:
        # The Mahalanobis metric divides each native-coordinate displacement by
        # its own native-coordinate sigma; no deg<->rad or A<->nm conversion is
        # inserted between the axes.
        angle_delta = native_periodic_delta(179.0, -179.0, 360.0)
        distance_delta = native_periodic_delta(10.2, 10.0, None)
        d2 = (angle_delta / 10.0) ** 2 + (distance_delta / 0.5) ** 2
        self.assertAlmostEqual(d2, 0.20)
        self.assertAlmostEqual(math.exp(-0.5 * d2), math.exp(-0.10))

    def test_partial_angular_window_is_nonperiodic_kernel_topology(self) -> None:
        # A 100..160 degree sampling window is not a full intrinsic period.
        self.assertEqual(native_periodic_delta(159.0, 101.0, None), 58.0)


class PerAxisEstimatorTests(unittest.TestCase):
    def test_geometric_external_and_ordinary_estimators_are_distinct(self) -> None:
        geometric_mu = geometric_extended_force(179.0, -179.0, 0.5, 360.0)
        external_mu = -7.25  # -dE/dlambda, current-step TI estimator
        ordinary_mu = ordinary_system_force(9.0, 2.0, False)
        self.assertEqual([geometric_mu, external_mu, ordinary_mu], [1.0, -7.25, 7.0])

    def test_subtract_applied_force_matches_abf_flag_semantics(self) -> None:
        # When the colvar already subtracts applied bias, ABF/FK must not do so
        # a second time. Otherwise, subtract the force from the sampled step.
        self.assertEqual(ordinary_system_force(7.0, 2.0, True), 7.0)
        self.assertEqual(ordinary_system_force(9.0, 2.0, False), 7.0)

    def test_any_delayed_axis_delays_the_whole_joint_sample(self) -> None:
        pending = PendingSample(
            step=20,
            lambda_values=[179.0, 3.0, 8.0],
            estimators=[-179.0, 3.0, 8.0],
            forces=[1.0, -7.25, None],
            applied=[0.5, -0.25, 2.0],
        )
        next_lambda = [-150.0, 4.0, 12.0]
        delayed_total_from_step_20 = 9.0
        pending.forces[2] = ordinary_system_force(
            delayed_total_from_step_20, pending.applied[2], False
        )
        self.assertEqual(pending.lambda_values, [179.0, 3.0, 8.0])
        self.assertNotEqual(pending.lambda_values, next_lambda)
        self.assertEqual(pending.forces, [1.0, -7.25, 7.0])


class FrozenTimingAndRestartTests(unittest.TestCase):
    def test_refresh_step_uses_new_frozen_field(self) -> None:
        state = OnlineState([5.0], [2.0], None, 9, 4, 1.0, True)
        at_refresh = online_step(state, refresh=True, deposited_live_force=8.0)
        after_refresh = online_step(state, refresh=False)
        self.assertEqual(at_refresh, 5.0)      # field frozen at this step biases it
        self.assertEqual(after_refresh, 5.0)
        self.assertEqual(state.live_field, [8.0])

    def test_reevaluated_refresh_step_reproduces_its_force(self) -> None:
        state = OnlineState([5.0], [2.0], None, 9, 4, 1.0, True)
        first = online_step(state, refresh=True, deposited_live_force=8.0)
        again = online_step(state, refresh=True, already_processed_step=True)
        self.assertEqual(first, again)
        # Without the once-per-step guard the step's own deposit would leak in.
        leaky = copy.deepcopy(state)
        self.assertEqual(online_step(leaky, refresh=True), 8.0)

    def test_first_deposit_in_completion_does_not_skip_refresh(self) -> None:
        # First evaluation of step 2: last_snap was -1 at entry; completing the delayed
        # tuple seeds the merge width (last_snap := 2) before the refresh check.
        self.assertTrue(refresh_due(2, 2, last_snap_at_entry=-1, live_nonempty=True))
        # Re-evaluation of step 2 (new run statement / restart): already processed.
        self.assertFalse(refresh_due(2, 2, last_snap_at_entry=2, live_nonempty=True))

    def test_reevaluated_sampled_step_keeps_pending_across_periodic_seam(self) -> None:
        pending = PendingSample(50, [180.0, 9.5], [180.0, 9.5], [1.0, None], [0.2, 3.0])
        kept = keep_pending_on_reevaluation(
            pending, 50, False, [-180.0, 9.5], [-180.0, 9.5], [0.2, 3.0], [360.0, None])
        self.assertIsNotNone(kept)

    def test_reevaluated_sampled_step_keeps_pending_tuple(self) -> None:
        pending = PendingSample(50, [179.0, 9.5], [-179.0, 9.5], [1.0, None], [0.2, 3.0])
        kept = keep_pending_on_reevaluation(
            pending, 50, False, [179.0, 9.5], [-179.0, 9.5], [0.25, 3.0])
        self.assertIsNotNone(kept)
        self.assertEqual(kept.applied, [0.25, 3.0])
        self.assertIsNone(keep_pending_on_reevaluation(
            pending, 50, False, [178.0, 9.5], [-179.0, 9.5], [0.2, 3.0]))
        self.assertIsNone(keep_pending_on_reevaluation(
            pending, 50, True, [179.0, 9.5], [-179.0, 9.5], [0.2, 3.0]))
        self.assertIsNone(keep_pending_on_reevaluation(
            pending, 52, False, [179.0, 9.5], [-179.0, 9.5], [0.2, 3.0]))

    def test_exact_restart_preserves_next_force_and_pending_alignment(self) -> None:
        pending = PendingSample(50, [179.0, 9.5], [-179.0, 9.5], [1.0, None], [0.2, 3.0])
        state = OnlineState([8.0], [5.0], pending, 17, 12, 0.75, True)
        restored = state.round_trip()
        self.assertEqual(restored, state)
        self.assertEqual(
            online_step(restored, refresh=False), online_step(state, refresh=False)
        )
        self.assertEqual(restored.pending.applied, [0.2, 3.0])

    def test_absent_snapshot_does_not_roundtrip_as_zero_bandwidth(self) -> None:
        self.assertIsNone(snapshot_or_absent(None))
        self.assertIsNone(snapshot_or_absent([0.0, 0.0]))
        self.assertEqual(snapshot_or_absent([5.0, 0.5]), [5.0, 0.5])

    def test_invalid_first_restart_sample_drops_pending_instead_of_mispairing(self) -> None:
        pending = PendingSample(
            50, [179.0, 9.5], [-179.0, 9.5], [1.0, None], [0.2, 3.0]
        )
        self.assertIsNone(complete_pending_or_drop(pending, can_accumulate=False))
        self.assertEqual(complete_pending_or_drop(pending, can_accumulate=True), pending)


class CacheCrossoverTests(unittest.TestCase):
    def test_hd_stencil_falls_back_before_exponential_enumeration(self) -> None:
        # A reach-1 stencil in 20D contains 3^20 cells. The sparse cache must
        # abandon it early and perform the exact O(M) scan instead.
        self.assertFalse(sparse_stencil_allowed(20, 1, 1_000_000))

    def test_sparse_stencil_remains_available_when_decisively_cheaper(self) -> None:
        self.assertTrue(sparse_stencil_allowed(4, 1, 10_000))

    def test_extreme_dense_reach_uses_exact_full_scan_fallback(self) -> None:
        self.assertFalse(sparse_stencil_allowed(1, 10**12, 1_000))


class ExplorationDensityTests(unittest.TestCase):
    def test_z0_floor_is_relative_not_absolute(self) -> None:
        densities = [value * 1.0e-50 for value in range(1, 9)]
        z0 = relative_density_median(densities)
        self.assertAlmostEqual(z0, 4.5e-50)
        self.assertLess(z0, 1.0e-10)

    def test_z0_ignores_only_nonpositive_or_nonfinite_junk(self) -> None:
        densities = [float("nan"), float("inf"), 0.0] + [1.0e-80] * 8
        self.assertEqual(relative_density_median(densities), 1.0e-80)


if __name__ == "__main__":
    unittest.main(verbosity=2)
