#!/usr/bin/env python3
"""Source-level checks of how colvarbias_fk couples to Colvars.

Pattern checks on colvarbias_fk.{cpp,h} that
complement compilation and NAMD tests: they catch coupling errors, such as a
same-step/previous-step force mismatch, that compile and run silently.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys
from typing import List


def function_body(source: str, name: str) -> str:
    marker = f"colvarbias_fk::{name}"
    signature = re.search(re.escape(marker) + r"\s*\(", source)
    if signature is None:
        raise ValueError(f"missing function {marker}")
    start = signature.start()
    opening = source.find("{", start)
    if opening < 0:
        raise ValueError(f"missing body for {marker}")

    depth = 0
    state = "code"
    quote = ""
    index = opening
    while index < len(source):
        char = source[index]
        nxt = source[index + 1] if index + 1 < len(source) else ""
        if state == "code":
            if char == "/" and nxt == "/":
                state = "line_comment"
                index += 2
                continue
            if char == "/" and nxt == "*":
                state = "block_comment"
                index += 2
                continue
            if char in ('"', "'"):
                state, quote = "string", char
            elif char == "{":
                depth += 1
            elif char == "}":
                depth -= 1
                if depth == 0:
                    return source[opening + 1 : index]
        elif state == "line_comment":
            if char == "\n":
                state = "code"
        elif state == "block_comment":
            if char == "*" and nxt == "/":
                state = "code"
                index += 2
                continue
        elif state == "string":
            if char == "\\":
                index += 2
                continue
            if char == quote:
                state = "code"
        index += 1
    raise ValueError(f"unterminated body for {marker}")


class Audit:
    def __init__(self) -> None:
        self.errors: List[str] = []
        self.passes: List[str] = []

    def require(self, condition: bool, label: str) -> None:
        if condition:
            self.passes.append(label)
        else:
            self.errors.append(label)

    def contains(self, text: str, pattern: str, label: str) -> None:
        self.require(re.search(pattern, text, re.MULTILINE | re.DOTALL) is not None, label)

    def excludes(self, text: str, pattern: str, label: str) -> None:
        self.require(re.search(pattern, text, re.MULTILINE | re.DOTALL) is None, label)

    def ordered(self, text: str, labels_and_patterns: list[tuple[str, str]], label: str) -> None:
        positions = []
        for sublabel, pattern in labels_and_patterns:
            match = re.search(pattern, text, re.MULTILINE | re.DOTALL)
            if match is None:
                self.errors.append(f"{label}: missing {sublabel}")
                return
            positions.append(match.start())
        self.require(positions == sorted(positions), label)


def main() -> int:
    default_root = pathlib.Path(__file__).resolve().parents[1] / "colvars-port"
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=pathlib.Path, default=default_root)
    args = parser.parse_args()
    cpp_path = args.source_dir / "colvarbias_fk.cpp"
    header_path = args.source_dir / "colvarbias_fk.h"
    try:
        cpp = cpp_path.read_text(encoding="utf-8")
        header = header_path.read_text(encoding="utf-8")
        update = function_body(cpp, "update")
        collect = function_body(cpp, "collect_force_sample_")
        deposit = function_body(cpp, "deposit_aligned_sample_")
        calc = function_body(cpp, "calc_forces")
        wrap = function_body(cpp, "wrap_diff_")
        rebuild_cells = function_body(cpp, "rebuild_frozen_cell_list_")
        collect_stencil = function_body(cpp, "collect_frozen_stencil_")
        refresh_z0 = function_body(cpp, "refresh_z0_")
        rebuild_frozen_nlist = function_body(cpp, "rebuild_frozen_nlist_")
        read_pool = function_body(cpp, "read_pool_state_")
        rebuild_after_read = function_body(cpp, "rebuild_after_read_")
        fingerprint = function_body(cpp, "compute_configuration_fingerprint_")
        native_unit = function_body(cpp, "native_cv_unit_")
        init = function_body(cpp, "init")
        output = function_body(cpp, "write_output_files")
        write_history = function_body(cpp, "write_z_pool_")
    except (OSError, ValueError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1

    audit = Audit()

    # 1. Axis modes are independent; geometric eABF, external/TI, and ordinary
    # ABF force channels may coexist.
    for field in ("fk_axis_czar_", "fk_axis_external_", "fk_axis_delayed_"):
        audit.contains(header, rf"\b{field}\b", f"item 1: declares {field}")
    audit.contains(cpp, r"f_cv_external", "item 1: classifies external axes")
    audit.contains(cpp, r"f_cv_extended_Lagrangian", "item 1: classifies extended axes")
    audit.contains(cpp, r"f_cv_total_force_current_step", "item 1: classifies force timing")
    audit.excludes(
        cpp,
        r"(cannot|unsupported|reject)[^\n]{0,80}(mix|combination).*(external|geometric)|"
        r"(external|geometric)[^\n]{0,80}(mix|combination).*(cannot|unsupported|reject)",
        "item 1: does not reject supported per-axis mixtures",
    )

    # 2. Delayed forces retain the whole joint coordinate and the force actually
    # applied on that sampled step, matching conventional ABF's force-bin logic.
    for field in (
        "fk_pending_lambda_",
        "fk_pending_estimator_",
        "fk_pending_force_",
        "fk_pending_applied_",
    ):
        audit.contains(update, rf"\b{field}\b", f"item 2: update uses {field}")
    audit.contains(
        update,
        r"f_cv_subtract_applied_force",
        "item 2: honors the user's subtractAppliedForce semantics",
    )
    audit.contains(
        update,
        r"total_force\s*\(\s*\).*fk_pending_applied_|"
        r"fk_pending_applied_.*total_force\s*\(\s*\)",
        "item 2: delayed ordinary force is paired with stored applied force",
    )
    audit.contains(
        deposit,
        r"fk_last_accum_step_",
        "item 2: duplicate run-boundary accumulation is guarded",
    )
    audit.excludes(header, r"\bend_of_step\b", "item 2: end_of_step is the base class's, with no sampling side effects")

    # 3. Periodic geometry comes from Colvars in native units (degrees for angles
    # in NAMD); the only width floor is the user's sigmaMin, as in OPES.  The kernel metric rounds to the nearest
    # image of the cached native period (0.5*dist2_lgrad for a scalar periodic CV);
    # the spring force uses dist2_lgrad; a partial window wider than half a period
    # is rejected at init.
    audit.contains(wrap, r"fk_period_\s*\[\s*i\s*\]", "item 3: kernel metric uses the native colvar period")
    audit.contains(wrap, r"std::floor\s*\(\s*d\s*/\s*P\s*\+\s*0\.5\s*\)", "item 3: kernel metric is minimum-image round-to-nearest")
    audit.contains(collect, r"dist2_lgrad", "item 3: spring force uses the native Colvars metric")
    audit.contains(cpp, r"more than half its period", "item 3: ambiguous partial periodic windows are rejected")
    audit.contains(cpp, r"no sigmaMin with", "item 3: a missing sigmaMin is reported with three or more colvars")
    audit.excludes(cpp, r"extended_fluctuation", "item 3: no width floor from extendedFluctuation, which needs no Colvars accessor")
    audit.excludes(wrap, r"M_PI|pi\s*\(|180\.0\s*/|/\s*180\.0", "item 3: no angle unit conversion in online geometry")

    # 4. The estimator coordinate/force are selected per axis.
    audit.contains(collect, r"fk_axis_czar_", "item 4: geometric/CZAR branch is per-axis")
    audit.contains(collect, r"actual_value\s*\(\s*\)", "item 4: geometric estimator uses actual z")
    audit.contains(collect, r"dist2_lgrad", "item 4: geometric force is the exact extended spring")
    audit.contains(collect, r"fk_axis_external_", "item 4: external/TI branch is per-axis")
    audit.contains(collect, r"get_dE_dlambda|total_force", "item 4: external force uses current thermodynamic derivative")
    audit.contains(deposit, r"add_sample_\s*\(\s*true\s*,\s*q_est", "item 4: estimator pool receives the per-axis estimator tuple")

    # 5. Biasing stays gridless: complete delayed tuples, refresh the frozen
    # direct-NW field once per processed step, evaluate it, then deposit.
    audit.contains(calc, r"evaluate_nw_force_", "item 5: applied bias is direct NW evaluation")
    audit.contains(calc, r"fk_nlist_", "item 5: direct evaluation may use the frozen neighbor list")
    audit.excludes(cpp, r"colvar_grid|poisson|projected_gradient|conservative_projection", "item 5: no runtime grid/Poisson projection machinery")
    split_at = update.find("bool const eligible = can_accumulate_data();")
    main_path = update[split_at:] if split_at >= 0 else ""
    replay_path = update[:split_at] if split_at >= 0 else update
    audit.ordered(
        main_path,
        [
            ("complete pending sample", r"deposit_aligned_sample_"),
            ("refresh frozen field", r"freeze_applied_field_"),
            ("calculate force", r"calc_forces"),
            ("collect/schedule current sample", r"collect_force_sample_"),
        ],
        "item 5: pending completion -> refresh -> force -> current sample (PLUMED order)",
    )
    audit.ordered(
        main_path,
        [
            ("read already-processed flag", r"step_already_processed\s*=\s*\(\s*fk_last_snap_step_\s*==\s*step\s*\)"),
            ("complete pending sample", r"deposit_aligned_sample_"),
            ("guarded refresh", r"!\s*step_already_processed\s*\)"),
        ],
        "item 5: refresh happens at most once per processed step (flag read before any seed)",
    )
    audit.excludes(replay_path, r"freeze_applied_field_",
                   "item 5: replay mode never refreshes the restored field")
    audit.contains(update, r"fk_pending_step_\s*==\s*step",
                   "item 5: a re-evaluated sampled step keeps or drops its tuple explicitly")

    # 6. Versioned restart carries the exact frozen online field, identities,
    # empty/non-empty snapshot distinction, and pending alignment state.
    audit.contains(cpp, r"fk_state_version[^;\n]{0,80}<<\s*4|fk_state_version\s+4", "item 6: text restart is version 4")
    audit.contains(cpp, r"fk_frozen_pool", "item 6: exact frozen pool is serialized")
    audit.contains(cpp, r"fk_config_fingerprint_", "item 6: immutable configuration fingerprint is serialized")
    audit.contains(cpp, r"has_snapshot|snapshot_present", "item 6: empty sigma snapshot is represented explicitly")
    audit.contains(cpp, r"fk_next_id_|fk_z_next_id_", "item 6: stable ID counters are serialized")
    audit.contains(cpp, r"fk_pending_applied_", "item 6: pending sampled-step applied force is serialized")
    audit.contains(cpp, r"fk_prev_applied_", "item 6: current applied-force state is serialized")
    audit.contains(cpp, r"464b434f4c563034|FKCOLV04", "item 6: binary restart has a v4 magic/version")
    audit.contains(fingerprint, r"cv_name_size.*cv_name", "item 6: fingerprint identifies each bound colvar")
    audit.contains(fingerprint, r"step_zero_data", "item 6: fingerprint covers stepZeroData semantics")
    audit.contains(
        rebuild_after_read,
        r"kernels_\.empty\s*\(\s*\).*sigma_merge_\.empty|sigma snapshot exists without",
        "item 6: snapshots cannot exist without their pools",
    )
    audit.contains(
        rebuild_after_read,
        r"fk_pending_eligible_\s*!=\s*fk_pending_valid_",
        "item 6: pending validity flags must agree",
    )
    audit.contains(
        rebuild_after_read,
        r"fk_pending_applied_.*fk_prev_applied_|fk_prev_applied_.*fk_pending_applied_",
        "item 6: pending force belongs to the sampled applied-force state",
    )
    audit.contains(
        cpp,
        r"not a version 4 FK state.*not a version 4 FK state",
        "item 6: text and binary states before version 4 are refused",
    )

    # 7. Cache invalidation, true frozen bandwidth coverage, and finite-value
    # checks protect the optimized path without changing estimator semantics.
    audit.contains(cpp, r"std::isfinite", "item 7: finite-value validation is present")
    audit.contains(cpp, r"fk_mnlist_valid_\s*=\s*false", "item 7: lambda merge cache is invalidated")
    audit.contains(cpp, r"fk_z_mnlist_valid_\s*=\s*false", "item 7: estimator merge cache is invalidated")
    audit.contains(rebuild_cells, r"frozen_\s*\[|fk_kernel|K\.sigma|\.sigma\s*\[", "item 7: frozen cells account for actual frozen kernel sigmas")
    audit.contains(cpp, r"numeric_limits\s*<\s*size_t\s*>|max\s*\(\s*\)\s*/", "item 7: allocation/product overflow is guarded")
    audit.contains(
        collect_stencil,
        r"stencil\s*\*\s*4U?\s*>=\s*frozen_\.size\s*\(\s*\)",
        "item 7: HD stencil has a full-scan crossover",
    )
    audit.contains(
        collect_stencil,
        r"std::sort\s*\(",
        "item 7: sparse cell occupants use canonical kernel order",
    )
    audit.excludes(
        read_pool,
        r"\.reserve\s*\(\s*M\s*\)",
        "item 7: untrusted text pool size is not eagerly reserved",
    )
    audit.contains(
        read_pool,
        r"if\s*\(\s*!\s*\(\s*is\s*>>\s*K\.",
        "item 7: text restart kernel records fail on truncated input",
    )
    audit.contains(
        rebuild_frozen_nlist,
        r"reach_real[^;]+std::ceil.*fk_finite\s*\(\s*reach_real\s*\).*numeric_limits\s*<\s*int\s*>.*static_cast\s*<\s*int\s*>\s*\(\s*reach_real\s*\)",
        "item 7: extreme nlist reach falls back before integer conversion",
    )
    audit.excludes(
        cpp,
        r"fk_czar_out_freq_\s*%\s*static_cast\s*<\s*int\s*>\s*\(\s*output_freq",
        "item 7: large outputFreq cannot become a zero modulo divisor",
    )

    # 8. History is framed and self-describing, including per-axis estimator and
    # unit metadata; empty snapshots are written to prevent stale output.
    audit.excludes(output, r"z_kernels_\.empty", "item 8: empty current snapshot is still written")
    audit.contains(output, r"fk_history_last_step_", "item 8: history suppresses duplicate same-step frames")
    audit.contains(write_history, r"snapshot_begin", "item 8: history begins an explicit frame")
    audit.contains(write_history, r"snapshot_end", "item 8: history ends an explicit frame")
    for key in ("format", "snapshot_mode", "energy_unit", "cv_unit", "axis_estimator", "period"):
        audit.contains(write_history, rf"\"{key}", f"item 8: writes {key} metadata")
    audit.excludes(
        native_unit,
        r"orientationAngle[^;]+tilt|tilt[^;]+spinAngle",
        "item 8: dimensionless tilt is not labeled as an angle",
    )
    audit.contains(
        native_unit,
        r"all_dimensionless[^;]+alchLambda[^;]+tilt",
        "item 8: tilt metadata is dimensionless",
    )

    # Output policy as in eABF: CZAR defaults to on only with a geometric
    # extended axis, and an explicit setting wins.  An output event advances its
    # index once, even when it writes two files.
    audit.contains(
        header,
        r"\bfk_czar_\s*=\s*false",
        "output parity: constructor keeps CZAR unresolved/off",
    )
    audit.contains(
        init,
        r"fk_czar_given\s*=\s*get_keyval\s*\([^;]+CZARestimator",
        "output parity: remembers an explicit CZAR setting",
    )
    audit.ordered(
        init,
        [
            ("classify a geometric extended axis", r"fk_extended_mode_\s*=\s*true"),
            ("resolve the implicit default", r"if\s*\(\s*!fk_czar_given\s*\)\s*fk_czar_\s*=\s*fk_extended_mode_"),
            ("validate history against resolved setting", r"historyFreq requires CZARestimator on"),
        ],
        "output parity: resolves conditional CZAR default before history validation",
    )
    # The index is advanced in update(), so the state and the output files of a step
    # carry the same index; the writers only read it.
    audit.contains(
        update,
        r"\+\+fk_czar_writes_",
        "output parity: logical event increments the write index (in update)",
    )
    audit.excludes(
        output,
        r"\+\+fk_czar_writes_",
        "output parity: writing the output files does not advance the write index again",
    )
    audit.excludes(
        write_history,
        r"\+\+fk_czar_writes_",
        "output parity: each physical file reuses the event index",
    )

    # The floor of the exploration-force density Z0 is relative to the sampled
    # density, not an absolute value in coordinate units.
    audit.excludes(
        refresh_z0,
        r"Z_here\s*>\s*1e-10|z\s*>\s*1e-10|med\s*<\s*1e-10",
        "item 5: Z0 does not discard valid sub-1e-10 densities",
    )
    audit.contains(
        refresh_z0,
        r"zc_max\s*\*\s*1\.0e-18.*1\.0e-300",
        "item 5: Z0 floor is relative to sampled peak density",
    )
    audit.excludes(
        cpp,
        r"piecewise-constant\s+conservative\s+bias",
        "item 5: frozen direct NW field is not mislabeled curl-free",
    )
    audit.excludes(update, r"step\s*==\s*0", "item 2: step-zero sampling follows Colvars eligibility")
    audit.contains(update, r"can_accumulate_data", "item 2: sampling uses generic Colvars eligibility")

    for passed in audit.passes:
        print(f"PASS: {passed}")
    for error in audit.errors:
        print(f"FAIL: {error}", file=sys.stderr)
    print(f"{len(audit.passes)} passed, {len(audit.errors)} failed")
    return 1 if audit.errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
