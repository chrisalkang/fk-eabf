#!/usr/bin/env python3

from __future__ import annotations

import pathlib
import unittest

from validate_czar_history import HistoryError, split_frames, validate_frame


FIXTURES = pathlib.Path(__file__).resolve().parent / "fixtures"


class HistoryValidatorTests(unittest.TestCase):
    def test_complete_multiframe_history(self) -> None:
        frames = split_frames(FIXTURES / "valid.czar.hist")
        self.assertEqual(len(frames), 2)
        for index, frame in enumerate(frames, 1):
            validate_frame(frame, index)

    def test_truncated_tail_is_rejected(self) -> None:
        with self.assertRaisesRegex(HistoryError, "missing snapshot_end"):
            split_frames(FIXTURES / "truncated.czar.hist")


if __name__ == "__main__":
    unittest.main(verbosity=2)
