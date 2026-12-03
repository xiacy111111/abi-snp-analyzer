"""Tests for ABIF parser: reading chromatogram binary format."""

import os
import sys
import unittest

# Make the parent package importable
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _app_loader import load_app


def _find_example_ab1():
    """Return the smallest real .ab1 shipped under ``examples/`` (recursive)."""
    example_dir = os.path.join(os.path.dirname(__file__), "..", "examples")
    candidates = []
    for root, _dirs, files in os.walk(example_dir):
        for name in files:
            if name.lower().endswith(".ab1"):
                candidates.append(os.path.join(root, name))
    if not candidates:
        return None
    return min(candidates, key=os.path.getsize)


class TestAbifParser(unittest.TestCase):
    """Verify ABIF binary parsing correctness."""

    def test_parse_example_ab1(self):
        """Parse a real .ab1 file and check the recovered call arrays."""
        ab1_path = _find_example_ab1()
        if ab1_path is None:
            self.skipTest("No .ab1 files under examples/")

        AbifParser = load_app().AbifParser
        parser = AbifParser()
        trace = parser.read_abi(ab1_path)

        self.assertIsNotNone(trace, "read_abi should return a Trace")
        self.assertGreater(len(trace.basecalls1), 0,
                           "Should have at least one base call")
        self.assertEqual(len(trace.basecalls1), len(trace.basecallpos))
        self.assertEqual(len(trace.basecalls1), len(trace.qual))
        self.assertEqual(sorted(trace.channel_order), sorted("ACGT"))
        for base in "ACGT":
            self.assertGreater(trace.traceACGT[base].size, 0)

    def test_invalid_files_are_rejected(self):
        """Empty and truncated files must be rejected gracefully (no Trace)."""
        import tempfile
        AbifParser = load_app().AbifParser
        parser = AbifParser()

        fd, tmp = tempfile.mkstemp(suffix=".ab1")
        os.close(fd)
        try:
            self.assertIsNone(parser.read_abi(tmp),
                              "an empty file must not yield a Trace")
            self.assertEqual(parser.last_qc["status"], "rejected")
        finally:
            os.remove(tmp)

        fd, tmp = tempfile.mkstemp(suffix=".ab1")
        os.write(fd, b"ABIF" + bytes(range(1, 5)))
        os.close(fd)
        try:
            self.assertIsNone(parser.read_abi(tmp),
                              "a truncated file must not yield a Trace")
            self.assertEqual(parser.last_qc["status"], "rejected")
        finally:
            os.remove(tmp)


if __name__ == "__main__":
    unittest.main()
