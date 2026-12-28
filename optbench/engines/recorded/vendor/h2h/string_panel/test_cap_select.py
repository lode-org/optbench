"""The search cap signals the Python cell, and the certificate sits outside it."""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cap_watch import is_cell_runner

ROOT = HERE.parent


class CapSelectTests(unittest.TestCase):
    def test_bash_frame_is_not_the_cell(self):
        self.assertFalse(is_cell_runner("/bin/bash"))
        self.assertFalse(is_cell_runner("timeout"))

    def test_python_runner_is_the_cell(self):
        self.assertTrue(is_cell_runner("/src/venv/bin/python"))
        self.assertTrue(is_cell_runner("python3"))

    def test_search_cap_excludes_the_certificate(self):
        text = (ROOT / "umaRuns/config/release_0_5_0.yaml").read_text()
        self.assertIn("cap_boundary:", text)
        self.assertIn("search_s: 600", text)
        self.assertIn("covers: method search", text)
        self.assertIn("certificate: timed separately", text)
        self.assertIn("same_for_every_method: true", text)
        self.assertEqual(text.count("case_timeout_s: 600"), 12)


if __name__ == "__main__":
    unittest.main()
