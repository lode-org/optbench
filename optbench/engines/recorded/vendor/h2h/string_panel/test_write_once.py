"""Opening an existing frame log or result log for writing fails."""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
FRAME = HERE / "frame.sh"


class WriteOnceTests(unittest.TestCase):
    def test_existing_frame_log_is_not_opened(self):
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "cell.log"
            log.write_text("original\n")
            proc = subprocess.run(
                ["bash", str(FRAME), str(log), "true"],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertEqual(log.read_text(), "original\n")
            self.assertIn("refusing", proc.stderr)

    def test_existing_result_log_is_not_opened(self):
        import run_one

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "s0.json"
            path.write_text('{"kept": true}\n')
            with self.assertRaises(FileExistsError):
                run_one.write_result_once(path, '{"new": true}\n')
            self.assertEqual(path.read_text(), '{"kept": true}\n')

    def test_rescore_reads_the_overlay_and_never_writes_a_result_log(self):
        import rescore

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result = root / "s0.json"
            original = b'{"wall_s": 601.2439589150017}\n'
            result.write_bytes(original)
            overlay = root / "rescore-overlay.tsv"
            overlay.write_text(
                "cell\told_verdict\tnew_verdict\truling\n"
                "birkholz/14_hydro mlfsm 0\tunrecovered\ttimeout\t"
                "h2h/campaign.py:85@51ea6e51213dd0910f5933ca887bef8928a990ad\n"
            )
            got = rescore.verdict_for("birkholz/14_hydro mlfsm 0", overlay)
            self.assertEqual(got["new_verdict"], "timeout")
            self.assertEqual(result.read_bytes(), original)
            with self.assertRaises(rescore.ResultLogWrite):
                rescore.write_overlay(result, [])
            self.assertEqual(result.read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
