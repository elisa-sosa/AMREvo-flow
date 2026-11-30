"""Execute the R reporting tests and Newick renderer when R is available."""
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("Rscript"), "Rscript is required for reporting integration tests")
class RReportingTests(unittest.TestCase):
    def test_cohort_pngs_and_counts(self):
        result = subprocess.run(
            ["Rscript", "--vanilla", str(ROOT / "tests/test_r_reporting.R"), str(ROOT)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("R_REPORTING_TESTS_OK", result.stdout)

    def test_tree_renderer(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            tree = root / "tree.nwk"
            tree.write_text("('SYNTHETIC A':0.01,(B:0.02,C:0.03):0.01);\n")
            output = root / "tree.png"
            result = subprocess.run([
                "Rscript", "--vanilla", str(ROOT / "bin/plot_tree.R"),
                "--project", str(ROOT), "--use-system-library", "--tree", str(tree),
                "--output", str(output), "--title", "Synthetic tree",
                "--session-output", str(root / "session.txt"),
            ], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertIn("ape", (root / "session.txt").read_text())
