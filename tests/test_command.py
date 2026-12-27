import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from mirror_rrna.download import DOWNLOADS


ROOT = Path(__file__).resolve().parents[1]


class CommandTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def run_program(self, *arguments, program=(sys.executable, str(ROOT / "MIrROR")), **variables):
        return subprocess.run([*program, *arguments], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, cwd=str(self.directory), env={**os.environ, **variables})

    def test_help_lists_each_database_on_a_line(self):
        for arguments in ((), ("-h",)):  # without arguments, too
            completed = self.run_program(*arguments, COLUMNS="120")
            for name in DOWNLOADS:
                self.assertRegex(completed.stdout, rf"\n {{24}}{name} +release 0\d.* \(\d\.\d GB\)\n")
            self.assertLessEqual(max(map(len, completed.stdout.splitlines())), 120)

    def test_missing_or_contradictory_options(self):
        for arguments, message in ((("reads.fastq",), "the following arguments are required: -d/--db_dir"),
                                   (("--test", "-d", "DBDIR"), "--test has its own reads, database and thresholds"),
                                   (("--test", "reads.fastq"), "--test has its own reads, database and thresholds"),
                                   (("--test", "-m", "3000"), "--test has its own reads, database and thresholds")):
            completed = self.run_program(*arguments)
            self.assertEqual(completed.returncode, 2)
            self.assertIn(message, completed.stderr)

    @unittest.skipUnless(shutil.which("minimap2"), "needs minimap2")
    def test_example(self):
        folders = os.pathsep.join([str(ROOT), os.path.dirname(sys.executable), os.environ["PATH"]])
        completed = self.run_program("--test", program=("MIrROR",), PATH=folders)
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        self.assertRegex(completed.stdout, r"\nCommand +: MIrROR --test\n")  # and not the path of the program
        report = self.directory / "MIrROR_test" / "MIrROR_report.html"
        self.assertTrue(completed.stdout.endswith(f"web browser:\n{report.resolve()}\n"))
        self.assertIn('"title":"MIrROR example"', report.read_text(encoding="utf-8"))

    def test_example_without_minimap2(self):
        completed = self.run_program("--test", PATH=str(self.directory))
        self.assertEqual(completed.returncode, 1)
        self.assertIn("'minimap2' not found in $PATH. Install with", completed.stdout)


if __name__ == "__main__":
    unittest.main()
