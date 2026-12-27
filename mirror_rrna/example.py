"""MIrROR --test: analyze a small example, to check the installation and to show what the results look like.

The folder example_data contains the first 50 reads of each sample in sample_data, and of release 02 only the
sequences that these reads map to.
"""
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from mirror_rrna.LibMIrROR import Main, WriteLog
from mirror_rrna.download import NO_MINIMAP2, DownloadError, build_index
from mirror_rrna.report import read_table

EXAMPLE = Path(__file__).with_name("example_data")
ASSIGNED_READS = 87  # in the three samples together
TOLERANCE = 5  # reads; other versions of minimap2 may align a few reads differently


def run_example(options, command):
    """Analyze the example and return whether the number of assigned reads is as expected."""
    if shutil.which("minimap2") is None:
        WriteLog("Error", NO_MINIMAP2)
        return False

    with TemporaryDirectory() as folder:
        try:
            shutil.copy(str(EXAMPLE / "MIrROR_r02.tsv"), folder)
            build_index(str(EXAMPLE / "MIrROR_r02_example.fa.gz"), os.path.join(folder, "MIrROR_r02_example.mmi"), lambda text: None)
        except (DownloadError, OSError) as error:
            WriteLog("Error", error)
            return False
        options.databasefolder = folder
        Main(options, [str(EXAMPLE / "samples.txt")], command)

    header, *rows = read_table(os.path.join(options.outputfolder, "read_statistics.tsv"))
    assigned = sum(int(row[header.index("assigned_reads")]) for row in rows)
    if abs(assigned - ASSIGNED_READS) > TOLERANCE:
        print(f"Test failed: {assigned} reads were assigned instead of {ASSIGNED_READS}. "
              "Please report it at https://github.com/seoldh/MIrROR/issues")
        return False
    print("Test passed: MIrROR and minimap2 work. To see what the results look like, open this file in a web browser:\n"
          + os.path.join(options.outputfolder, "MIrROR_report.html"))
    return True
