import csv
import gzip
import json
import os
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from collections import Counter
from pathlib import Path

from mirror_rrna.read_statistics import (ASSIGNED, FAILED_B, FAILED_BOTH, FAILED_M, QC_FAILED, QC_PASS_UNASSIGNED,
                                 SUSPECTED_CHIMERIC, ReadStatistics, add_species, judge_read, scan_input)
from mirror_rrna.report import length_histograms


ROOT = Path(__file__).resolve().parents[1]
A, B, UNKNOWN = b"GCA_000000001.1", b"GCA_000000002.1", b"GCA_000000009.1"
RANKS = ("Bacteria", "Phylum", "Class", "Order", "Family", "Genus")
TAXA = {A: (*RANKS, "Species_a"), B: (*RANKS, "Species_b")}


def read(*alignments):
    return [(b"read", *alignment) for alignment in alignments]


class JudgeReadTests(unittest.TestCase):
    def check(self, alignments, *expected):
        self.assertEqual(judge_read(read(*alignments), TAXA, 2500, 3500), expected)

    def test_assigned_reads_are_counted_once(self):
        whole = (0, 4000, A, 3900, 4100)
        self.check([whole], ASSIGNED, TAXA[A])
        self.check([whole, (4100, 8100, A, 3800, 4050)], ASSIGNED, TAXA[A])      # same species twice
        self.check([(0, 4000, B, 3800, 4200), whole], ASSIGNED, TAXA[A])         # same part of the read
        self.check([whole, (4000, 4300, B, 280, 310)], ASSIGNED, TAXA[A])        # second piece too short

    def test_pieces_from_different_species_are_suspected_chimeras(self):
        self.check([(0, 2200, A, 2150, 2250), (2200, 4200, B, 1950, 2050)], SUSPECTED_CHIMERIC, None)
        self.check([(0, 3800, A, 3700, 3850), (3800, 4500, B, 650, 710)], SUSPECTED_CHIMERIC, None)
        self.check([(0, 2000, A, 1900, 2050), (2000, 4000, UNKNOWN, 1900, 2050)], QC_FAILED, FAILED_BOTH)

    def test_qc_failure_reason_and_missing_taxonomy(self):
        self.check([(0, 3500, A, 2400, 3600)], QC_FAILED, FAILED_M)
        self.check([(0, 3300, A, 2600, 3400)], QC_FAILED, FAILED_B)
        self.check([(0, 2000, A, 1900, 2050)], QC_FAILED, FAILED_BOTH)
        self.check([(0, 4000, UNKNOWN, 3900, 4100)], QC_PASS_UNASSIGNED, None)


class ReportTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name) / "my [data]"  # names with spaces and brackets have to work, too
        self.directory.mkdir()

    def test_input_reads_are_counted_and_saved_by_outcome(self):
        reads, saved = self.directory / "sample.fastq.gz", self.directory / "Reads" / "saved"
        wrapped = b"@one description\r\nAC\r\nGT\r\n+\r\n@@\r\n++\r\n"
        with gzip.open(reads, "wb") as handle:
            handle.write(wrapped + b"@two\nACG\n+\nIII\n@two\nAC\n+\nII\n@three\nA\n+\nI")
        results = {b"one": (SUSPECTED_CHIMERIC, None), b"two": (ASSIGNED, TAXA[A])}
        lengths, assigned_lengths = scan_input([reads], "FASTQ", results, {"unmapped": saved})
        self.assertEqual((lengths, assigned_lengths), (Counter({4: 1, 3: 1, 2: 1, 1: 1}), Counter({3: 1, 2: 1})))
        self.assertEqual(saved.read_bytes(), b"@three\nA\n+\nI\n")
        scan_input([reads], "FASTQ", results, {SUSPECTED_CHIMERIC: saved})
        self.assertEqual(saved.read_bytes(), wrapped)
        scan_input([reads], "FASTQ", results, {ASSIGNED: saved})
        self.assertEqual(saved.read_bytes(), b"@two species=Species_a\nACG\n+\nIII\n@two species=Species_a\nAC\n+\nII\n")

        reads = self.directory / "sample.fa"
        reads.write_bytes(b">one\nAC\nGT\n>two\nACG\n")
        nothing = self.directory / "none" / "saved"
        self.assertEqual(scan_input([reads], "FASTA", results, {"unmapped": nothing})[0], Counter({4: 1, 3: 1}))
        self.assertFalse(nothing.parent.exists())

        both = self.directory / "both"  # the reads of several files are counted and saved together
        self.assertEqual(scan_input([reads, reads], "FASTA", results, {"unmapped": both})[0], Counter({4: 2, 3: 2}))
        self.assertFalse(both.exists())
        reads = self.directory / "truncated.fq"
        reads.write_bytes(b"@incomplete\nACGT\n+\n!!!\n")
        with self.assertRaisesRegex(ValueError, "^truncated.fq: Incomplete FASTQ quality"):
            scan_input([reads], "FASTQ", {}, {})

    def test_species_is_added_to_the_header(self):
        self.assertEqual(add_species([b"@id text\r\n", b"AC\r\n", b"+id text\r\n", b"+I\r\n"], "Species_a"),
                         [b"@id text species=Species_a\r\n", b"AC\r\n", b"+\r\n", b"+I\r\n"])
        self.assertEqual(add_species([b">id\n", b"AC\n"], "Species_a"), [b">id species=Species_a\n", b"AC\n"])

    def test_group_totals_are_sums_of_samples(self):
        first = ReadStatistics(Counter({ASSIGNED: 2, QC_FAILED: 1, FAILED_B: 1}), Counter({10: 1, 40: 3}))
        second = ReadStatistics(Counter({SUSPECTED_CHIMERIC: 1}), Counter({20: 1, 30: 1}))
        self.assertEqual((first.count("unmapped"), second.count("unmapped")), (1, 1))
        both = first + second
        self.assertEqual((both.total, both.count("unmapped"), both.count("mapped")), (6, 2, 4))
        self.assertEqual((both.row()[1:3], both.percent(ASSIGNED)), ([10, "35"], "33.33"))
        self.assertEqual((first + ReadStatistics(Counter({ASSIGNED: 1}))).row()[:5], ["NA"] * 5)
        self.assertEqual(ReadStatistics(Counter(), Counter()).row()[:5], [0, "NA", "NA", 0, "NA"])

    def test_read_length_plots_fit_the_reads(self):
        reads, assigned = Counter({3520: 100, 4100: 800, 4999: 100}), Counter({4100: 700})
        plots = length_histograms([(reads, assigned, 0), None])
        self.assertEqual((plots["start"], plots["binSize"], plots["hasLonger"]), (3500, 25, False))
        sample, unknown = plots["samples"]
        self.assertEqual({i: n for i, n in enumerate(sample["all"]) if n}, {0: 100, 24: 800, 59: 100})
        self.assertEqual((len(sample["all"]), sum(sample["assigned"]), sample["assigned"][24], unknown), (60, 700, 700, None))

        plots = length_histograms([(reads, assigned, 0), (Counter({50: 1, 60000: 2}), Counter(), 1)])
        self.assertEqual((plots["start"], plots["binSize"], plots["hasLonger"]), (0, 100, True))
        self.assertEqual([len(sample["all"]) for sample in plots["samples"]], [51, 51])
        self.assertEqual({i: n for i, n in enumerate(plots["samples"][1]["all"]) if n}, {0: 1, 50: 2})
        self.assertIsNone(length_histograms([None, (Counter(), Counter(), 0)]))

    def read_report(self, output):
        page = (output / "MIrROR_report.html").read_text(encoding="utf-8")
        self.assertEqual(page.count("</script>"), 2)
        data = json.loads(page.split('id="data">')[1].split("</script>")[0])
        for _, paths in data["files"]:
            for path in paths:
                self.assertTrue((output / path).is_file(), path)
        return data

    @staticmethod
    def row(query, start, end, target, matches, block):
        return (f"{query}\t8000\t{start}\t{end}\t+\t{target.decode()}|contig|operon_1\t4200\t0\t4200\t"
                f"{matches}\t{block}\t60\n")

    def write_database(self, release="r02", table=None):
        database = self.directory / "database"
        database.mkdir()
        (database / f"MIrROR_{release}.mmi").touch()
        (database / f"MIrROR_{release}.tsv").write_text(table or (
            "Accession\tOperon\tDomain\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n"
            + "".join("\t".join((accession.decode(), "2", *lineage)) + "\n" for accession, lineage in TAXA.items())))

    def run_mirror(self, *arguments, **options):
        if not (self.directory / "database").exists():
            self.write_database()
        output = self.directory / "results"
        completed = subprocess.run(
            [sys.executable, str(ROOT / "MIrROR.py"), "-d", str(self.directory / "database"), "-o", f"{output}/",
             *map(str, arguments)], check=True, capture_output=True, text=True, **options)
        self.assertIn(completed.stdout.split("\nMIrROR analysis log file")[0].strip(), (output / "results.log").read_text())
        return output, completed.stdout

    def test_paf_run_with_groups(self):
        row = self.row
        whole = (0, 4000, A, 3900, 4100)
        (self.directory / "one.paf").write_text(
            row("assigned", *whole) + row("assigned", 4000, 8000, A, 3900, 4100)
            + row("chimeric", 0, 3800, A, 3700, 3850) + row("chimeric", 3800, 4500, B, 650, 710)
            + row("failed", 0, 2000, A, 1900, 2050) + "bad row\n"
            + "unmapped\t8000\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n" + row("assigned", *whole))
        (self.directory / "two.paf").write_text(row("assigned", *whole))
        lists = self.directory / "lists"
        lists.mkdir()
        (lists / "samples.txt").write_text('Sample\tStatus\n\n../one.paf\t<"A">\n../two.paf\t<"A">\n')
        output, log = self.run_mirror("-n", "--save-reads", "unmapped", lists / "samples.txt")
        for message in ("skipped 1 malformed PAF rows", "1 read IDs were seen again",
                        "PAF input has no sequences", "-n/--Normalization is deprecated and was ignored"):
            self.assertIn(message, log)
        with (output / "read_statistics.tsv").open(newline="") as handle:
            one, two = csv.DictReader(handle, delimiter="\t")
        self.assertEqual((one["sample"], one["total_reads"], one["unmapped_reads"], one["assigned_pct"]),
                         ("../one.paf", "NA", "NA", "NA"))
        self.assertEqual((one["mapped_reads"], one["suspected_chimeric_reads"], one["qc_failed_reads"],
                          one["qc_failed_both_reads"], one["assigned_reads"]), ("4", "1", "1", "1", "2"))
        with (output / "read_statistics_by_group.tsv").open(newline="") as handle:
            group, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual((group["group"], group["value"], group["samples"], group["assigned_reads"]),
                         ("Status", '<"A">', "2", "3"))
        self.assertTrue((output / "FeatureTable" / "OUTPUT_std.txt").read_text().endswith("s__Species_a\t2\t1\n"))
        report = self.read_report(output)
        self.assertEqual((report["title"], report["samples"], report["groups"], report["lengths"]),
                         ("MIrROR report", ["one", "two"], [["Status", ['<"A">'] * 2]], None))
        self.assertEqual([taxon[1:] for taxon in report["taxa"]], [[2, 1]])
        self.assertEqual(report["groupTable"][1][:3], ["Status", '<"A">', "2"])
        self.assertIn(["minimap2 version", "not used, because the input is PAF"], report["parameters"])
        self.assertTrue(report["warnings"][0].startswith("-n/--Normalization is deprecated"))

    def test_fastq_run_reports_short_reads_and_saves_reads(self):
        lengths = {"assigned": 4000, "chimeric": 4500, "short": 50, "failed": 2000, "unmapped": 3000}
        records = {name: f"@{name}\n{'A' * n}\n+\n{'I' * n}\n" for name, n in lengths.items()}
        reads = self.directory / "sample.fastq"
        reads.write_text("".join(records.values()))
        (self.directory / "expected.paf").write_text(
            self.row("assigned", 0, 4000, A, 3900, 4100) + self.row("failed", 0, 2000, A, 1900, 2050)
            + self.row("chimeric", 0, 3800, A, 3700, 3850) + self.row("chimeric", 3800, 4500, B, 650, 710))
        minimap2 = self.directory / "minimap2"  # stands in for minimap2: writes the alignments above
        minimap2.write_text('#!/bin/sh\n[ "$1" = --version ] && echo 2.x-test && exit\n'
                            f'for output; do :; done\ncp "{self.directory}/expected.paf" "$output"\n')
        minimap2.chmod(0o755)
        title = '</script> "A" & <b>'
        output, log = self.run_mirror("--save-reads", "unmapped,qc_failed,assigned", "--report-title", title, reads,
                                      env={**os.environ, "PATH": f"{self.directory}:{os.environ['PATH']}"})
        self.assertIn("5 input reads, 2 (40.00%) unmapped, 1 (20.00%) suspected chimeric, 1 (20.00%) QC failed, "
                      "1 (20.00%) taxonomically assigned", log)
        self.assertIn("2 input reads (40.00%) are shorter than 3,000 bp (shortest: 50 bp)", log)
        self.assertEqual(log.count("Consider removing reads shorter than 3,000 bp"), 1)
        self.assertRegex(log, r"1 / 1 Mapping sample\.fastq\.\.\.\n.* sample\.fastq: mapped in 0:00:\d\d\n")
        self.assertEqual(log.count("species=Species_a$"), 1)
        self.assertEqual({path.name: path.read_text() for path in (output / "Reads").iterdir()}, {
            "sample_unmapped.fastq": records["short"] + records["unmapped"],
            "sample_qc_failed.fastq": records["failed"],
            "sample_suspected_chimeric.fastq": records["chimeric"],
            "sample_assigned.fastq": records["assigned"].replace("@assigned", "@assigned species=Species_a"),
        })
        report = self.read_report(output)
        self.assertEqual((report["title"], report["samples"], report["groupTable"]), (title, ["sample"], []))
        self.assertEqual(report["command"][1:3] + report["command"][-3:],
                         ["-d", shlex.quote(f"{self.directory}/database"), "--report-title", f"'{title}'", shlex.quote(str(reads))])
        lengths, = report["lengths"]["samples"]
        self.assertEqual((sum(lengths["all"]), sum(lengths["assigned"]), lengths["assigned"][40], lengths["short"]),
                         (5, 1, 1, 2))
        self.assertIn(["minimap2 version", "2.x-test"], report["parameters"])
        warning, = report["warnings"]
        self.assertTrue(warning.startswith("2 of 5 input reads (40.00%) are shorter than 3,000 bp"))

    def fake_minimap2(self):
        """Return an environment whose minimap2 writes one good alignment for every read of its input files."""
        minimap2 = self.directory / "minimap2"
        minimap2.write_text(f"""#!{sys.executable}
import gzip, sys
if sys.argv[1] == "--version":
    sys.exit("2.x-test")
if sys.argv[-1] == "/dev/null":
    sys.exit("[ERROR] unknown preset 'map-xyz'" if "map-xyz" in sys.argv else 0)
*files, _, output = sys.argv[[i for i, x in enumerate(sys.argv) if x.endswith(".mmi")][0] + 1:]
with open(output, "w") as paf:
    for name in files:
        with (gzip.open if name.endswith(".gz") else open)(name, "rt") as reads:
            for line in list(reads)[::4]:
                paf.write({self.row("NAME", 0, 4000, A, 3900, 4100)!r}.replace("NAME", line[1:].strip()))
""")
        minimap2.chmod(0o755)
        return {**os.environ, "PATH": f"{self.directory}:{os.environ['PATH']}"}

    def write_reads(self, path, *names):
        path.parent.mkdir(parents=True, exist_ok=True)
        with (gzip.open if path.suffix == ".gz" else open)(path, "wt") as handle:
            handle.write("".join(f"@{name}\n{'A' * 4000}\n+\n{'I' * 4000}\n" for name in names))

    def test_a_folder_is_one_sample(self):
        run = self.directory / "fastq_pass"
        self.write_reads(run / "barcode01" / "part_0.fastq.gz", "a", "b")
        self.write_reads(run / "barcode01" / "part_1.fastq", "c")
        self.write_reads(run / "barcode02" / "part_0.fastq.gz", "d")
        (run / "barcode01" / "report.txt").write_text("not reads")
        (run / "samples.txt").write_text("Sample\tStatus\nbarcode01/\tsick\nbarcode02\thealthy\n")
        output, log = self.run_mirror("--save-reads", "assigned", run / "samples.txt", env=self.fake_minimap2())
        self.assertIn(f"[FASTQ] {run}/barcode01 (2 files)", log)
        self.assertEqual((output / "FeatureTable" / "OUTPUT_std.txt").read_text().splitlines()[0::2],
                         ["#Name\tbarcode01\tbarcode02", "d__Bacteria;p__Phylum;c__Class;o__Order;f__Family;g__Genus;s__Species_a\t3\t1"])
        self.assertEqual((output / "Reads" / "barcode01_assigned.fastq").read_text().count("species=Species_a\n"), 3)
        self.assertEqual(self.read_report(output)["groups"], [["Status", ["sick", "healthy"]]])

    def test_index_can_be_named_after_its_region(self):
        self.write_database()
        index = self.directory / "database" / "MIrROR_r02.mmi"
        index.rename(index.with_name("MIrROR_r02_27F-2241R.mmi"))
        reads, minimap2 = self.directory / "sample.fastq", self.fake_minimap2()
        self.write_reads(reads, "a")
        output, _ = self.run_mirror(reads, env=minimap2)
        self.assertIn(["MIrROR database", "release 02 (built Jan 01 2025), MIrROR_r02_27F-2241R.mmi"],
                      self.read_report(output)["parameters"])
        shutil.rmtree(output)
        index.touch()
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_mirror(reads, env=minimap2)
        self.assertIn("There are several indexes of r02. Use a separate directory for each of them", raised.exception.stdout)

    def test_a_folder_of_folders_gives_a_hint(self):
        self.write_reads(self.directory / "fastq_pass" / "barcode01" / "part_0.fastq", "a")
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_mirror(self.directory / "fastq_pass")
        self.assertIn(f"To use each of its subfolders as a sample, give {self.directory}/fastq_pass/*", raised.exception.stdout)

    def test_a_sample_list_without_column_names_keeps_its_first_sample(self):
        for name in ("one.paf", "two.paf"):
            (self.directory / name).write_text(self.row("read", 0, 4000, A, 3900, 4100))
        (self.directory / "samples.txt").write_text("one.paf\tsick\ntwo.paf\thealthy\n")
        output, _ = self.run_mirror(self.directory / "samples.txt")
        report = self.read_report(output)
        self.assertEqual((report["samples"], report["groups"]), (["one", "two"], [["Group1", ["sick", "healthy"]]]))
        self.assertIn("Its groups are called Group1", report["warnings"][0])

    def test_input_that_cannot_be_used_is_reported(self):
        bam, empty = self.directory / "reads.bam", self.directory / "empty.txt"
        bam.write_bytes(b"\x1f\x8b\x08\x04")
        empty.write_text("Sample\tStatus\n")
        for path, message in ((bam, f"Not a FASTA, FASTQ or PAF file : {bam}"), (empty, f"No samples found in: {empty}"),
                              (self.directory / "no.txt", f"File Not Exist : {self.directory}/no.txt")):
            with self.assertRaises(subprocess.CalledProcessError) as raised:
                self.run_mirror(path)
            self.assertIn(message, raised.exception.stdout)

    def test_mistakes_are_found_before_the_result_folder_is_created(self):
        reads, minimap2 = self.directory / "sample.fastq", self.fake_minimap2()
        self.write_reads(reads, "a")
        nothing = {**os.environ, "PATH": str(self.directory / "nothing")}
        for arguments, environment, *messages in (
                ([self.directory / "smaple.fastq"], nothing, f"File Not Exist : {self.directory}/smaple.fastq",
                 "'minimap2' not found in $PATH"),
                ([reads, reads], minimap2, f"Sample file duplicated in input: {reads.name}"),
                (["-x", "map-xyz", reads], minimap2, "does not accept the options: [ERROR] unknown preset 'map-xyz'"),
                (["-K", reads], {**minimap2, "PATH": str(self.directory)}, "-K needs KronaTools")):
            with self.assertRaises(subprocess.CalledProcessError) as raised:
                self.run_mirror(*arguments, env=environment)
            for message in (*messages, "The analysis was not started"):
                self.assertIn(message, raised.exception.stdout)
            self.assertFalse((self.directory / "results").exists())
        self.run_mirror(reads, env=minimap2)
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_mirror(reads, env=minimap2)
        self.assertIn("Choose another one with -o", raised.exception.stdout)

    def test_the_reason_of_minimap2_is_shown(self):
        reads, minimap2 = self.directory / "sample.fastq", self.fake_minimap2()
        self.write_reads(reads, "a")
        program = self.directory / "minimap2"
        text = program.read_text()
        for failure, reason in (
                ("sys.exit('[M::main] loaded the index\\n[ERROR] failed to write the results\\n[M::main] CMD: minimap2')",
                 "[ERROR] failed to write the results"),
                ("import os; os.kill(os.getpid(), 9)", "it was stopped by signal 9, probably because the computer ran out of memory"),
                ("sys.exit(3)", "exit code 3")):
            program.write_text(text.replace("*files, _, output", failure + "\n*files, _, output"))
            with self.assertRaises(subprocess.CalledProcessError) as raised:
                self.run_mirror(reads, env=minimap2)
            log = self.directory / "results" / "ReadMapping" / "sample.fastq_minimap.paf.log"
            self.assertIn(f"Minimap2 failed for sample sample.fastq: {reason}. Its log: {log}", raised.exception.stdout)
            self.assertTrue(log.is_file())
            shutil.rmtree(self.directory / "results")

    def test_a_stopped_run_is_explained(self):
        self.write_database()
        reads, output, minimap2 = self.directory / "sample.fastq", self.directory / "results", self.fake_minimap2()
        self.write_reads(reads, "a")
        program, running = self.directory / "minimap2", self.directory / "running"
        program.write_text(program.read_text().replace("*files, _, output", (
            f"import time; time.sleep(0.3); open({str(running)!r}, 'w').close(); time.sleep(60)\n*files, _, output")))
        process = subprocess.Popen(
            [sys.executable, str(ROOT / "MIrROR.py"), "-d", str(self.directory / "database"), "-o", str(output), str(reads)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, env=minimap2,
            preexec_fn=lambda: signal.signal(signal.SIGINT, signal.SIG_DFL))  # background jobs may ignore Ctrl+C
        self.addCleanup(process.kill)
        log, end = output / "results.log", time.time() + 30
        while not running.exists():
            self.assertLess(time.time(), end)
            time.sleep(0.05)
        self.assertIn("Mapping sample.fastq...", log.read_text())  # the log file is written line by line
        process.send_signal(signal.SIGINT)  # Ctrl+C
        screen, _ = process.communicate(timeout=30)
        message = f"Stopped. Delete the incomplete results before you run MIrROR again: {output}"
        self.assertEqual(process.returncode, 1)
        self.assertNotIn("Traceback", screen)
        for text in (screen, log.read_text()):
            self.assertIn(message, text)

    def test_sample_lists_of_excel(self):
        for name in ("one.paf", "my two.paf"):
            (self.directory / name).write_text(self.row("read", 0, 4000, A, 3900, 4100))
        rows = "Sample\tStatus\tSmoke\t\r\none.paf\t대조군\t\t\r\n\t\t\t\r\nmy two.paf\t환자, A\tnon smoker\t\r\n"
        comma = rows.replace("환자, A", '"환자, A"').replace("\t", ",")
        for name, data in (("text.txt", rows.encode("utf-8")), ("unicode.txt", rows.encode("utf-16")),
                           ("table.csv", comma.encode("utf-8-sig")),
                           ("europe.csv", rows.replace("\t", ";").encode("utf-8-sig"))):
            (self.directory / name).write_bytes(data)
            output, _ = self.run_mirror(self.directory / name)
            report = self.read_report(output)
            self.assertEqual((report["samples"], report["groups"]), (
                ["my two", "one"], [["Status", ["환자, A", "대조군"]], ["Smoke", ["non smoker", "None"]]]), name)
            self.assertEqual((output / "FeatureTable" / "OUTPUT_std.txt").read_text(encoding="utf-8").splitlines()[1:3],
                             ["Status\t환자, A\t대조군", "Smoke\tnon smoker\tNone"])
            shutil.rmtree(output)
        (self.directory / "mark.txt").write_bytes("one.paf\tsick\r\nmy two.paf\thealthy\r\n".encode("utf-8-sig"))
        output, _ = self.run_mirror(self.directory / "mark.txt")
        self.assertEqual(self.read_report(output)["groups"], [["Group1", ["healthy", "sick"]]])
        shutil.rmtree(output)
        for name, data, message in (("korean.txt", rows.encode("cp949"), 'In Excel, save it as "CSV UTF-8"'),
                                    ("table.xlsx", b"PK\x03\x04\x14\x00\x06\x00\xff", 'In Excel, save it as "CSV UTF-8"'),
                                    ("gap.txt", b"Sample\tStatus\none.paf\tsick\n\thealthy\n", "(row without a file name)")):
            (self.directory / name).write_bytes(data)
            with self.assertRaises(subprocess.CalledProcessError) as raised:
                self.run_mirror(self.directory / name)
            self.assertIn(message, raised.exception.stdout)

    def test_ranks_come_from_the_taxonomy_table(self):
        self.write_database("r03", "#2027-01-01\nAccession\tDomain\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n"
                            "GCA_000000003.12\tEukaryota\tFungi\tAscomycota\tSaccharomycetes\tSaccharomycetales\t\tCandida\tCandida albicans\n")
        (self.directory / "sample.paf").write_text(self.row("read", 0, 4000, b"GCA_000000003.12", 3900, 4100))
        output, log = self.run_mirror(self.directory / "sample.paf")
        self.assertIn("Database release 03 (built Jan 01 2027)", log)
        self.assertTrue((output / "FeatureTable" / "OUTPUT_std.txt").read_text().endswith(
            "\nd__Eukaryota;k__Fungi;p__Ascomycota;c__Saccharomycetes;o__Saccharomycetales;f__;g__Candida;s__Candida_albicans\t1\n"))
        self.assertEqual(self.read_report(output)["ranks"],
                         ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"])

    def test_a_table_without_column_names_is_rejected(self):
        self.write_database("r02", "<html>Page not found</html>\n")
        (self.directory / "sample.paf").write_text(self.row("read", 0, 4000, A, 3900, 4100))
        with self.assertRaises(subprocess.CalledProcessError) as raised:
            self.run_mirror(self.directory / "sample.paf")
        self.assertIn("No taxonomy found", raised.exception.stdout)

    def test_wrong_option_values_are_rejected(self):
        for option, value, message in (("--save-reads", "mapped", "choose from unmapped, qc_failed, assigned"),
                                       ("-t", "0", "must be a whole number, 1 or more"),
                                       ("-t", "-2", "must be a whole number, 1 or more"),
                                       ("-t", "all", "must be a whole number, 1 or more")):
            completed = subprocess.run([sys.executable, str(ROOT / "MIrROR.py"), "-d", "x", option, value, "a.fq"],
                                       capture_output=True, text=True)
            self.assertEqual(completed.returncode, 2)
            self.assertIn(message, completed.stderr)


if __name__ == "__main__":
    unittest.main()
