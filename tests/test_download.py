import contextlib
import hashlib
import io
import os
import subprocess
import sys
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest import mock

from lib import download


ROOT = Path(__file__).resolve().parents[1]
CONTENT = bytes(range(256)) * 4000
SIZE, PIECE = 1024000, 256000  # bytes of the file and of each of its four pieces


class FileServer(BaseHTTPRequestHandler):
    def do_GET(self):
        first, last = map(int, self.headers["Range"][len("bytes="):].split("-"))
        self.server.requests.append(self.path)
        if self.path == "/missing.mmi":
            self.send_error(404)
            return
        if self.path == "/login_page.mmi":
            self.send_response(200)
            self.end_headers()
            return
        self.send_response(206)
        self.send_header("Content-Length", str(last + 1 - first))
        self.end_headers()
        end = last + 1
        if self.server.drops.get(first):
            end = first + self.server.drops[first].pop(0)
        self.wfile.write(CONTENT[first:end])
        self.server.sent.append((first, end))

    def log_message(self, *_):
        pass


class DownloadTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name) / "DBDIR"

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), FileServer)
        self.server.requests, self.server.sent = [], []
        self.server.drops = {}  # first byte: numbers of bytes to send before the connection is closed
        thread = threading.Thread(target=self.server.serve_forever, args=(0.01,))
        thread.start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(thread.join)
        self.addCleanup(self.server.shutdown)

    def file(self, name, content=CONTENT):
        return (f"http://127.0.0.1:{self.server.server_port}/{name}", SIZE, hashlib.md5(content).hexdigest())

    def download(self, *files):
        """Run a download, and return the messages and the printed text."""
        messages, printed = [], io.StringIO()
        downloads = {"r99": ("MIrROR release 99", files, "Use it with: MIrROR.py -d {folder} INPUTFILE")}
        with mock.patch.multiple(download, DOWNLOADS=downloads, PIECE=PIECE, RETRY_WAIT=0), \
                contextlib.redirect_stdout(printed):
            download.download_database("r99", str(self.directory), messages.append)
        return messages, printed.getvalue()

    def names(self):
        return sorted(path.name for path in self.directory.iterdir())

    def test_files_are_downloaded_once_and_checked(self):
        files = self.file("db.tsv"), self.file("db.mmi")
        messages, printed = self.download(*files)
        self.assertEqual(self.names(), ["db.mmi", "db.tsv"])
        self.assertEqual((self.directory / "db.mmi").read_bytes(), CONTENT)
        self.assertEqual([message.split()[0] for message in messages], ["Downloading", "Checksum"] * 2)
        self.assertIn("db.mmi: 1 of 1 MB (100%), checking the file\n", printed)
        self.assertTrue(printed.endswith(f"MIrROR release 99\n\nUse it with: MIrROR.py -d {self.directory} INPUTFILE\n"))

        self.server.requests.clear()
        messages, printed = self.download(*files)
        self.assertEqual([message.split(":")[0] for message in messages], ["Already there, checksum OK"] * 2)
        self.assertIn("MIrROR release 99", printed)
        self.assertEqual(self.server.requests, [])

    def test_dropped_connections_are_continued(self):
        self.server.drops = {0: [100000], 100000: [0, 0], 2 * PIECE: [200000]}
        self.download(self.file("db.mmi"))
        self.assertEqual((self.names(), (self.directory / "db.mmi").read_bytes()), (["db.mmi"], CONTENT))
        self.assertEqual(sorted(self.server.sent), [
            (0, 100000), (100000, 100000), (100000, 100000), (100000, PIECE), (PIECE, 2 * PIECE),
            (2 * PIECE, 2 * PIECE + 200000), (2 * PIECE + 200000, 3 * PIECE), (3 * PIECE, SIZE)])

    def test_earlier_run_is_continued(self):
        self.directory.mkdir()
        (self.directory / "db.mmi.part").write_bytes(CONTENT[:PIECE + 1000])  # stopped while a piece was added
        (self.directory / f"db.mmi.part.{PIECE}").write_bytes(CONTENT[PIECE:2 * PIECE])
        (self.directory / f"db.mmi.part.{2 * PIECE}").write_bytes(CONTENT[2 * PIECE:][:1000])
        self.download(self.file("db.mmi"))
        self.assertEqual(sorted(self.server.sent), [(2 * PIECE + 1000, 3 * PIECE), (3 * PIECE, SIZE)])

        self.server.sent.clear()  # stopped before an added piece was removed
        (self.directory / "added.mmi.part").write_bytes(CONTENT[:3 * PIECE])
        (self.directory / f"added.mmi.part.{2 * PIECE}").write_bytes(CONTENT[2 * PIECE:3 * PIECE])
        self.download(self.file("added.mmi"))
        self.assertEqual(self.server.sent, [(3 * PIECE, SIZE)])

        self.server.sent.clear()  # stopped before the checksum was compared
        (self.directory / "complete.mmi.part").write_bytes(CONTENT)
        self.download(self.file("complete.mmi"))
        self.assertEqual(self.server.sent, [])
        self.assertEqual(self.names(), ["added.mmi", "complete.mmi", "db.mmi"])
        self.assertEqual({path.read_bytes() for path in self.directory.iterdir()}, {CONTENT})

    def test_other_files_are_never_changed(self):
        self.directory.mkdir()
        own_index = self.directory / "db.mmi"
        own_index.write_bytes(b"own index")
        with self.assertRaisesRegex(download.DownloadError, "db.mmi is a different file"):
            self.download(self.file("db.tsv"), self.file("db.mmi"))
        self.assertEqual((self.names(), own_index.read_bytes()), (["db.mmi"], b"own index"))
        self.assertEqual(self.server.requests, [])

    def check_problem(self, message, *files):
        with self.assertRaisesRegex(download.DownloadError, message):
            self.download(*files)

    def test_problems_are_explained(self):
        self.check_problem("404.*missing.mmi", self.file("missing.mmi"))
        self.assertLessEqual(len(self.server.requests), download.CONNECTIONS)  # not tried again
        self.check_problem("http://127.0.0.1:1/new.mmi: .*refused", ("http://127.0.0.1:1/new.mmi", 10, ""))

        self.check_problem("wrong.mmi: the checksum is wrong", self.file("wrong.mmi", b"other content"))
        self.assertFalse([name for name in self.names() if name.startswith("wrong")])

        self.server.drops = {0: [1000], 1000: [0] * download.MAX_FAILURES}
        self.check_problem("closed. Run the same command again to continue", self.file("db.mmi"))
        self.assertEqual((self.directory / "db.mmi.part.0").read_bytes(), CONTENT[:1000])

        self.check_problem("The server did not send a part of the file", self.file("login_page.mmi"))
        with mock.patch.object(download.shutil, "disk_usage", return_value=mock.Mock(free=1000)):
            self.check_problem("are free in", self.file("large.mmi"))

    def minimap2(self, script):
        """Put a stand-in for minimap2 into PATH, which is called as: minimap2 -d INDEX SEQUENCES."""
        tool = self.directory.parent / "minimap2"
        tool.write_text("#!/bin/sh\n" + script)
        tool.chmod(0o755)
        return mock.patch.dict(os.environ, PATH=f"{tool.parent}:{os.environ['PATH']}")

    def test_index_of_a_cut_version_is_built(self):
        files = self.file("MIrROR_r99.tsv"), self.file("MIrROR_r99_27F-2241R.fa.gz")
        with mock.patch.dict(os.environ, PATH=""):
            self.check_problem("'minimap2' not found", *files)
        with self.minimap2('cp "$3" "$2"\n'), \
                mock.patch.object(download.shutil, "disk_usage", return_value=mock.Mock(free=download.INDEX_SIZE)):
            self.check_problem("are free in", *files)
        self.assertEqual(self.server.requests, [])

        with self.minimap2('echo part > "$2"\necho "no memory" >&2\nexit 1\n'):
            self.check_problem(r"could not build the index \(exit code 1\). no memory", *files)
        self.assertEqual(self.names(), ["MIrROR_r99.tsv", "MIrROR_r99_27F-2241R.fa.gz"])
        with self.minimap2('cp "$3" "$2"\n'):
            messages, _ = self.download(*files)
        self.assertEqual(messages[2], "Building the index with minimap2 (about 1 minute, up to 5 GB of memory): "
                                      f"{self.directory}/MIrROR_r99_27F-2241R.mmi")
        self.assertEqual((self.directory / "MIrROR_r99_27F-2241R.mmi").read_bytes(), CONTENT)

        with mock.patch.dict(os.environ, PATH=""):
            messages, _ = self.download(*files)
            self.assertEqual(messages[2], f"Already there: {self.directory}/MIrROR_r99_27F-2241R.mmi")
            for other in ("MIrROR_r99.mmi", "MIrROR_r99_341F-2241R.fa.gz"):
                self.check_problem("another index of r99: .*_27F-2241R.mmi. Use a separate directory", self.file(other))
        self.assertEqual(self.names(), ["MIrROR_r99.tsv", "MIrROR_r99_27F-2241R.fa.gz", "MIrROR_r99_27F-2241R.mmi"])

    def run_mirror(self, *arguments):
        completed = subprocess.run(
            [sys.executable, str(ROOT / "MIrROR.py"), "-d", str(self.directory), "-o", str(self.directory.parent / "results"),
             *arguments], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertNotEqual(completed.returncode, 0)
        return completed.stdout

    def test_download_is_a_separate_step(self):
        self.assertIn("Run it without INPUTFILE first", self.run_mirror("--download-db", "r01", "reads.fastq"))
        self.assertIn("r02-27F-2241R", self.run_mirror("--download-db", "r02").split("choose from")[1])
        self.assertFalse(self.directory.exists())

    def test_missing_database_is_explained(self):
        reads = self.directory.parent / "reads.fasta"
        reads.write_text(">read\nACGT\n")
        hint = f"\n  MIrROR.py -d {self.directory} --download-db r02-27F-2241R\n"
        printed = self.run_mirror(str(reads))
        self.assertIn(f"Database folder not found: {self.directory}. To download release 02", printed)
        self.assertTrue(printed.endswith(hint))
        self.directory.mkdir()
        self.assertIn(hint, self.run_mirror(str(reads)))
        self.assertEqual(download.download_hint("my db", "r01"),
                         "To download it, run: MIrROR.py -d 'my db' --download-db r01")


if __name__ == "__main__":
    unittest.main()
