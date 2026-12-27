"""Download a release of the MIrROR database, check its files and describe it."""
import glob
import hashlib
import http.client
import os
import queue
import shlex
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request


GITHUB = "https://github.com/seoldh/MIrROR/releases/download/"

# Address, size in bytes and MD5 checksum of each file.
R01_TABLE = (GITHUB + "db-r01/MIrROR_DB_r01.tsv", 5127809, "05f81ff55fa33014a5462270595b0616")
R01_INDEX = (GITHUB + "db-r01/MIrROR_DB_r01.mmi", 846091773, "2f446038c4ddc542c1a586feebcc335d")
R02_TABLE = (GITHUB + "db-r02/MIrROR_r02.tsv", 32025981, "0c98ceed350f25813c4ca1c90981b9a0")
R02_FASTA = ("https://zenodo.org/records/17639192/files/MIrROR_r02.fa", 2380699639, "accad72063bb8952a6a83e7e7943fee1")

# Release 02 cut to primers: size and MD5 checksum of the sequences, numbers of sequences and species.
CUT_R02 = {
    "519F-2428R": (95880621, "3c53fa0ba740479c11c1df9b7eaad1a9", "227,285", "28,802"),
    "341F-2241R": (92632712, "c8378d3629bfb8e9bdb594b8f5e02bcc", "228,991", "28,979"),
    "27F-2241R": (107079876, "86e2592555fd47b35c79a8173a6103ba", "246,407", "29,005"),
}

R01 = """MIrROR release 01
  Sequences : 97,781 16S-ITS-23S rRNA operons
  Genomes   : 43,653 (bacteria)
  Species   : 9,485
  Taxonomy  : GTDB R89
  Citation  : Seol D et al. (2022), https://doi.org/10.1128/spectrum.02017-21"""
R02 = """MIrROR release 02
  Sequences : 476,579 16S-ITS-23S rRNA operons
  Genomes   : 249,907 (bacteria and archaea)
  Species   : 29,051
  Taxonomy  : GTDB R220
  Citation  : Lee J et al. (2026), https://doi.org/10.1038/s41597-026-06729-y"""
R02_CUT = """MIrROR release 02, cut to the primers {}
  Sequences : {} 16S-ITS-23S rRNA operons, without duplicates
  Species   : {} (bacteria and archaea)
  Taxonomy  : GTDB R220
  Citation  : Lee J et al. (2026), https://doi.org/10.1038/s41597-026-06729-y"""
USE_INDEX = "Use it with: MIrROR -d {folder} INPUTFILE"
CUT_FASTA = "Next, cut the sequences to your primers and build the index. The README describes how"
NO_MINIMAP2 = "'minimap2' not found in $PATH. Install with: mamba install -c conda-forge -c bioconda minimap2"

DOWNLOADS = {"r02-" + primers: (R02_CUT.format(primers, sequences, species),
                                (R02_TABLE, (f"{GITHUB}db-r02/MIrROR_r02_{primers}.fa.gz", size, md5)), USE_INDEX)
             for primers, (size, md5, sequences, species) in CUT_R02.items()}
DOWNLOADS["r02-fasta"] = (R02, (R02_TABLE, R02_FASTA), CUT_FASTA)
DOWNLOADS["r01"] = (R01, (R01_TABLE, R01_INDEX), USE_INDEX)

INDEX_SIZE = 2200000000  # bytes; enough for the index of each cut version
BLOCK = 1 << 16  # bytes
CONNECTIONS = 4  # a single connection to Zenodo can be slower than 0.3 MB/s
PIECE = 100000000  # bytes; each connection downloads one piece after the other
MAX_FAILURES = 6  # attempts in a row without any new data
RETRY_WAIT = 2  # seconds after the first failure, twice as long after each further one
TIMEOUT = 30  # seconds; some servers of Zenodo need 20 seconds to answer


class DownloadError(Exception):
    """The database could not be downloaded."""


class Progress:
    """Show how much of a file has arrived: one line that changes in a terminal, otherwise a line every 10%."""

    def __init__(self, name, size, done):
        self.name, self.size, self.first, self.shown = name, size, done, done
        self.start, self.in_terminal = time.time(), sys.stdout.isatty()

    def show(self, done):
        if not self.in_terminal and 10 * done // self.size == 10 * self.shown // self.size:
            return
        if done == self.size:
            state = "checking the file"
        elif done == self.shown:
            state = "waiting for the server"
        else:
            speed = (done - self.first) / max(time.time() - self.start, 0.001)
            minutes = (self.size - done) / speed / 60
            state = f"{speed / 1e6:.1f} MB/s, " + (f"{minutes:.0f} min left" if minutes < 90 else f"{minutes / 60:.1f} h left")
        self.shown = done
        text = f"{self.name}: {done / 1e6:,.0f} of {self.size / 1e6:,.0f} MB ({100 * done // self.size}%), {state}"
        print(f"\r{text:<75}" if self.in_terminal else text, end="" if self.in_terminal else "\n", flush=True)

    def close(self):
        if self.in_terminal:
            print()


def file_size(path):
    return os.path.getsize(path) if os.path.exists(path) else 0


def checksum(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(BLOCK), b""):
            digest.update(block)
    return digest.hexdigest()


def parts(path):
    """Temporary files of an unfinished download."""
    return glob.glob(glob.escape(path) + ".part*")


def request(url, first, end):
    """Ask the server for the bytes from first to end."""
    headers = {"User-Agent": "MIrROR", "Range": f"bytes={first}-{end - 1}"}
    try:
        response = urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=TIMEOUT)
    except urllib.error.HTTPError as error:
        error.close()
        if error.code < 500 and error.code not in (408, 429):  # another attempt does not help
            raise DownloadError(f"{error}: {url}") from error
        raise
    if response.status != 206:  # for example the login page of a network
        response.close()
        raise OSError("The server did not send a part of the file")
    return response


def fetch(url, first, end, part):
    """Download one piece to the file part, and continue where an earlier attempt stopped."""
    failures = 0
    while file_size(part) < end - first:
        done, problem = file_size(part), "The connection was closed"
        try:
            with request(url, first + done, end) as response, open(part, "ab") as output:
                for block in iter(lambda: response.read(BLOCK), b""):
                    try:
                        output.write(block)
                    except OSError as error:  # for example a full disk
                        raise DownloadError(f"{error}: {part}") from error
        except (OSError, http.client.HTTPException) as error:
            problem = error
        if file_size(part) > done:
            failures = 0
            continue
        failures += 1
        if failures == MAX_FAILURES:
            raise DownloadError(f"{url}: {problem}. Run the same command again to continue the download")
        time.sleep(RETRY_WAIT * 2 ** (failures - 1))


def download(url, size, path):
    """Download a file in pieces, several at the same time, and return the name of the temporary file.

    The temporary file grows piece by piece. A piece that arrives early waits in a file of its own.
    """
    whole = path + ".part"
    open(whole, "ab").close()  # stops here if the folder is not writable
    if file_size(whole) < size:
        os.truncate(whole, file_size(whole) // PIECE * PIECE)  # keep complete pieces only
    pieces = [(first, min(first + PIECE, size), f"{whole}.{first}") for first in range(file_size(whole), size, PIECE)]
    waiting, results, arrived = queue.Queue(), queue.Queue(), set()
    for piece in pieces:
        waiting.put(piece)

    def work():
        try:
            while True:
                piece = waiting.get_nowait()
                fetch(url, *piece)
                results.put(piece)
        except queue.Empty:
            pass
        except Exception as error:
            results.put(error)

    def downloaded():
        return file_size(whole) + sum(file_size(part) for _, _, part in pieces)

    progress = Progress(os.path.basename(url), size, downloaded())
    for _ in range(CONNECTIONS):
        threading.Thread(target=work, daemon=True).start()
    try:
        with open(whole, "ab") as output:
            for piece in pieces:
                while piece not in arrived:
                    progress.show(downloaded())
                    try:
                        result = results.get(timeout=1)
                    except queue.Empty:
                        continue
                    if isinstance(result, Exception):
                        raise result
                    arrived.add(result)
                with open(piece[2], "rb") as part:
                    shutil.copyfileobj(part, output)
                output.flush()
                os.remove(piece[2])
        progress.show(size)
    finally:
        progress.close()
    for part in set(parts(path)) - {whole}:  # left over if an earlier run was stopped at a bad moment
        os.remove(part)
    return whole


def download_files(files, folder, log, extra=0):
    """Download the files that are not in the folder yet. Files that are already there are never changed.

    extra is the space in bytes that is needed besides the files.
    """
    missing = []
    for url, size, md5 in files:
        path = os.path.join(folder, os.path.basename(url))
        if not os.path.exists(path):
            missing.append((url, size, md5, path))
        elif file_size(path) == size and checksum(path) == md5:
            log(f"Already there, checksum OK: {path}")
        else:
            raise DownloadError(f"{path} is a different file, for example an index that you built yourself. "
                                "Move it to another place first, or choose another directory")

    needed = extra
    for _, size, _, path in missing:
        needed += size + PIECE - sum(map(file_size, parts(path)))  # one piece exists twice for a moment
    free = shutil.disk_usage(folder).free
    if needed > free:
        raise DownloadError(f"The download needs {needed / 1e9:.1f} GB, but only {free / 1e9:.1f} GB are free in {folder}")

    for url, size, md5, path in missing:
        log(f"Downloading {url} ({size / 1e6:,.0f} MB)")
        whole = download(url, size, path)
        if checksum(whole) != md5:
            os.remove(whole)
            raise DownloadError(f"{os.path.basename(path)}: the checksum is wrong, so the download was removed. Please try again")
        os.replace(whole, path)
        log(f"Checksum OK: {path}")


def build_index(sequences, index, log):
    """Build the minimap2 index of a cut version."""
    log(f"Building the index with minimap2 (about 1 minute, up to 5 GB of memory): {index}")
    unfinished = index + ".tmp"
    try:
        result = subprocess.run(["minimap2", "-d", unfinished, sequences], stderr=subprocess.PIPE, universal_newlines=True)
        if result.returncode != 0:
            raise DownloadError(f"minimap2 could not build the index (exit code {result.returncode}). "
                                + "".join(result.stderr.splitlines()[-1:]))
        os.replace(unfinished, index)
    finally:
        if os.path.exists(unfinished):
            os.remove(unfinished)


def download_hint(folder, release="r02"):
    command = f"MIrROR -d {shlex.quote(folder)} --download-db "
    if release == "r02":
        return "To download release 02, cut to your primers, run one of:" + "".join(
            f"\n  {command}r02-{primers}" for primers in CUT_R02)
    return f"To download it, run: {command}{release}"


def download_database(name, folder, log=print):
    about, files, next_step = DOWNLOADS[name]
    path = os.path.join(folder, os.path.basename(files[-1][0]))
    index = path[:-len(".fa.gz")] + ".mmi" if path.endswith(".fa.gz") else path  # a cut version comes as sequences
    build = index != path and not os.path.exists(index)

    release = name.split("-")[0]
    others = set(glob.glob(os.path.join(glob.escape(folder), f"MIrROR*_{release}*.mmi"))) - {index}
    if index.endswith(".mmi") and others:
        raise DownloadError(f"There is already another index of {release}: {min(others)}. "
                            "Use a separate directory for each database")
    if build and shutil.which("minimap2") is None:
        raise DownloadError("The index of this database is built with minimap2. " + NO_MINIMAP2)
    os.makedirs(folder, exist_ok=True)
    download_files(files, folder, log, INDEX_SIZE if build else 0)
    if build:
        build_index(path, index, log)
    elif index != path:
        log(f"Already there: {index}")
    print(f"\n{about}\n\n{next_step.format(folder=shlex.quote(folder))}")
