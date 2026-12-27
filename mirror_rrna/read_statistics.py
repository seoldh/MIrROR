"""Give every read one outcome and report the read statistics of each sample."""
import gzip
import os
from collections import Counter
from itertools import groupby


UNMAPPED = "unmapped"
SUSPECTED_CHIMERIC = "suspected_chimeric"
QC_FAILED = "qc_failed"
QC_PASS_UNASSIGNED = "qc_pass_unassigned"
ASSIGNED = "assigned"
MAPPED_OUTCOMES = (SUSPECTED_CHIMERIC, QC_FAILED, QC_PASS_UNASSIGNED, ASSIGNED)
SAVEABLE = (UNMAPPED, QC_FAILED, ASSIGNED)  # saved on request; suspected chimeras are always saved

# Threshold missed by the longest alignment of a QC-failed read.
FAILED_M = "qc_failed_m_only"
FAILED_B = "qc_failed_b_only"
FAILED_BOTH = "qc_failed_both"

REPORTED = (UNMAPPED, "mapped", SUSPECTED_CHIMERIC, QC_FAILED, FAILED_M, FAILED_B, FAILED_BOTH,
            QC_PASS_UNASSIGNED, ASSIGNED)

# Pieces of a read are alignments of at least this block length (bp) that cover
# different parts of the read, i.e. overlap by less than this fraction.
MIN_PIECE_LENGTH = 500
MAX_PIECE_OVERLAP = 0.1


###################
# Input reads
###################
def read_name(header):
    fields = header[1:].split(None, 1)
    if not fields or header[1:2].isspace():
        raise ValueError("Read header is missing a sequence ID")
    return fields[0]


def iter_reads(handle, input_format):
    """Yield (ID, sequence length, lines) for each read of a FASTA or FASTQ file."""
    if input_format == "FASTA":
        record = []
        for line in handle:
            if line.startswith(b">"):
                if record:
                    yield read_name(record[0]), sum(len(x.strip()) for x in record[1:]), record
                record = [line]
            elif record:
                record.append(line)
            elif line.strip():
                raise ValueError("Expected a FASTA header starting with '>'")
        if record:
            yield read_name(record[0]), sum(len(x.strip()) for x in record[1:]), record
        return

    for header in handle:
        if not header.startswith(b"@"):
            if not header.strip():
                continue
            raise ValueError("Expected a FASTQ header starting with '@'")
        name = read_name(header)
        record = [header]

        sequence_length = 0
        for line in handle:
            record.append(line)
            if line.startswith(b"+"):
                break
            if line.startswith((b"@", b">")):
                raise ValueError(f"Missing FASTQ '+' separator for {name!r}")
            sequence_length += len(line.rstrip(b"\r\n"))
        else:
            raise ValueError(f"Missing FASTQ '+' separator for {name!r}")

        quality_length = 0
        for line in handle:
            record.append(line)
            quality_length += len(line.rstrip(b"\r\n"))
            if quality_length >= sequence_length:
                break
        else:
            raise ValueError(f"Incomplete FASTQ quality for {name!r}")
        if quality_length != sequence_length:
            raise ValueError(f"FASTQ sequence and quality lengths differ for {name!r}")

        yield name, sequence_length, record


def add_species(lines, species):
    """Return the lines of a read with its species added to the end of the header."""
    header = lines[0].rstrip(b"\r\n")
    line_end = lines[0][len(header):]
    lines = [header + b" species=" + species.encode("utf-8") + line_end, *lines[1:]]
    for i, line in enumerate(lines):
        if line.startswith(b"+"):  # FASTQ separator, which may repeat the old header
            lines[i] = b"+" + line_end
            break
    return lines


def scan_input(paths, input_format, results, save_paths):
    """Count all input reads and the assigned reads by length, and copy reads to the file given for their outcome."""
    lengths, assigned_lengths, saved = Counter(), Counter(), {}
    path = None
    try:
        for path in paths:
            open_reads = gzip.open if str(path).lower().endswith(".gz") else open
            with open_reads(path, "rb") as handle:
                for name, length, lines in iter_reads(handle, input_format):
                    lengths[length] += 1
                    outcome, detail = results.get(name, (UNMAPPED, None))
                    if outcome == ASSIGNED:
                        assigned_lengths[length] += 1
                    if outcome in save_paths:
                        if outcome not in saved:
                            os.makedirs(os.path.dirname(save_paths[outcome]), exist_ok=True)
                            saved[outcome] = open(save_paths[outcome], "wb")
                        if outcome == ASSIGNED:
                            lines = add_species(lines, detail[-1])
                        if not lines[-1].endswith(b"\n"):
                            lines = [*lines, b"\n"]
                        saved[outcome].writelines(lines)
    except (OSError, EOFError, ValueError) as error:
        raise ValueError(f"{os.path.basename(path)}: {error}") from error
    finally:
        for output in saved.values():
            output.close()
    return lengths, assigned_lengths


###################
# Alignments
###################
def iter_alignments(handle, skipped):
    """Yield (ID, query start, query end, accession, matches, block length) for each PAF row."""
    for line in handle:
        fields = line.split(b"\t", 11)
        if len(fields) < 12 or not fields[0]:
            if line.strip() and not line.startswith(b"#"):
                skipped["malformed"] += 1
            continue
        strand, target = fields[4], fields[5]
        if strand == target == b"*":
            continue  # Unmapped row written by minimap2 --paf-no-hit.
        try:
            if strand not in (b"+", b"-") or target in (b"", b"*"):
                raise ValueError
            # r02 names its sequences ACCESSION|CONTIG|..., r01 ACCESSION_CONTIG_... with accessions of 15 characters.
            accession = target.split(b"|", 1)[0] if b"|" in target else target[:15]
            yield (fields[0], int(fields[2]), int(fields[3]), accession, int(fields[9]), int(fields[10]))
        except ValueError:
            skipped["malformed"] += 1


def judge_read(alignments, accession_taxa, min_matches, min_block_length):
    """Return the outcome of one read, with its lineage or the reason it failed QC."""
    alignments = sorted(alignments, key=lambda a: a[5], reverse=True)  # longest first

    pieces = []
    for a in alignments:
        if a[5] >= MIN_PIECE_LENGTH and all(
                min(a[2], p[2]) - max(a[1], p[1]) < MAX_PIECE_OVERLAP * min(a[2] - a[1], p[2] - p[1])
                for p in pieces):
            pieces.append(a)
    if len({accession_taxa[p[3]][-1] for p in pieces if p[3] in accession_taxa}) > 1:
        return SUSPECTED_CHIMERIC, None

    passed = [a for a in alignments if a[4] >= min_matches and a[5] >= min_block_length]
    if not passed:
        below_m, below_b = alignments[0][4] < min_matches, alignments[0][5] < min_block_length
        return QC_FAILED, FAILED_BOTH if below_m and below_b else FAILED_M if below_m else FAILED_B

    known = [a for a in passed if a[3] in accession_taxa]
    if not known:
        return QC_PASS_UNASSIGNED, None
    return ASSIGNED, accession_taxa[max(known, key=lambda a: a[4])[3]]


def classify_paf(path, accession_taxa, min_matches, min_block_length):
    """Count reads per lineage and per outcome, and return the result of each mapped read."""
    lineages, outcomes, skipped = Counter(), Counter(), Counter()
    results = {}  # read ID -> (outcome, lineage or reason for the QC fail)
    with open(path, "rb") as handle:
        for name, alignments in groupby(iter_alignments(handle, skipped), key=lambda a: a[0]):
            skipped["repeated"] += name in results
            results[name] = outcome, detail = judge_read(
                alignments, accession_taxa, min_matches, min_block_length)
            outcomes[outcome] += 1
            if outcome == ASSIGNED:
                lineages[detail] += 1
            elif outcome == QC_FAILED:
                outcomes[detail] += 1
    return lineages, outcomes, results, skipped


###################
# Report
###################
class ReadStatistics:
    """Read counts of one sample. Adding samples gives the counts of a group."""

    def __init__(self, outcomes, lengths=None):
        self.outcomes = outcomes
        self.lengths = lengths  # None when the input reads are unknown (PAF input)

    def __add__(self, other):
        known = self.lengths is not None and other.lengths is not None
        return ReadStatistics(self.outcomes + other.outcomes, self.lengths + other.lengths if known else None)

    @property
    def total(self):
        return None if self.lengths is None else sum(self.lengths.values())

    def count(self, name):
        mapped = sum(self.outcomes[outcome] for outcome in MAPPED_OUTCOMES)
        if name == "mapped":
            return mapped
        if name == UNMAPPED:
            return None if self.total is None else self.total - mapped
        return self.outcomes[name]

    def percent(self, name):
        return f"{100 * self.count(name) / self.total:.2f}" if self.total else None

    def describe(self, name):
        percent = self.percent(name)
        return f"{self.count(name):,}" + (f" ({percent}%)" if percent else "")

    def shorter_than(self, limit):
        return sum(reads for length, reads in (self.lengths or {}).items() if length < limit)

    def median_length(self):
        ranks = [(self.total - 1) // 2, self.total // 2]
        found, reads = [], 0
        for length in sorted(self.lengths):
            reads += self.lengths[length]
            while len(found) < 2 and ranks[len(found)] < reads:
                found.append(length)
        return f"{sum(found) / 2:g}"

    def row(self):
        values = [self.total, *((min(self.lengths), self.median_length()) if self.total else (None, None))]
        for name in REPORTED:
            values += [self.count(name), self.percent(name)]
        return ["NA" if value is None else value for value in values]


def write_read_statistics(path, key_columns, rows):
    """Write one line per (key values, ReadStatistics) pair."""
    columns = [*key_columns, "total_reads", "min_read_length", "median_read_length"]
    for name in REPORTED:
        columns += [f"{name}_reads", f"{name}_pct"]
    with open(path, "w", encoding="utf-8") as handle:
        for row in [columns, *([*keys, *statistics.row()] for keys, statistics in rows)]:
            handle.write("\t".join(map(str, row)) + "\n")
