"""Write the HTML report: one page that contains all of its data and needs no internet connection."""
import json
from collections import Counter
from pathlib import Path


TEMPLATE = Path(__file__).with_name("report_template.html")

# The read length plots start at the shortest read and end where this share of all reads is shorter. One more
# bin holds the few longer reads, because they can be so long that the other reads would be squeezed together.
SHOWN_SHARE = 0.99
RANGE_STEP = 500  # bp; the plots start and end at a multiple of this length
BIN_SIZES = (10, 20, 25, 50, 100, 250, 500)  # bp; the first one that needs at most MAX_BINS bins is used
MAX_BINS = 70

# Files of the result folder and what they contain, in the order of the report.
FILES = (
    ("read_statistics.tsv", "Read counts and percentages of each sample"),
    ("read_statistics_by_group.tsv", "Read counts and percentages of each group"),
    ("FeatureTable/OUTPUT_std.txt", "Assigned reads per species (standard table)"),
    ("FeatureTable/OUTPUT_mpa.txt", "Assigned reads per taxon at every rank (MetaPhlAn style)"),
    ("FeatureTable/OUTPUT_std_type2.txt", "Assigned reads per species (for Krona)"),
    ("Visualization/krona/*.html", "Interactive Krona charts"),
    ("Reads/*_suspected_chimeric.*", "Reads to re-evaluate, because their parts map to different species"),
    ("Reads/*_assigned.*", "Assigned reads, with the species at the end of the header"),
    ("Reads/*_qc_failed.*", "Reads without an alignment that passes the thresholds"),
    ("Reads/*_unmapped.*", "Reads without an alignment to the database"),
    ("Classification/*.txt", "Assigned reads per species of each sample"),
    ("ReadMapping/*.paf", "Alignments. Use them as input to try other thresholds without mapping again"),
    ("*.log", "Everything that MIrROR printed during the run"),
)

CITATIONS = (
    ("MIrROR tool and release 01",
     "Seol D, Lim JS, Sung S, Lee YH, Jeong M, Cho S, Kwak W, Kim H. Microbial Identification Using rRNA Operon "
     "Region: Database and Tool for Metataxonomics with Long-Read Sequence. Microbiology Spectrum, 10(2): e02017-21 (2022).",
     "https://doi.org/10.1128/spectrum.02017-21"),
    ("MIrROR release 02",
     "Lee J, Hong J, Seol D, Lee W, Lee J, Kim G, Cho S, Kim H. MIrROR release 02: Expanded and refined 16S-ITS-23S "
     "rRNA operon dataset. Scientific Data, 13: 714 (2026).",
     "https://doi.org/10.1038/s41597-026-06729-y"),
)


def read_table(path):
    with open(path, encoding="utf-8") as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


def length_histograms(samples):
    """Count the reads of all samples in the same bins, which are chosen from the read lengths.

    Each sample is a tuple (Counter of all read lengths, Counter of the assigned read lengths, number of
    short reads), or None if its read lengths are unknown.
    """
    pooled = Counter()
    for sample in filter(None, samples):
        pooled.update(sample[0])
    if not pooled:
        return None

    total, seen = sum(pooled.values()), 0
    for length in sorted(pooled):
        seen += pooled[length]
        if seen >= SHOWN_SHARE * total:
            break
    start, end = min(pooled) // RANGE_STEP * RANGE_STEP, (length // RANGE_STEP + 1) * RANGE_STEP
    size = next((size for size in BIN_SIZES if end - start <= size * MAX_BINS), BIN_SIZES[-1])
    count, has_longer = (end - start) // size, max(pooled) >= end

    def histogram(lengths):
        bins = [0] * (count + has_longer)
        for length, reads in lengths.items():
            bins[min((length - start) // size, count)] += reads
        return bins

    return {"start": start, "binSize": size, "hasLonger": has_longer, "samples": [
        sample and {"all": histogram(sample[0]), "assigned": histogram(sample[1]), "short": sample[2]}
        for sample in samples]}


def find_files(folder):
    """Return the description and the paths of each kind of file that this run has written."""
    found = []
    for pattern, description in FILES:
        paths = sorted(path.relative_to(folder).as_posix() for path in folder.glob(pattern))
        if paths:
            found.append((description, paths))
    return found


def write_report(path, data):
    path = Path(path)
    data = {**data, "files": find_files(path.parent), "citations": CITATIONS}
    # Without "<", no text of the data can end the script element that contains it.
    text = json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")
    page = TEMPLATE.read_text(encoding="utf-8").replace("/*DATA*/", text)
    path.write_text(page, encoding="utf-8")
