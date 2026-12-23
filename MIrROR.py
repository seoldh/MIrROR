#!/usr/bin/env python3

import sys

if sys.version_info < (3, 7): # first of all, because very old versions cannot even read the other files
    sys.exit("MIrROR needs Python 3.7 or later, but it was started with Python %s (%s)" % (
             sys.version.split()[0], sys.executable))

from lib.LibMIrROR import MYBUILT, MYVERSION, Main, WriteLog
from lib.download import DOWNLOADS, DownloadError, download_database, download_hint
from lib.example import run_example
from lib.read_statistics import SAVEABLE
import os, argparse
from shutil import which

class HelpFormatter(argparse.RawDescriptionHelpFormatter):
    """Keep the line breaks in the help texts of the options, too."""
    def _split_lines(self, text, width):
        lines = []
        for line in text.split("\n"):
            lines += [line] if len(line) <= width else super()._split_lines(line, width)
        return lines

def program_name():
    """Return the name of the program as it was typed. An installed program is started with its whole path."""
    name = os.path.basename(sys.argv[0])
    return name if which(name) == sys.argv[0] else sys.argv[0]

###################
# Main
###################
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
            usage='%(prog)s [options] (-d DBDIR) INPUTFILE\n       %(prog)s --download-db NAME (-d DBDIR)\n       %(prog)s --test',
            add_help=False,
            epilog="Citation:\n"
                   "Seol, D. et al. (2022). Microbial Identification Using rRNA Operon Region:\n"
                   "  Database and tool for metataxonomics with long-read sequence.\n"
                   "  Microbiol. Spectr., 10(2):e02017-21\n"
                   "Lee, J. et al. (2026). MIrROR release 02: Expanded and refined 16S-ITS-23S\n"
                   "  rRNA operon dataset. Sci. Data, 13(1):714",
            formatter_class=HelpFormatter
            )

    # INPUT
    input_group = parser.add_argument_group('Input')
    input_group.add_argument("inputfiles", nargs='*', metavar="INPUTFILE",
                             help="FASTA/FASTQ/PAF file(s), folder(s) of reads or a sample list [required]")

    # Main options
    def thread_count(text):
        if not text.isdigit() or int(text) < 1:
            raise argparse.ArgumentTypeError("must be a whole number, 1 or more")
        return int(text)

    main_group = parser.add_argument_group('Main options')
    main_group.add_argument("-d", "--db_dir", dest="databasefolder",
                            help="directory containing MIrROR database [required]", metavar="DBDIR")
    main_group.add_argument("-o", "--output_dir", dest="outputfolder",
                            help="specify directory to output files (default: ./Result)", metavar="OUTDIR")
    main_group.add_argument("-t", "--threads", dest="threads", type=thread_count, default=4,
                            help="number of threads (default: 4)", metavar="INT")

    # Database download
    download_group = parser.add_argument_group('Database download')
    download_group.add_argument("--download-db", dest="download_db", choices=DOWNLOADS, metavar="NAME",
                                help="download a database to DBDIR, check it, describe it and exit. NAME is one of:\n"
                                "r02-519F-2428R  release 02 cut to 519F-2428R (0.1 GB)\n"
                                "r02-341F-2241R  release 02 cut to 341F-2241R (0.1 GB)\n"
                                "r02-27F-2241R   release 02 cut to 27F-2241R (0.1 GB)\n"
                                "r02-fasta       release 02 uncut, for other primers (2.4 GB)\n"
                                "r01             release 01 (0.9 GB)")

    # Mapping options
    mapping_group = parser.add_argument_group('Mapping options')
    mapping_group.add_argument("-x", "--preset", dest="preset", default="map-ont",
                               help="preset options to optimize alignment for different platforms.\n"
                               "map-pb/map-hifi/map-ont - CLR/HiFi/Nanopore (default: map-ont)", metavar="STR")
    mapping_group.add_argument("-M", "--minibatch", dest="minibatch", default="500M",
                               help="number of query bases loaded to memory at once. "
                               "K/M/G suffix accepted. (default: 500M)", metavar="NUM")

    # Threshold options
    threshold_group = parser.add_argument_group('Threshold options')
    threshold_group.add_argument("-m", "--residuematches", dest="residuematches", type=int, default=2500,
                                 help="minimum number of residue matches (default: 2500)", metavar="INT")
    threshold_group.add_argument("-b", "--blocklength", dest="blocklength", type=int, default=3500,
                                 help="minimum alignment block length (default: 3500)", metavar="INT")
    threshold_group.add_argument("-n", "--Normalization", dest="normalization", action="store_true",
                                 help="deprecated: has no effect and will be removed in v1.3")

    # Output options
    output_group = parser.add_argument_group('Output options')
    def outcome_list(text):
        outcomes = text.split(",")
        if not set(outcomes) <= set(SAVEABLE):
            raise argparse.ArgumentTypeError("choose from %s, separated by commas" % ", ".join(SAVEABLE))
        return outcomes

    output_group.add_argument("--save-reads", dest="save_reads", type=outcome_list, default=[], metavar="LIST",
                              help="write these reads to separate files: unmapped, qc_failed, assigned "
                              "(comma-separated; default: none)")
    output_group.add_argument("--report-title", dest="report_title", metavar="TEXT",
                              help="title of the HTML report (default: MIrROR report)")

    # Visualization options
    viz_group = parser.add_argument_group('Visualization options')
    viz_group.add_argument("-K", "--Krona", dest="krona", action="store_true",
                           help="create a Krona plot (requires KronaTools)")

    # help / version
    other_group = parser.add_argument_group('Others')
    other_group.add_argument("--test", dest="test", action="store_true",
                             help="check the installation with a small built-in example, without a database "
                             "(output directory: ./MIrROR_test)")
    other_group.add_argument("-h", "--help", dest="help", action="help",
                             help='show this help message and exit')
    other_group.add_argument("-v", "--version", action="version",
                             version="%s\n%s" % (MYVERSION, MYBUILT))

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(1)

    options = parser.parse_args()
    args = options.inputfiles

    changed = [name for name in ("preset", "residuematches", "blocklength")
               if getattr(options, name) != parser.get_default(name)]
    if options.test and (options.databasefolder or options.download_db or args or changed):
        parser.error("--test has its own reads, database and thresholds. "
                     "Run it without -d, --download-db, -x, -m, -b and INPUTFILE")
    if not options.test and not options.databasefolder:
        parser.error("the following arguments are required: -d/--db_dir")

    if options.download_db:
        if args:
            parser.error("--download-db only downloads a database. Run it without INPUTFILE first")
        try:
            download_database(options.download_db, os.path.abspath(options.databasefolder), lambda text: WriteLog("INFO", text))
        except (DownloadError, OSError) as error:
            WriteLog("Error", error)
            sys.exit(1)
        except KeyboardInterrupt:
            print("\nStopped. Run the same command again to continue the download")
            sys.exit(1)
        sys.exit()

    if not options.test:
        if len(args) == 0:
            parser.print_help()
            WriteLog("Error", "INPUTFILE required.")
            sys.exit(1)

        options.databasefolder = os.path.abspath(options.databasefolder)
        if not os.path.isdir(options.databasefolder):
            WriteLog("Error", "Database folder not found: %s. %s" % (
                     options.databasefolder, download_hint(options.databasefolder)))
            sys.exit(1)

    folder, title = ("./MIrROR_test", "MIrROR example") if options.test else ("./Result", "MIrROR report")
    options.outputfolder = os.path.abspath(options.outputfolder or folder)
    options.report_title = options.report_title or title
    parent = os.path.dirname(options.outputfolder)
    if os.path.exists(options.outputfolder):
        WriteLog("Error", "Output folder already exists: %s. Choose another one with -o" % options.outputfolder)
        sys.exit(1)
    if not os.path.isdir(parent):
        WriteLog("Error", "Parent directory not found: %s" % parent)
        sys.exit(1)
    if not os.access(parent, os.W_OK):
        WriteLog("Error", "No permission to write to: %s. Choose another output folder with -o" % parent)
        sys.exit(1)

    command = [program_name()] + sys.argv[1:]
    try:
        if options.test:
            sys.exit(0 if run_example(options, command) else 1)
        Main(options, args, command)
    except KeyboardInterrupt:
        print() # the line of the terminal with ^C
        message = "Stopped"
        if os.path.exists(options.outputfolder):
            message += ". Delete the incomplete results before you run MIrROR again: " + options.outputfolder
        WriteLog("Error", message)
        sys.exit(1)
