#!/usr/bin/env python3

import sys, os, re, codecs, csv, datetime, glob, io, shlex, time, subprocess
from shutil import which
from tempfile import TemporaryDirectory

from lib.download import DOWNLOADS, download_hint
from lib.read_statistics import (ASSIGNED, QC_FAILED, SAVEABLE, SUSPECTED_CHIMERIC, UNMAPPED,
                                 ReadStatistics, classify_paf, scan_input, write_read_statistics)
from lib.report import length_histograms, read_table, write_report

MYVERSION = 'MIrROR v1.2'
BUILDDATE = '2026-12-22'
MYBUILT = "Built on %s" % (datetime.datetime.strptime(BUILDDATE,'%Y-%m-%d').strftime('%b %d %Y'))
DB_RELEASE = '' #e.g. 'r01', 'r02' - derived from MIrROR_DB_rXX.tsv filename
options = ''
args = ''
mycommand = ''
fplog = None

INPUT_FORMATS = {'FASTQ': ('.fastq', '.fastq.gz', '.fq', '.fq.gz'),
                 'FASTA': ('.fasta', '.fasta.gz', '.fa', '.fa.gz'),
                 'PAF': ('.paf',)}
RANKS = {'d': 'domain', 'k': 'kingdom', 'p': 'phylum', 'c': 'class', 'o': 'order', 'f': 'family', 'g': 'genus',
         's': 'species'}
ProcessStep = {1:'InputQC',2:'ReadMapping',3:'Classification',4:'FeatureTable',5:'Visualization'}

filepersample = {}
sampleorder = []
grouporder = []
mapping_command = [] #minimap2, its options and the index
ranks = [] #taxonomic ranks of the database
accession_taxa = {} #accession: names at these ranks
report_data = {'warnings': [], 'lengths': {}} #collected during the run for the HTML report

#############
def WriteLog(msgtype,msg,onlystring=False,in_report=True):
    if( msgtype == "Warning" and in_report ):
        report_data['warnings'].append(msg)

    currenttime = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    writestr = "[%s] %s : %s" % (currenttime,msgtype,msg) 
    if(onlystring):
        writestr = "%s" % (msg)

    print(writestr, flush=True)
    if( fplog is not None ):
        fplog.write("%s\n" % (writestr))

#############
def duration(start):
    """Return the time since start as hours:minutes:seconds."""
    return datetime.timedelta(seconds=round(time.time() - start))

#############
def MakeFolder(curstep, makefolder=True):
    folder = "%s/%s"%(options.outputfolder, ProcessStep[curstep])
    if( makefolder and not os.path.isdir(folder) ):
        os.mkdir(folder)

    return True

#############
def MakeLogfile():
    fplogfile = "%s/%s.log" % (
                options.outputfolder,
                os.path.basename(options.outputfolder.rstrip("/"))
    )

    return fplogfile

#############
def find_input(path):
    """Return the format and the files of a sample: one file, or the reads in a folder such as barcode01 of MinKNOW."""
    in_folder = os.path.isdir(path)
    names = sorted(os.listdir(path)) if in_folder else [os.path.basename(path)]
    for input_format, extensions in INPUT_FORMATS.items():
        names_found = [name for name in names if name.lower().endswith(extensions) and not name.startswith('.')]
        if names_found and not (in_folder and input_format == 'PAF'):
            files = [os.path.join(path, name) for name in names_found] if in_folder else [path]
            return input_format, [file for file in files if os.path.isfile(file)]
    return 'NONE', []

#############
def describe_input(path, files):
    if files:
        return f"{path} ({len(files)} file{'s' if len(files) > 1 else ''})" if os.path.isdir(path) else path
    if os.path.isdir(path):
        subfolders = [entry.path for entry in os.scandir(path) if entry.is_dir()]
        hint = f". To use each of its subfolders as a sample, give {path}/*" if any(
            find_input(subfolder)[1] for subfolder in subfolders) else ""
        return f"No FASTQ or FASTA files in this folder : {path}{hint}"
    if path.lower().endswith((".txt", ".tsv", ".csv", ".xls", ".xlsx")) and os.path.exists(path):
        return f'Not readable as a sample list. In Excel, save it as "CSV UTF-8" or "Unicode Text" : {path}'
    if os.path.exists(path):
        return f"Not a FASTA, FASTQ or PAF file : {path}"
    return f"File Not Exist : {path}"

#############
def _release_num():
    try:
        return int(DB_RELEASE.lstrip('r'))
    except ValueError:
        return 0

#############
def read_taxonomy(path):
    """Return the ranks of the taxonomy table and the lineage of each accession.

    The ranks are the names of the columns after Accession and Operon, such as Phylum or gtdb_taxonomy_p.
    """
    first, levels, lineages = 1, [], {}
    with open(path, encoding="utf-8") as table:
        for line in table:
            fields = line.rstrip("\r\n").replace(" ", "_").split("\t")
            if fields[0].lstrip("#").lower() == "accession":
                first = 2 if fields[1:2] and fields[1].lower() == "operon" else 1
                levels = [RANKS.get(name.split("_")[-1].lower(), name.lower()) for name in fields[first:]]
            elif levels and not line.startswith("#") and len(fields) == first + len(levels):
                lineages[fields[0].encode("utf-8")] = tuple(fields[first:])
    return levels, lineages

#############
def find_indexes():
    """Return the minimap2 indexes of the release, such as MIrROR_r02.mmi or MIrROR_r02_27F-2241R.mmi."""
    folder = glob.escape(options.databasefolder)
    return [path for name in ("MIrROR_%s.mmi", "MIrROR_%s_*.mmi", "MIrROR_DB_%s.mmi")
            for path in sorted(glob.glob(os.path.join(folder, name % DB_RELEASE)))]

#############
def ConfirmInput_main():
    global ranks, accession_taxa
    rv = True
    inputformatstr = ''
    
    DB_BUILD_DATES = {'r02': 'Jan 01 2025'}
    
    tsvlist = glob.glob("%s/MIrROR_DB_r*.tsv" % options.databasefolder)+glob.glob("%s/MIrROR_r*.tsv" % options.databasefolder)
    tsvlist.sort(reverse=True)
    
    if len(tsvlist) == 0:
        databasestr = "Could not find MIrROR_DB_rXX.tsv or MIrROR_rXX.tsv in: %s" % options.databasefolder
        databasestr += "\n%28s %s" % ("", download_hint(options.databasefolder))
        rv = False
    else:
        global DB_RELEASE
        basename_tsv = os.path.basename(tsvlist[0])
        DB_RELEASE = basename_tsv.replace("MIrROR_DB_", "").replace("MIrROR_","").replace(".tsv", "")
        release_label = "release %02d" % _release_num()

        database_tsv = tsvlist[0]

        if DB_RELEASE in DB_BUILD_DATES:
            built_str = DB_BUILD_DATES[DB_RELEASE]
        else:
            try:
                with open(database_tsv, "r") as fp:
                    headtemp = fp.readline().strip().split()[0].replace("#", "")
                dbbuild_date = datetime.datetime.strptime(
                        headtemp + " 00:00:00.00000", '%Y-%m-%d %H:%M:%S.%f')
                built_str = dbbuild_date.strftime('%b %d %Y')
            except (ValueError, IndexError):
                built_str = "unknown"

        databasestr = ("\n%28s " % "").join(find_indexes() + [database_tsv])
        if not find_indexes():
            databasestr = "(no .mmi found — mapping will be skipped or use existing PAF)\n%28s %s" % ("", database_tsv)

        report_data['database'] = "%s (built %s)" % (release_label, built_str)
        databasestr += "\n%28s Database %s" % ("", report_data['database'])

        ranks, accession_taxa = read_taxonomy(database_tsv)
        if not accession_taxa:
            databasestr += "\n%28s No taxonomy found. The table needs a first line with the column names " % ""
            databasestr += "Accession, Operon, Domain, ..., Species"
            rv = False

    Readinput()
    if not sampleorder:
        inputformatstr = "No samples found in: %s" % " ".join(args)
        rv = False

    for sample, infolist in filepersample.items():
        for info in infolist:
            entry = "[%s] %s" % (info['format'], describe_input(info['path'], info['files']))
            if inputformatstr == '':
                inputformatstr += entry
            else:
                inputformatstr += "\n%28s %s" % ("", entry)
            if not info['files']:
                rv = False

    WriteLog("LOG", "%s"  % (MYVERSION), True)
    WriteLog("LOG", "%-26s : %s" % ("Command", " ".join(map(shlex.quote, mycommand))), True)
    WriteLog("LOG", "%-26s : %s" % ("DataBase", databasestr), True)
    WriteLog("LOG", "%-26s : %s" % ("Input Format", inputformatstr), True)
    WriteLog("LOG", "%-26s : %s" % ("Group information", ", ".join(grouporder) or "No"), True)
    WriteLog("LOG", "%-26s : Number of residue matches - %d bp, Alignment block length - %d bp" % (
             "Read filtering threshold", options.residuemaches, options.blocklength), True)
    WriteLog("LOG", "\n", True)

    return rv

#############
def add_sample(name, path, group):
    input_format, files = find_input(path)
    filepersample.setdefault(name, []).append({
        'path': path,
        'files': files,
        'group': group,
        'format': input_format,
        'paf': path if input_format == 'PAF' else '',
    })
    sampleorder.append(name)

#############
def read_rows(path):
    """Return the rows of a sample list, separated by tabs, commas (.csv) or spaces and saved as UTF-8 or UTF-16."""
    with open(path, "rb") as fp:
        utf16 = fp.read(2) in (codecs.BOM_UTF16_LE, codecs.BOM_UTF16_BE) # "Unicode Text" of Excel
    rows, separator = [], None
    with open(path, encoding="utf-16" if utf16 else "utf-8-sig") as fp:
        for line in fp:
            if path.lower().endswith(".csv"):
                separator = separator or max(",;\t", key=line.count) # Excel writes semicolons in some countries
            else:
                separator = "\t" if "\t" in line else None
            fields = next(csv.reader([line], delimiter=separator), []) if separator else line.split()
            fields = [field.strip() for field in fields]
            while fields and not fields[-1]: # empty cells at the end of a row
                fields.pop()
            if fields:
                rows.append(fields)
    return rows

#############
def read_sample_list(path):
    global grouporder

    folder = os.path.dirname(path)
    rows = read_rows(path)

    if rows and (not rows[0][0] or find_input(os.path.join(folder, rows[0][0]))[0] == 'NONE'):
        grouporder = rows.pop(0)[1:]
    else: # the list starts with a sample instead of the column names
        grouporder = ["Group%d" % i for i in range(1, max(map(len, rows), default=0))]
        if grouporder:
            WriteLog("Warning", "The sample list has no line with column names. Its groups are called %s"
                     % ", ".join(grouporder))

    for name, *group in rows:
        name = name.rstrip("/") or "(row without a file name)"
        add_sample(name, os.path.abspath(os.path.join(folder, name)), group)

#############
def Readinput():
    for path in map(os.path.abspath, args):
        if os.path.isfile(path) and find_input(path)[0] == 'NONE':
            try:
                read_sample_list(path)
                continue
            except (UnicodeError, csv.Error): # e.g. a BAM file
                pass
        add_sample(os.path.basename(path), path, [])

    sampleorder.sort()

###################
def check_samples():
    """Return whether every sample has its own name in the results."""
    rv = True
    output_names = set()

    for sample, filelist in filepersample.items():
        if( len(filelist) > 1 ):
            WriteLog("Error", "Sample file duplicated in input: %s" %(sample))
            rv = False
        basename = os.path.basename(sample)
        if basename in output_names:
            WriteLog("Error", f"Sample filename must be unique in the output: {sample}")
            rv = False
        output_names.add(basename)

    return rv

###################
def minimap2_error(returncode, messages):
    """Return the reason why minimap2 failed: its last error message or how it was stopped."""
    errors = [line.strip() for line in messages.splitlines()
              if line.strip() and not line.startswith(("[M::", "[WARNING]"))]
    if errors:
        return errors[-1]
    if returncode < 0:
        return "it was stopped by signal %d, probably because the computer ran out of memory" % -returncode
    return "exit code %d" % returncode

###################
def check_mapping():
    """Return whether the reads can be mapped: with one index, minimap2 and options that minimap2 accepts."""
    if not DB_RELEASE or not any(info[0]['format'] in ('FASTQ', 'FASTA') for info in filepersample.values()):
        return True

    indexes = find_indexes()
    if not indexes:
        WriteLog("Error", "Database index (.mmi) not found in: %s" % options.databasefolder)
        if any(name.startswith(DB_RELEASE) for name in DOWNLOADS):
            WriteLog("Error", download_hint(options.databasefolder, DB_RELEASE))
    elif len(indexes) > 1:
        WriteLog("Error", "There are several indexes of %s. Use a separate directory for each of them: %s" % (
                 DB_RELEASE, ", ".join(indexes)))

    minimap2 = which("minimap2")
    if minimap2 is None:
        WriteLog("Error", "'minimap2' not found in $PATH. "
                 "Install with: mamba install -c conda-forge -c bioconda minimap2")
    if minimap2 is None or len(indexes) != 1:
        return False

    mapping_command[:] = [minimap2, "--secondary=no", "-x", options.preset,
                          "-K", options.minibatch, "-t", str(options.threads), "-c"]
    trial = subprocess.run(mapping_command + [os.devnull, os.devnull], capture_output=True, text=True)
    if trial.returncode != 0:
        WriteLog("Error", "Minimap2 does not accept the options: %s" % minimap2_error(trial.returncode, trial.stderr))
        return False

    mapping_command.append(indexes[0])
    report_data['index'] = os.path.basename(indexes[0])
    version = subprocess.run([minimap2, "--version"], capture_output=True, text=True)
    report_data['minimap2'] = version.stdout.strip() or "unknown version"
    return True

###################
def step1_Rawdata():
    label = "sample" if len(filepersample) == 1 else "samples"
    WriteLog("INFO", "%d %s to process" % (len(filepersample), label))
    return True

###################
def step2_Mapping(exemapping):
    outfolder = "%s/%s"%(options.outputfolder, ProcessStep[2])

    mapping_list = []
    idx = 0
    for sample, sampleinfo in filepersample.items():
        if sampleinfo[0]['format'] in ['FASTQ', 'FASTA']:
            idx += 1
            WriteLog("INFO", f"{idx} / {exemapping} Mapping {sample}...")
            start = time.time()

            mapping_path = "%s/%s_minimap.paf" % (outfolder, os.path.basename(sample))
            log_mapping_path = "%s.log" % mapping_path

            with open(log_mapping_path, "w") as log_fp:
                ret = subprocess.run([*mapping_command, *sampleinfo[0]['files'], "-o", mapping_path], stderr=log_fp)

            if ret.returncode == 0:
                WriteLog("INFO", f"{sample}: mapped in {duration(start)}")
                mapping_list.append(mapping_path)
                sampleinfo[0]['paf'] = mapping_path
            else:
                with open(log_mapping_path, encoding="utf-8", errors="replace") as log_fp:
                    reason = minimap2_error(ret.returncode, log_fp.read())
                WriteLog("Error", "Minimap2 failed for sample %s: %s. Its log: %s" % (sample, reason, log_mapping_path))

    return idx == len(mapping_list)

###################
def step3_Annotation():
    outfolder = os.path.join(options.outputfolder, ProcessStep[3])
    statistics = {}
    # Reads this short rarely pass the thresholds, whatever they map to.
    short_limit = min(3000, options.blocklength)
    species_example = ''
    for idx, sample in enumerate(sampleorder, start=1):
        info = filepersample[sample][0]
        WriteLog("INFO", f"{idx} / {len(sampleorder)} Annotation...")
        try:
            lineages, outcomes, results, skipped = classify_paf(
                info['paf'], accession_taxa, options.residuemaches, options.blocklength,
            )
        except OSError as error:
            WriteLog("Error", f"Could not process {sample}: {error}")
            return False
        if skipped['malformed']:
            WriteLog("Warning", f"{sample}: skipped {skipped['malformed']:,} malformed PAF rows")
        if skipped['repeated']:
            WriteLog("Warning", f"{sample}: {skipped['repeated']:,} read IDs were seen again later in the "
                     "alignments. Each occurrence was counted as a separate read")

        classification_path = os.path.join(outfolder, os.path.basename(sample) + ".txt")
        with open(classification_path, "w", encoding="utf-8") as outfile:
            for lineage, count in lineages.most_common():
                outfile.write("\t".join(lineage) + f"\t{count}\n")

        lengths = None
        if info['format'] == 'PAF':
            if outcomes[SUSPECTED_CHIMERIC] or options.save_reads:
                WriteLog("Warning", f"{sample}: no reads were saved, because PAF input has no sequences")
        else:
            save_paths = {outcome: saved_reads_path(sample, outcome, info['format'])
                          for outcome in (SUSPECTED_CHIMERIC, *options.save_reads)}
            try:
                lengths, assigned_lengths = scan_input(info['files'], info['format'], results, save_paths)
            except ValueError as error:
                WriteLog("Warning", f"{sample}: an input file could not be read to the end ({error}). "
                         "Its total and percentages are reported as NA, and saved reads are incomplete")
            for outcome, path in save_paths.items():
                if os.path.exists(path):
                    WriteLog("INFO", f"{sample}: {outcome} reads written to {path}")
                    if outcome == ASSIGNED and not species_example:
                        species = lineages.most_common(1)[0][0][-1]
                        pattern = os.path.join(shlex.quote(os.path.dirname(path)), "*_assigned" + os.path.splitext(path)[1])
                        species_example = f"seqkit grep -n -r -p 'species={species}$' {pattern} > {species}{os.path.splitext(path)[1]}"

        stat = statistics[sample] = ReadStatistics(outcomes, lengths)
        WriteLog("INFO", f"{sample}: " + ", ".join([
            "NA input reads" if stat.total is None else f"{stat.total:,} input reads",
            f"{'NA' if stat.total is None else stat.describe(UNMAPPED)} unmapped",
            f"{stat.describe(SUSPECTED_CHIMERIC)} suspected chimeric",
            f"{stat.describe(QC_FAILED)} QC failed",
            f"{stat.describe(ASSIGNED)} taxonomically assigned",
        ]))
        short = stat.shorter_than(short_limit)
        if short:
            WriteLog("Warning", f"{sample}: {short:,} input reads ({100 * short / stat.total:.2f}%) are shorter "
                     f"than {short_limit:,} bp (shortest: {min(lengths):,} bp)", in_report=False)
        if lengths is not None:
            report_data['lengths'][sample] = (lengths, assigned_lengths, short)

    report_data['short_limit'] = short_limit
    short = sum(stat.shorter_than(short_limit) for stat in statistics.values())
    if short:
        total = sum(stat.total or 0 for stat in statistics.values())
        WriteLog("Warning", f"{short:,} of {total:,} input reads ({100 * short / total:.2f}%) are shorter than "
                 f"{short_limit:,} bp. 16S-ITS-23S rRNA operon reads are usually longer than 3,500 bp, and much shorter "
                 f"reads rarely pass the thresholds. Consider removing reads shorter than {short_limit:,} bp "
                 "before running MIrROR, for example with NanoFilt or chopper.")

    if species_example:
        WriteLog("INFO", "The header of each assigned read ends with species=NAME, so you can extract all reads "
                 f"of one species from all samples at once, for example:\n    {species_example}")

    statistics_path = os.path.join(options.outputfolder, "read_statistics.tsv")
    write_read_statistics(statistics_path, ["sample", "input_format"], [
        ((sample, filepersample[sample][0]['format']), stat) for sample, stat in statistics.items()
    ])
    WriteLog("INFO", f"Created read statistics: {statistics_path}")

    if grouporder:
        group_path = os.path.join(options.outputfolder, "read_statistics_by_group.tsv")
        rows = []
        for level, column in enumerate(grouporder):
            members = {}
            for sample, stat in statistics.items():
                members.setdefault(sample_group(sample, level), []).append(stat)
            for value, stats in sorted(members.items()):
                rows.append(((column, value, len(stats)), sum(stats[1:], stats[0])))
        write_read_statistics(group_path, ["group", "value", "samples"], rows)
        WriteLog("INFO", f"Created read statistics by group: {group_path}")
    return True

###################
def sample_stem(sample):
    return re.sub(r"\.(fasta|fa|fastq|fq|paf)(\.gz)?$", "", os.path.basename(sample), flags=re.I)

###################
def saved_reads_path(sample, outcome, input_format):
    folder = os.path.join(options.outputfolder, "Reads")
    path = os.path.join(folder, f"{sample_stem(sample)}_{outcome}.{input_format.lower()}")
    if os.path.exists(path):  # e.g. BC01.fastq and BC01.fq in one run
        path = os.path.join(folder, f"{os.path.basename(sample)}_{outcome}.{input_format.lower()}")
    return path

###################
def sample_group(sample, level):
    groups = filepersample[sample][0]['group']
    return groups[level] if level < len(groups) and groups[level] else 'None'

###################
def build_grouplines():
    grouplines = []
    for level in range(len(grouporder)):
        wlist = [grouporder[level]]
        for sample in sampleorder:
            wlist.append(sample_group(sample, level))
        grouplines.append("\t".join(wlist) + "\n")

    return grouplines

###################
def load_sample_data(sample_files):
    SAMPLEDATA = {}
    all_taxa = set()
    for samplename, outfile in sample_files.items():
        SAMPLEDATA[samplename] = {}
        with open(outfile, "r", encoding="utf-8") as fp:
            for line in fp:
                parts = line.strip().split()
                if len(parts) >= 2:
                    SAMPLEDATA[samplename][parts[0]] = parts[1]
                    all_taxa.add(parts[0])

    return SAMPLEDATA, sorted(all_taxa)

###################
def Make_Merged_Sample_type(sample_files, outfilename, krona_filename):
    SAMPLEDATA, taxa = load_sample_data(sample_files)
    grouplines = build_grouplines()

    with open(outfilename, "w", encoding="utf-8") as fpout, open(krona_filename, "w", encoding="utf-8") as fpkrona:
        fpout.write("\t".join(['#Name'] + sampleorder) + "\n")
        fpkrona.write("\t".join(sampleorder + ['taxonomy']) + "\n")
        for gl in grouplines:
            fpout.write(gl)
        for kind in taxa:
            counts = [SAMPLEDATA[sample].get(kind, '0') for sample in sampleorder]
            fpout.write("\t".join([kind] + counts) + "\n")
            fpkrona.write("\t".join(counts + [kind]) + "\n")

###################
def Make_Merged_Sample_type1(sample_files, outfilename):
    SAMPLEDATA, taxa = load_sample_data(sample_files)
    grouplines = build_grouplines()

    with open(outfilename, "w", encoding="utf-8") as fpout:
        fpout.write("\t".join(['#Name'] + sampleorder) + "\n")
        for gl in grouplines:
            fpout.write(gl)
        for kind in taxa:
            row = [kind] + [SAMPLEDATA.get(s, {}).get(kind, '0') for s in sampleorder]
            fpout.write("\t".join(row) + "\n")

###################
def step4_Makeoutfile():
    infolder = "%s/%s"%(options.outputfolder, ProcessStep[3])
    outfolder = "%s/%s"%(options.outputfolder, ProcessStep[4])
    SEP = ';'
    
    sample_files = {}
    ranked_sample_files = {}

    for sample, sampleinfo in filepersample.items():
        classification_path = "%s/%s.txt" % (infolder, os.path.basename(sample))
        outfile_path = "%s/%s_out.txt" % (outfolder, os.path.basename(sample))
        outfile_levelremove_path = "%s/%s_out_removelevel.txt" % (outfolder, os.path.basename(sample))

        WDATA = {}
        WDATA_remove = {}

        with open(classification_path, "r", encoding="utf-8") as fp:
            for line in fp:
                *taxa_fields, count = line.rstrip("\n").split("\t")
                count = int(count)
                new_line_temp = ["%s__%s" % (rank[0], name) for rank, name in zip(ranks, taxa_fields)]

                tempstr = SEP.join(new_line_temp)
                WDATA[tempstr] = WDATA.get(tempstr, 0) + count

                for i in range(1, len(new_line_temp) + 1):
                    t2 = SEP.join(new_line_temp[:i])
                    WDATA_remove[t2] = WDATA_remove.get(t2, 0) + count

        with open(outfile_path, "w", encoding="utf-8") as fp:
            for k, v in WDATA.items():
                fp.write("%s %s\n" % (k, round(v)))
        with open(outfile_levelremove_path, "w", encoding="utf-8") as fp:
            for k, v in WDATA_remove.items():
                fp.write("%s %s\n" % (k, round(v)))

        sample_files[sample] = outfile_path
        ranked_sample_files[sample] = outfile_levelremove_path

    merged_file = "%s/OUTPUT_std.txt" % outfolder
    merged_type2 = "%s/OUTPUT_std_type2.txt" % outfolder
    Make_Merged_Sample_type(sample_files, merged_file, merged_type2)
    WriteLog("INFO", "Created feature table (standard version) : %s" % merged_file)

    merged_mpa = "%s/OUTPUT_mpa.txt" % outfolder
    Make_Merged_Sample_type1(ranked_sample_files, merged_mpa)
    WriteLog("INFO", "                      (MetaPhlAn version): %s" % merged_mpa)

    WriteLog("INFO", "                      (for Krona plot)   : %s" % merged_type2)

    for rfile in [*sample_files.values(), *ranked_sample_files.values()]:
        if os.path.isfile(rfile):
            os.unlink(rfile)

    return True

###################
def make_krona_plots(table_path, outfolder):
    importer = which("ktImportText")
    if importer is None:
        WriteLog("Warning", "KronaTools (ktImportText) not found in $PATH. "
                 "Install with: mamba install -c conda-forge -c bioconda krona")
        return
    importer = os.path.abspath(importer)

    with open(table_path, "r", encoding="utf-8") as table:
        samples = table.readline().rstrip("\n").split("\t")[:-1]
        sample_counts = {sample: [] for sample in samples}
        for line in table:
            *counts, lineage = line.rstrip("\n").split("\t")
            for sample, count in zip(samples, counts):
                if count != '0':
                    sample_counts[sample].append((lineage, int(count)))

    krona_dir = os.path.join(outfolder, "krona")
    os.makedirs(krona_dir, exist_ok=True)
    taxonomy_header = ";".join(ranks)
    with TemporaryDirectory(dir=outfolder) as workdir:
        text_path = os.path.join(workdir, "lineages.txt")
        for sample, entries in sample_counts.items():
            name = os.path.basename(sample)
            report_path = os.path.join(krona_dir, name + ".tsv")
            total = sum(count for _, count in entries)
            with open(report_path, "w", encoding="utf-8") as report:
                report.write(f"{taxonomy_header}\thits\tpercent\n")
                for lineage, count in sorted(entries, key=lambda entry: (-entry[1], entry[0])):
                    report.write(f"{lineage}\t{count}\t{100 * count / total:.2f}\n")
            with open(text_path, "w", encoding="utf-8") as text_file:
                for lineage, count in sorted(entries):
                    text_file.write(f"{count}\t" + lineage.replace(";", "\t") + "\n")

            chart_path = os.path.join(krona_dir, name + ".html")
            result = subprocess.run(
                [importer, "lineages.txt", "-n", name, "-o", chart_path],
                cwd=workdir, capture_output=True, text=True,
            )
            if result.returncode != 0:
                detail = result.stderr.strip() or result.stdout.strip()
                WriteLog("Warning", f"Could not generate Krona plot for {sample}: {detail}")
            else:
                WriteLog("INFO", f"Created Krona plot for {sample}: {chart_path}")

###################
def step5_graph():
    table_path = os.path.join(options.outputfolder, ProcessStep[4], "OUTPUT_std_type2.txt")
    make_krona_plots(table_path, os.path.join(options.outputfolder, ProcessStep[5]))

    return True

###################
def make_report():
    folder = options.outputfolder
    names = [sample_stem(sample) for sample in sampleorder]
    if len(set(names)) < len(names):  # e.g. BC01.fastq and BC01.fq in one run
        names = [os.path.basename(sample) for sample in sampleorder]

    parameters = [("Minimum number of residue matches (-m)", f"{options.residuemaches} bp"),
                  ("Minimum alignment block length (-b)", f"{options.blocklength} bp")]
    if 'minimap2' in report_data:
        parameters += [("minimap2 preset (-x)", options.preset),
                       ("Query bases loaded at once (-M)", options.minibatch),
                       ("Threads (-t)", str(options.threads))]
    parameters += [("Saved reads (--save-reads)", ", ".join(options.save_reads) or "none"),
                   ("MIrROR version", MYVERSION.split()[-1]),
                   ("MIrROR database", ", ".join(filter(None, [report_data['database'], report_data.get('index')]))),
                   ("minimap2 version", report_data.get('minimap2', "not used, because the input is PAF"))]

    path = os.path.join(folder, "MIrROR_report.html")
    try:
        _, *taxa = read_table(os.path.join(folder, ProcessStep[4], "OUTPUT_std_type2.txt"))
        write_report(path, {
            'title': options.report_title,
            'version': MYVERSION,
            'date': datetime.date.today().strftime("%b %d, %Y"),
            'warnings': report_data['warnings'],
            'samples': names,
            'groups': [(column, [sample_group(sample, level) for sample in sampleorder])
                       for level, column in enumerate(grouporder)],
            'sampleTable': read_table(os.path.join(folder, "read_statistics.tsv")),
            'groupTable': read_table(os.path.join(folder, "read_statistics_by_group.tsv")) if grouporder else [],
            'lengths': length_histograms([report_data['lengths'].get(sample) for sample in sampleorder]),
            'shortLimit': report_data['short_limit'],
            'ranks': ranks,
            'taxa': [(lineage, *map(int, counts)) for *counts, lineage in taxa],
            'command': list(map(shlex.quote, mycommand)),
            'parameters': parameters,
        })
    except (OSError, ValueError) as error:
        WriteLog("Warning", f"Could not write the HTML report: {error}")
    else:
        WriteLog("INFO", f"Created HTML report (open it in a web browser): {path}")

###################
def Proceeding(step):
    if( step == 1):
        WriteLog("INFO","[STEP 1] %s"%(ProcessStep[step]) )
        MakeFolder(step,False)
        return step1_Rawdata()

    elif( step == 2 ):
        exemapping = sum(
            1 for si in filepersample.values()
            if si[0]['format'] in ['FASTQ', 'FASTA']
        )
        if exemapping:
            WriteLog("INFO", "[STEP 2] %s" % ProcessStep[step])
            MakeFolder(step)
            return step2_Mapping(exemapping)
        else:
            WriteLog("INFO", "[STEP 2] %s skipping..." % ProcessStep[step])
        return True
    
    elif( step == 3 ):
        WriteLog("INFO","[STEP 3] %s"%(ProcessStep[step]) )
        MakeFolder(step)
        return step3_Annotation()

    elif( step == 4 ):
        WriteLog("INFO","[STEP 4] %s"%(ProcessStep[step]) )
        MakeFolder(step)
        return step4_Makeoutfile()

    elif( step == 5 ):
        WriteLog("INFO","[STEP 5] %s"%(ProcessStep[step]) )
        MakeFolder(step)
        return step5_graph() 

    return False

###################
def Main(l_options,l_args, l_command):
    global options, args, fplog, mycommand

    start = time.time()
    options = l_options
    args = l_args
    mycommand = l_command

    fplog = io.StringIO() # the result folder is created after the checks, so that a mistake leaves nothing behind

    if options.normalization:
        WriteLog("Warning", "-n/--Normalization is deprecated and was ignored. "
                 "Counts are NOT normalized, because the operon numbers in the MIrROR database "
                 "are not reliable copy numbers. This option will be removed in v1.3.")

    if not all([ConfirmInput_main(), check_samples(), check_mapping()]): # a list, to show all problems at once
        WriteLog("Error", "The analysis was not started. Correct the problem above and run MIrROR again")
        sys.exit(1)

    os.mkdir(options.outputfolder)
    fplogfile = MakeLogfile()
    checks = fplog.getvalue()
    fplog = open(fplogfile, "w", encoding="utf-8", buffering=1) # line by line, so that it can be followed
    fplog.write(checks)

    WriteLog("INFO",'MIrROR analysis Start')
    CurrentProcess = {1:'Input QC',2:'Read Mapping',3:'Taxonomic Classification',4:'Feature Table Construction'}

    if( options.krona ):
        CurrentProcess[5] = 'Visualization'

    for step, foldname in CurrentProcess.items():
        if( not Proceeding(step) ):
            WriteLog("Error","Error occurred during step %s"%(foldname))
            fplog.close()
            sys.exit(1)
    make_report()
    WriteLog("INFO",'MIrROR analysis Completed!')

    WriteLog("INFO", "\n%-26s : %s" % ("Total time used", duration(start)), True)
    fplog.close()
    print("\nMIrROR analysis log file is created : %s\n" % (fplogfile))
