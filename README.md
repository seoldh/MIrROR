# MIrROR: Microbial Identification using rRNA Operon Region
<img src="https://user-images.githubusercontent.com/31500750/100863170-817d0800-34d7-11eb-9928-8a19502762d0.png" height="180">

**Analysis tool for metataxonomics using the 16S-ITS-23S rRNA operon region.**</br>
With the advancement of long-read sequencing technologies, the field of metataxonomics has entered a new phase. Analyzing the 16S-ITS-23S rRNA operon region (~4,300 bp) for microbial (bacterial/archaeal) community profiling provides more taxonomic information than analyzing only partial 16S rRNA gene sequences using short-read sequencing, allowing for species-level analysis. MIrROR provides a curated database and analysis tool for metataxonomics using the 16S-ITS-23S rRNA operon region.

---

## 📢 What's new in v1.2

- **HTML report:** charts and tables of every run in one file
- **Read statistics:** unmapped, QC-failed, suspected chimeric and assigned reads per sample and group
- **Installation check:** `--test` analyzes a small example, without a database
- **Database download:** one command (`--download-db`)
- **Release 02 cut to your primers:** maps 1.6–3.5 times faster than full length, with about half the memory
- **Suspected chimeric reads:** set aside in a separate file
- **Read counts:** each read is counted once, so abundances can differ slightly from v1.1
- **Saved reads:** unmapped, QC-failed or assigned reads in separate files (`--save-reads`)
- **Folders as input:** for example, the barcode folders of MinKNOW
- **Shorter command:** `MIrROR` (`MIrROR.py` still works)
- **`-n` is deprecated:** no effect, will be removed in v1.3
- **`-S` and `-V` are removed:** stacked bar plots are now in the HTML report

## 📢 Database Update: MIrROR release 02 (2026)

The **MIrROR release 02** database has been published in *Scientific Data*.
- Built from **1,690,470 genomes** (1,674,514 bacterial + 15,956 archaeal) from NCBI
- Final curated dataset: **476,579 sequences**, **249,907 genomes**, **29,051 species**
- **Archaeal genomes included** for the first time
- Taxonomic reclassification using **GTDB R220**

---

## Quick Start

```bash
# Install (conda works the same way)
mamba create -n MIrROR -c conda-forge -c bioconda python minimap2
mamba activate MIrROR
git clone https://github.com/seoldh/MIrROR.git
cd MIrROR

# Check the installation with a small example (a few seconds)
./MIrROR --test

# Download release 02, cut to the primers of the sample data
./MIrROR -d DBDIR --download-db r02-27F-2241R

# Analyze a sample (about 15 minutes with 4 threads, faster with more: -t 16)
./MIrROR -d DBDIR -o result_BC01 sample_data/BC01.fastq
```

Then open `result_BC01/MIrROR_report.html` in a web browser. For your own data, [choose the database for your primers](#choose-the-database-for-your-primers).

---

## 16S-ITS-23S rRNA operon Database

| Release | Sequences | Genomes | Species | Taxonomy | Region | Download |
|---------|-----------|---------|---------|----------|--------|----------|
| r01 ([Seol et al. 2022](https://doi.org/10.1128/spectrum.02017-21)) | 97,781 | 43,653 | 9,485 | GTDB R89 | 27F–2241R | [GitHub](https://github.com/seoldh/MIrROR/releases/tag/db-r01) |
| **r02** (recommended, [Lee et al. 2026](https://doi.org/10.1038/s41597-026-06729-y)) | **476,579** | **249,907** | **29,051** | **GTDB R220** | full-length 16S-ITS-23S | [GitHub](https://github.com/seoldh/MIrROR/releases/tag/db-r02) (cut to primers), [Zenodo](https://doi.org/10.5281/zenodo.17639192) (full-length) |

### Choose the database for your primers

⚠️ **Since release 02, the sequences run from the start of the 16S to the end of the 23S rRNA gene (without 5S), so they have to be cut to the region between your primers.** Versions for three primer sets are ready to download:

| Primer set | Forward primer | Reverse primer | Target | `--download-db` |
|------------|----------------|----------------|--------|-----------------|
| **#4** (519F–2428R) | `CAGCMGCCGCGGTAA` | `CCRAMCTGTCTCACGACG` | Bacteria + Archaea | `r02-519F-2428R` |
| **#5** (341F–2241R) | `CCTACGGGNBGCWSCAG` | `ACCRCCCCAGTHRAACT` | Bacteria | `r02-341F-2241R` |
| 27F–2241R | `AGRGTTYGATYHTGGCTCAG` | `ACCRCCCCAGTHRAACT` | Bacteria | `r02-27F-2241R` |

Sets #4 and #5 are recommended based on the *in silico* analysis in Lee et al. (2026): #4 has the best archaeal coverage (75.78%) and #5 the highest bacterial coverage (98.81%). 27F–2241R was used in release 01 studies. No primer set amplifies all taxa equally well, so check the coverage of your taxa of interest with the [MIrROR Primer Checker](https://github.com/jisoll/MirrorPrimerChecker) before you plan an experiment.

```bash
./MIrROR -d DBDIR --download-db r02-341F-2241R
```

The download is up to 140 MB. Building the index takes about 1 minute, 5 GB of memory and 2.3 GB of disk space. If the download stops, run the command again to continue it. Use a separate directory for each database.

Release 01 does not have to be cut, because it contains only the region 27F–2241R. Download it with `--download-db r01` (0.9 GB).

### Cut release 02 to other primers

For other primers, cut the full-length sequences yourself with [QIIME 2](https://qiime2.org) 2026.7 or later. The three versions above were made in the same way. After the download (2.4 GB), this takes about 35 minutes, 6 GB of memory and 10 GB of disk space.

```bash
# 1. Download the full-length sequences and the taxonomy table
./MIrROR -d DBDIR --download-db r02-fasta

# 2. Import the sequences and their species names into QIIME 2
awk -F'|' '/^>/ {print substr($0, 2) "\t" $4}' DBDIR/MIrROR_r02.fa > species.tsv
qiime tools import --type 'FeatureData[Sequence]' \
  --input-path DBDIR/MIrROR_r02.fa \
  --output-path MIrROR_r02.qza
qiime tools import --type 'FeatureData[Taxonomy]' \
  --input-format HeaderlessTSVTaxonomyFormat \
  --input-path species.tsv \
  --output-path species.qza

# 3. Keep only the region between your primers (here: primer set #5)
qiime feature-classifier extract-reads \
  --i-sequences MIrROR_r02.qza \
  --p-f-primer CCTACGGGNBGCWSCAG \
  --p-r-primer ACCRCCCCAGTHRAACT \
  --p-n-jobs 4 \
  --o-reads trimmed.qza \
  --o-read-extraction-stats trimmed_stats.qza

# 4. Keep each sequence once per species
qiime rescript dereplicate \
  --i-sequences trimmed.qza \
  --i-taxa species.qza \
  --p-mode uniq \
  --p-threads 4 \
  --o-dereplicated-sequences unique.qza \
  --o-dereplicated-taxa unique_species.qza

# 5. Export the sequences and build the index (minimap2 is in the environment MIrROR)
qiime tools export --input-path unique.qza --output-path unique
minimap2 -d DBDIR/MIrROR_r02_341F-2241R.mmi unique/dna-sequences.fasta
```

For 27F–2241R, we cut only behind 2241R (`--p-f-primer N`), because release 02 begins just a few bases before the 27F site.

---

## Dependencies
| Dependency | Purpose | Install |
|------------|---------|---------|
| Python 3.7 or later | Core workflow, including read statistics and the HTML report | `mamba install -c conda-forge python` |
| [Minimap2](https://github.com/lh3/minimap2) | Read mapping for FASTA/FASTQ and building the database index | `mamba install -c conda-forge -c bioconda minimap2` |
| [KronaTools](https://github.com/marbl/Krona) | Optional Krona plots (`-K`) | `mamba install -c conda-forge -c bioconda krona` |

## Usage
```
usage: MIrROR [options] (-d DBDIR) INPUTFILE
       MIrROR --download-db NAME (-d DBDIR)
       MIrROR --test

Input:
  INPUTFILE             FASTA/FASTQ/PAF file(s), folder(s) of reads or a sample list [required]

Main options:
  -d, --db_dir DBDIR    directory containing MIrROR database [required]
  -o, --output_dir OUTDIR
                        specify directory to output files (default: ./Result)
  -t, --threads INT     number of threads (default: 4)

Database download:
  --download-db NAME    download a database to DBDIR, check it, describe it and exit. NAME is one of:
                        r02-519F-2428R  release 02 cut to 519F-2428R (0.1 GB)
                        r02-341F-2241R  release 02 cut to 341F-2241R (0.1 GB)
                        r02-27F-2241R   release 02 cut to 27F-2241R (0.1 GB)
                        r02-fasta       release 02 uncut, for other primers (2.4 GB)
                        r01             release 01 (0.9 GB)

Mapping options:
  -x, --preset STR      preset options to optimize alignment for different platforms.
                        map-pb/map-hifi/map-ont - CLR/HiFi/Nanopore (default: map-ont)
  -M, --minibatch NUM   number of query bases loaded to memory at once. K/M/G suffix accepted. (default: 500M)

Threshold options:
  -m, --residuematches INT
                        minimum number of residue matches (default: 2500)
  -b, --blocklength INT
                        minimum alignment block length (default: 3500)
  -n, --Normalization   deprecated: has no effect and will be removed in v1.3

Output options:
  --save-reads LIST     write these reads to separate files: unmapped, qc_failed, assigned (comma-separated; default:
                        none)
  --report-title TEXT   title of the HTML report (default: MIrROR report)

Visualization options:
  -K, --Krona           create a Krona plot (requires KronaTools)

Others:
  --test                check the installation with a small built-in example, without a database (output directory:
                        ./MIrROR_test)
  -h, --help            show this help message and exit
  -v, --version         show program's version number and exit
```

### Input

MIrROR accepts FASTA and FASTQ files (also `.gz`), PAF files, folders and sample lists. A folder counts as one sample, so you can use the barcode folders of MinKNOW:

```bash
./MIrROR -d DBDIR fastq_pass/barcode*
```

16S-ITS-23S rRNA operon reads are usually longer than 3,500 bp. Reads shorter than 3,000 bp rarely pass the default thresholds, so remove them first, for example with chopper or NanoFilt.

PAF files are not mapped again. They need only Python and the taxonomy table of the release that they were mapped to (release 02 for the files in `sample_data`).

**Sample list** (tab-delimited or CSV). The first column is a file or a folder, relative to the list. The other columns are your groups and are optional:
```
Sample         Status      Smoke
BC01.fastq     Healthy     smoker
BC02.fastq     Healthy     non-smoker
BC03.paf       Sick        smoker
BC04.paf       Sick        non-smoker
```

### Output

| File | Description |
|------|-------------|
| `MIrROR_report.html` | HTML report with charts and tables |
| `read_statistics.tsv`, `read_statistics_by_group.tsv` | read counts of each sample and of each group |
| `FeatureTable/OUTPUT_std.txt` | abundance table (standard) |
| `FeatureTable/OUTPUT_mpa.txt` | abundance table (MetaPhlAn-style) |
| `FeatureTable/OUTPUT_std_type2.txt` | abundance table (for Krona) |
| `Classification/SAMPLE.txt` | per-sample classification |
| `ReadMapping/SAMPLE_minimap.paf` | minimap2 alignment |
| `Reads/SAMPLE_suspected_chimeric.fastq` | suspected chimeric reads |
| `Reads/SAMPLE_unmapped.fastq`, `SAMPLE_qc_failed.fastq`, `SAMPLE_assigned.fastq` | reads with these outcomes, only with `--save-reads` |
| `Visualization/krona/SAMPLE.html` | interactive Krona chart (`-K`) |
| `OUTDIR.log` | run log |

The HTML report shows your command, including the paths. Keep this in mind when you share it.

#### Read statistics

Every input read has exactly one of five outcomes (in bold). Each count is followed by its percentage of `total_reads`.

| Column | Meaning |
|--------|---------|
| `total_reads` | reads in the FASTA/FASTQ file |
| `min_read_length`, `median_read_length` | shortest and median length of the input reads (bp) |
| **`unmapped_reads`** | no alignment to the database |
| `mapped_reads` | sum of the four outcomes below |
| **`suspected_chimeric_reads`** | parts of the read map to different species |
| **`qc_failed_reads`** | no alignment meets both `-m` and `-b` |
| `qc_failed_m_only_reads`, `qc_failed_b_only_reads`, `qc_failed_both_reads` | QC-failed reads, split by the reason: the longest alignment has too few residue matches (`-m`), is too short (`-b`), or both |
| **`qc_pass_unassigned_reads`** | an alignment meets both thresholds, but its target is missing from the taxonomy table |
| **`assigned_reads`** | taxonomically assigned and counted in the feature tables |

PAF files contain neither unmapped reads nor sequences. For them, `total_reads`, `unmapped_reads`, the read lengths and all percentages are `NA`, and no reads can be saved.

#### Suspected chimeric reads

A read is set aside when two or more parts of it, each aligned over at least 500 bp, map to different species. It is not counted in the feature tables, but saved to `Reads/` so that you can re-evaluate it. A chimera of closely related species can align as a single piece and is then not detected.

#### Saved reads

`--save-reads unmapped,qc_failed,assigned` saves the reads with one or more of these outcomes. The header of each assigned read ends with `species=NAME`, so you can extract all reads of one species, for example with [SeqKit](https://bioinf.shenwei.me/seqkit/):

```bash
seqkit grep -n -r -p 'species=Bacteroides_fragilis$' Reads/*_assigned.fastq > Bacteroides_fragilis.fastq
```

#### Feature table example

```
#Name                                                                             BC01  BC02
d__Bacteria;p__Bacillota_A;c__Clostridia;...;s__Faecalibacterium_prausnitzii      25    24
```

---

## Citing MIrROR

If you use MIrROR in your research, **please cite both papers**:

**MIrROR tool and release 01:**
> Seol D, Lim JS, Sung S, Lee YH, Jeong M, Cho S, Kwak W, Kim H.  
> **Microbial Identification Using rRNA Operon Region: Database and Tool for Metataxonomics with Long-Read Sequence.**  
> *Microbiology Spectrum*, 10(2): e02017-21 (2022). https://doi.org/10.1128/spectrum.02017-21
 
**MIrROR release 02:**
> Lee J, Hong J, Seol D, Lee W, Lee J, Kim G, Cho S, Kim H.  
> **MIrROR release 02: Expanded and refined 16S-ITS-23S rRNA operon dataset.**  
> *Scientific Data*, 13: 714 (2026). https://doi.org/10.1038/s41597-026-06729-y
