# MADaM user manual

MADaM (*Multiplexed Amplicon Data Miner*) identifies, without supervision, the
**true sequences** (alleles) of each individual of a pooled amplicon
sequencing run, and discards the artefacts: PCR and sequencing errors,
chimeras, contaminants. It does not assemble the reads: it classifies them,
which makes it well suited to highly polymorphic loci (MHC/HLA...).

This manual explains how to install MADaM, prepare the data, configure and run
an analysis, and read the results. The algorithm itself is described in
[algorithm.md](algorithm.md).

- [1. Installation](#1-installation)
- [2. Input data](#2-input-data)
- [3. Configuration file](#3-configuration-file)
- [4. Running MADaM](#4-running-madam)
- [5. Results](#5-results)
- [6. Examples](#6-examples)
- [7. Performance](#7-performance)
- [8. Troubleshooting and caveats](#8-troubleshooting-and-caveats)
- [9. Benchmark on simulated data](#9-benchmark-on-simulated-data)
- [10. Changes from the previous version](#10-changes-from-the-previous-version)

---

## 1. Installation

MADaM needs Python ≥ 3.9 and two external programs on the `PATH`:

| Program | Used for | Debian/Ubuntu | conda (bioconda) |
|---|---|---|---|
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | alignment of each sample's variants | `apt install mafft` | `conda install -c bioconda mafft` |
| [BLAST+](https://blast.ncbi.nlm.nih.gov/) (`blastn`, `makeblastdb`) | BLAST filter (optional) | `apt install ncbi-blast+` | `conda install -c bioconda blast` |

### 1.1 With pip (from the sources)

```bash
git clone <repository url> madam && cd madam
python3 -m venv .venv && . .venv/bin/activate     # recommended
pip install .
madam --version
```

This installs two commands: `madam` (the analysis) and `madam-benchmark` (the
simulator, section 9). `python -m madam` is equivalent to `madam`.

Without installing, MADaM can also be run from the sources:
`PYTHONPATH=src python3 -m madam ...`.

For development (tests, linter): `pip install -e ".[dev]"`, then `pytest`
and `ruff check src tests`.

### 1.2 With Docker

The image contains MADaM, MAFFT and BLAST+.

```bash
docker build -t madam .                          # or: docker pull ghcr.io/<owner>/<repository>
docker run --rm madam --help
```

The container works in `/data`: mount the folder holding your configuration
and data there, and run the container with your user id so that the results
belong to you:

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/data" madam -a classify -c my_project.ini -v
```

All the paths given on the command line and in the configuration must be
**relative to the mounted folder** (or absolute paths inside the container).
A convenient alias:

```bash
alias madam='docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/data" madam'
```

---

## 2. Input data

A MADaM project analyses one locus (one amplicon), possibly sequenced in
several runs. Each run comes with:

### 2.1 Raw reads (FASTA)

All the reads of the run, tags and primers included, in a FASTA file
(multi-line sequences accepted). Headers are not used. Identical reads are
dereplicated when loading.

### 2.2 Samples' metadata (delimited text)

One line per sample, with a header. Mandatory column: `sample_name`. The
other columns are free; those named in the `MID_pattern` (section 3) are used
to recognise the reads of each sample. Example (`;` separated, the default):

```
sample_name;tag_f;primer_f;tag_r;primer_r;gene;species;population;ploidy
F1;CGTCGCT;AGGATCCCCGCAGAGGATTTCGTGTACCA;CGTGCTA;TCCTGCAGGACGCTCACCTCTCCGCTGCA;HLA-DQB;Homo sapiens;Berberes;2
```

- Tags and primers are written 5'→3' as ordered; IUPAC ambiguity codes
  (`R`, `Y`, `N`...) are allowed.
- `population` is copied to the results.
- `ploidy` (optional) bounds the number of true sequences of each sample
  (see [Phase] in section 3).

### 2.3 Reference sequence(s) (FASTA, optional)

Used by the BLAST filter to discard contaminants: a variant is kept if it has
at least one hit against these sequences. Give one or several sequences of
the locus (see the caveat on divergent alleles in section 8).

### 2.4 Mask file (optional)

Used by the Markov filter to discard sequences of a paralogous locus (ex:
HLA-DQB2 in a DQB1 project). Tab separated, with a header; first column: label,
second column: sequence (gaps allowed). The label of the project's sequences
must be the **project name**:

```
group	sequence
DQB1	AGGATTTCGTGTACCAGTTTAAGGCCATGTGCTACTTCACCAACGGG...
DQB2	AGGATTTCGTGCTCCAGTTTAAGGGCATGTGCTACTTCACCAACGGG...
```

---

## 3. Configuration file

An INI file, one per project. Lines starting with `#` are comments. Relative
paths are relative to the **directory from which MADaM is run**.

```ini
[General]
project_name = DQB1
database = databases/MWE.db
reference_sequences = MWE/DQB1/reference_sequences/DQB_ref_seq.fasta
MID_pattern = tag_f-primer_f-read-*primer_r-*tag_r
fragment_size = -1
n_jobs = 4

[Filters]
T1_Galan = 50
size_min = 200
size_max = 400
BLAST_eValue = 1e-10
mask_sequences = MWE/DQB1/masks/DQB1_mask.txt

[Features]
max_var = 10

[t-SNE]
perplexities = 30,40,50
nb_reps = 5

[Clustering]
threshold = 0.05
epsilons = 0.1,10,0.1

[Phase]
ploidy = 2
min_extra_support = 0.2
```

| Section | Option | Default | Description |
|---|---|---|---|
| General | `project_name` | *required* | Name of the project: key of the data in the database, prefix of the outputs, label of the Markov filter. |
| | `database` | *required* | SQLite file (created if needed). Several projects can share it. |
| | `reference_sequences` | empty | FASTA of the reference(s) of the BLAST filter. |
| | `MID_pattern` | *required for `load`* | Structure of the reads: dash-separated metadata columns, `read` for the insert, `*` before a column to use its reverse complement. Ex: `tag_f-primer_f-read-*primer_r-*tag_r`. |
| | `fragment_size` | -1 | Size (bp) of the fragments ("kmers") the aligned sequences are cut into, for long reads; -1: no cutting. The actual size is adjusted so that all fragments of a sample have about the same size. |
| | `n_jobs` | 1 | Number of parallel jobs (alignments, BLAST, t-SNE). Overridden by `-j`. |
| | `replicates_file` | empty | Not used by this version (kept for compatibility). |
| Filters | `T1_Galan` | -1 | A sample is classified only if it has **more than** `T1_Galan` reads passing the filters ([Galan et al. 2010](https://doi.org/10.1186/1471-2164-11-296)). |
| | `size_min`, `size_max` | -1 | Bounds of the length of the trimmed sequences; -1: no bound. |
| | `BLAST_eValue` | -1 | Maximal e-value of the BLAST filter; -1: filter disabled. |
| | `mask_sequences` | empty | Mask file of the Markov filter; empty or -1: filter disabled. |
| Features | `max_var` | *required* | Number of most frequent kmers described (and classified) per sample and position. Higher: more candidates, slower. |
| t-SNE | `perplexities` | *required* | Comma-separated perplexities; one embedding is kept per value. A perplexity must be lower than the number of kmers (otherwise it is skipped). |
| | `nb_reps` | *required* | Number of t-SNE runs per perplexity; the one with the lowest Kullback-Leibler divergence is kept. |
| | `seed` | random | Seed of the t-SNE, for reproducible runs. When absent, a random seed is drawn and written in the logs. Overridden by `--seed`. |
| Clustering | `threshold` | *required* | Minimal mean frequency of a DBSCAN cluster for its kmers to be voted "true sequence". |
| | `epsilons` | *required* | `min,max,step` of the DBSCAN neighbourhood radius (in t-SNE units). |
| Phase | `ploidy` | -1 | Default maximal number of true sequences per sample, when the metadata have no `ploidy` column; -1: deduced from the data. |
| | `min_extra_support` | 0.2 | Only for ploidy > 2: minimal share of the linking reads needed to create an extra haplotype. |

---

## 4. Running MADaM

```
madam -a ACTION -c CONFIGURATION [options]
```

| Action | What it does | Needs |
|---|---|---|
| `load` | Loads a run (metadata + reads) and pre-processes it: assignment of the reads to the samples, trimming of tags and primers, size/BLAST/Markov filters, alignment of each sample, cutting into kmers. Re-loading a run replaces it. | `-f`, `-m`, `-r` |
| `extract` | Computes the features of the kmers of all the runs of the project. | loaded runs |
| `embed` | t-SNE of the features. | `extract` |
| `cluster` | DBSCAN on the embeddings and Otsu thresholding: predicts which kmers are true sequences. | `embed` |
| `phase` | Reassembles the true sequences of each sample from its predicted kmers and exports them. | `cluster` |
| `classify` | `extract`, `embed`, `cluster` and `phase` in a row. | loaded runs |

| Option | Description |
|---|---|
| `-c, --conf` | Configuration file (required). |
| `-f, --fasta` | Reads of the run (`load`). |
| `-m, --metadata` | Samples' metadata of the run (`load`). |
| `-r, --run` | Run number (`load`), an integer. |
| `-s, --separator` | Column delimiter of the metadata (default `;`; use `-s $'\t'` for tabs). |
| `-j, --jobs` | Number of parallel jobs. |
| `--seed` | Seed of the t-SNE. |
| `-v, --verbose` | Print the logs and progress bars. |
| `--version`, `-h` | Version, help. |

Typical analysis of a locus sequenced in 3 runs:

```bash
madam -a load -c DQB1.ini -f run1.fasta -m run1.csv -r 1 -j 4 -v
madam -a load -c DQB1.ini -f run2.fasta -m run2.csv -r 2 -j 4 -v
madam -a load -c DQB1.ini -f run3.fasta -m run3.csv -r 3 -j 4 -v
madam -a classify -c DQB1.ini -j 4 -v
```

Each step reads its inputs from the database and replaces its previous
outputs, so a step can be re-run alone, ex: a new t-SNE and clustering
(section 8) with `madam -a embed ...`, then `cluster`, then `phase`. Note that
after re-loading a run, `classify` must be re-run.

---

## 5. Results

Everything is written in the directory MADaM is run from:

| Path | Content |
|---|---|
| `<project_name>.logs` | Log of all the runs (UTC timestamps): numbers of reads/variants kept by each step, t-SNE seed, Otsu threshold, phasing warnings. |
| `<database>` | SQLite database with all the intermediate data (schema in [algorithm.md](algorithm.md#2-data-model)). |
| `<project_name>_res/<project_name>_true-sequences-results.txt` | Summary: one line per true sequence. |
| `<project_name>_res/fasta/<sample_name>_id-<id_sample>.fas` | True sequences of each sample. |
| `<project_name>_res/*.pdf` | Diagnostic plots. |

### 5.1 Summary table

Tab separated, one line per true sequence (TS) of each sample:

| Column | Meaning |
|---|---|
| `id_sample`, `sample_name`, `population`, `id_run` | Sample (identifier in the database, name and population from the metadata, run). |
| `ploidy` | Ploidy from the metadata (-1 if absent). |
| `n_TS` | Number of true sequences of the sample. |
| `n_pos_no_valid` | Number of kmer positions where no kmer was predicted as true: the most frequent kmer was used. |
| `n_pos_multi_valid` | Number of positions with 2 or more true kmers (heterozygous positions). |
| `n_pos_over_ploidy` | Number of positions with more true kmers than the ploidy (only the most frequent ones were used): possible artefacts or contamination. |
| `n_pos_unlinked` | Number of heterozygous positions not linked to the previous ones by any read: their phase is arbitrary. |
| `phase_conf` | Lowest share, over the phased positions, of the linking reads consistent with the chosen phase (1: no read contradicts it). |
| `score` | Share of the informative reads supporting this TS. |
| `rel_score` | `score` relative to the best TS of the sample (1 for the first one). |
| `sequence` | The true sequence, without gaps. |

With `fragment_size = -1` (short amplicons) there is one position per sample:
`n_pos_*` are 0 and `phase_conf` is 1. For long reads, check `n_pos_no_valid`,
`n_pos_over_ploidy` and `phase_conf` before trusting a sequence.

### 5.2 FASTA files

One file per sample with at least one TS. The headers carry the same
information as the summary, ex:

```
>SEQ-1_[sample_id=12]_[score=0.61]_[rel_score=1.0]_[n_pos_no_valid=0]_..._[phase_conf=1.0]
```

### 5.3 Plots

| File | Content |
|---|---|
| `<project>_tSNE_perp-<p>.pdf` | Kmers in the t-SNE space (perplexity `p`), colored by frequency. |
| `tSNE_perp<p>_proba_<project>.pdf` | Same, colored by the cumulative DBSCAN votes. |
| `proba_hist_<project>.pdf` | Histogram of the scores (0-100); solid line: Otsu threshold, dotted lines: the scores on both sides of it. |
| `tSNE_perp<p>_thresholded_<project>.pdf` | Same embedding, predicted true sequences in green, artefacts in red. |

A good classification shows well separated clusters in the t-SNE plots and a
bimodal histogram (artefacts near 0, true sequences near 100).

---

## 6. Examples

### 6.1 Synthetic example (quick start, ~30 s)

`examples/synthetic/`: 12 diploid individuals, a 150 bp amplicon, 4 alleles
(`truth.tsv` gives the true genotypes; `make_dataset.py` regenerates the data).

```bash
cd examples/synthetic
madam -a load -c synthetic.ini -f reads.fasta -m samples.csv -r 1 -v
madam -a classify -c synthetic.ini -v
cut -f2,13 synthetic_res/synthetic_true-sequences-results.txt
```

### 6.2 HLA minimum working example (MWE)

`MWE/`: exon 2 of HLA-DQA1 and HLA-DQB1, 3 runs of 454 sequencing each (see
`MWE/readme.md`). From the root of the repository:

```bash
bash MWE/DQB1/DQB1_pipeline.sh -j 4
```

### 6.3 Long reads: lizards' mitochondrial genomes

`lizards/`: long reads already aligned, one FASTA file per individual, so the
loading step is replaced by a custom loader (`lizards/modules/custom.py`) that
writes the reads directly as aligned variants; they are then cut into kmers of
100, 300 or 1000 bp (one configuration per size in `lizards/conf/`).

```bash
cd lizards
python3 madam_lizards.py -c conf/lizards_frag2_kmer300.ini -r reads/frag2 -j 4 -v
```

This is also the template to follow for data that do not fit the `load`
step: write the variants (with `aligned_seq` and the three filter flags set to
1) into the database, then call `madam.kmers.split_into_kmers` and the
classification functions (see `lizards/madam_lizards.py`).

---

## 7. Performance

- Use `-j`/`n_jobs`: the alignments (one MAFFT per sample), the BLAST (queries
  split into chunks) and the t-SNE runs (`perplexities` × `nb_reps`) are run in
  parallel. The results do not depend on `n_jobs`.
- The t-SNE dominates the classification time: it grows with the number of
  kmers (≈ samples × positions × `max_var`), `nb_reps` and the number of
  perplexities.
- The DBSCAN step runs once per epsilon and per perplexity: a coarser
  `epsilons` step is faster.
- On the DQB1 MWE run 1 (326 k reads, 418 samples) the whole analysis takes a
  few minutes (see the measurements in `KNOWLEDGE_BASE.md`).

---

## 8. Troubleshooting and caveats

**A true allele is missing / rejected by the BLAST filter.** `blastn` is run
with its default task (megablast), which needs a 28 bp exact match with a
reference. Alleles that differ from the reference at many positions may have
no hit. Put several divergent alleles in `reference_sequences`, or disable the
filter (`BLAST_eValue = -1`) and rely on the size/Markov filters.

**The classification looks wrong (a cluster of true sequences predicted as
artefacts).** The t-SNE is stochastic. Look at the plots
(`proba_hist_*.pdf`: the scores should be bimodal) and re-run the embedding
and the clustering with another seed:
`madam -a embed -c X.ini --seed 42 && madam -a cluster -c X.ini && madam -a phase -c X.ini`.
To reproduce a run, use the seed written in the logs.

**"Perplexity N skipped".** The perplexity must be lower than the number of
kmers: lower it for small datasets.

**Samples absent from the results.** Check the logs: a sample needs more than
`T1_Galan` reads passing the filters, and its reads must match its pattern
(tags/primers, `MID_pattern`, reverse complements `*`). Reads matching the
patterns of several samples go to the first sample (lowest id).

**Many sequences per sample / `n_pos_over_ploidy` > 0.** Give the ploidy
(metadata column or `[Phase] ploidy`), and check `threshold`.

**`madam: configuration error`.** A mandatory option is missing or the file
does not exist; the message names it.

**Docker: permission denied / files owned by root.** Run the container with
`-u "$(id -u):$(id -g)"` and mount a folder you own.

**Sequences are in lower case in the database.** MAFFT writes lower case
nucleotides; the exported sequences keep MAFFT's case.

---

## 9. Benchmark on simulated data

`madam-benchmark` simulates a population (random alleles, heterozygosity,
ploidy), a PCR (substitution/deletion errors, chimeras) on each individual,
classifies the reads with MADaM and scores the predictions (precision and
recall of the kmers predicted as true, proportion of exactly recovered
genotypes):

```bash
madam-benchmark -l 300 -n 10 -d 0.05 -N 50 -C 10 -e 1e-4 -c 1e-2 -r 1 -t test1 -j 4
cat stress_test_test1_res/stress_test_test1_results.txt
```

See `madam-benchmark --help` for the parameters. The simulation uses its own
fixed MADaM parameters (frequency threshold 0.01, perplexities 30/40/50,
`max_var` 10).

---

## 10. Changes from the previous version

For users of the previous scripts (`python3 madam.py ...`):

- The command is now `madam` (or `python -m madam`); the options are the same.
  The `evaluate` and `export` actions no longer exist: the export is done by
  `phase` (and `classify`). New actions/options: `extract`, `phase`, `-j`,
  `--seed`, `--version`.
- Configuration: `fragment_size` is now optional (default -1, so the MWE
  configurations work as they are); new optional options `n_jobs` and
  `[t-SNE] seed`; `mask_sequences = -1` disables the Markov filter.
- Several runs can be loaded in the same database (it failed before), and
  re-loading a run replaces it instead of duplicating its variants.
- Results are identical to the previous version for the deterministic steps,
  except for the ordering of kmers of equal counts, which was random before
  (it depended on Python's hash seed) and is now deterministic. See
  `KNOWLEDGE_BASE.md` for the details.
- The summary table's `id_run` column now holds the run number.
- Existing databases are compatible: the new indexes are added at the first
  connection.
