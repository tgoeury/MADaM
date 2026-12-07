# How MADaM works

This document describes the algorithm of MADaM, its data model and the code
that implements it. How to install and run it is explained in
[user_manual.md](user_manual.md).

- [1. Overview](#1-overview)
- [2. Data model](#2-data-model)
- [3. Pre-processing (`load`)](#3-pre-processing-load)
- [4. Features (`extract`)](#4-features-extract)
- [5. Embedding (`embed`)](#5-embedding-embed)
- [6. Classification (`cluster`)](#6-classification-cluster)
- [7. Phasing and export (`phase`)](#7-phasing-and-export-phase)
- [8. Determinism and reproducibility](#8-determinism-and-reproducibility)
- [9. Code map](#9-code-map)
- [10. Known particularities kept from the original implementation](#10-known-particularities-kept-from-the-original-implementation)

---

## 1. Overview

In a multiplexed amplicon sequencing run, each individual (sample) is
identified by tags. Its reads are a mixture of its true sequences (TS: one per
allele) and of artefacts: PCR and sequencing errors (rare variants close to a
TS), chimeras (recombinations of two TS), contaminants and paralogs. Classical
approaches use frequency thresholds that are hard to set for all samples at
once.

MADaM's idea is that, within a sample, a TS **explains** the other reads: once
the true sequences are known, the remaining reads differ from them at few,
scattered positions (errors) or are combinations of them (chimeras), whereas
an artefact taken as a TS explains little. For each sample, the most frequent
sequences are added one by one to a set of candidate TS, and the
**residuals** of the other reads (positions not explained by any candidate)
are measured after each addition. The frequency of a sequence and the
statistics of the residuals form its features. All the sequences of all the
samples of a project are then projected together with t-SNE, where true
sequences and artefacts form different groups; DBSCAN finds these groups and
Otsu's method separates the "true" from the "artefact" scores. No labelled
data are needed: the method is unsupervised.

For long sequences, the aligned reads are cut into fragments (**kmers**),
classified independently, then reassembled into haplotypes with the reads
that link them (**phasing**).

```
reads.fasta + samples.csv
   │  load: assignment to the samples, trimming      ─┐
   │        size / BLAST / Markov filters             │ per run
   │        MAFFT alignment per sample                │ (madam -a load)
   │        cutting into kmers                       ─┘
   ▼
kmers ──extract──► features ──embed──► t-SNE ──cluster──► DBSCAN votes + Otsu
                                                            │
                                     phase: haplotypes ◄────┘
                                            FASTA + summary table
```

Every step reads its input from a SQLite database and writes its output to it,
so that the steps can be run (and re-run) separately.

---

## 2. Data model

One database can hold several projects (column `project_name`) and several
runs per project (`id_run`). Tables (`src/madam/db.py`):

| Table | One row per | Main columns |
|---|---|---|
| `samples` | (sample, attribute) — long format | `id_sample`, `sample_name`, `project_name`, `id_run`, `src`, `key`, `item`. The metadata columns (`tag_f`, `primer_f`, `population`, `ploidy`...) and, after the phasing, the results (`n_TS`, `seq_TS_<n>`, `score_TS_<n>`, `rel_score_TS_<n>`, `n_pos_*`, `phase_conf`). |
| `sequences` | unique raw read of a run | `raw_sequence`, `n_obs` (number of identical reads). |
| `variants` | unique trimmed read of a sample | `id_sequence`, `id_sample`, `n_obs`, `trimmed_seq`, `aligned_seq`, `size_filter`, `blast_filter`, `markov_filter` (1: kept, 0: filtered). |
| `kmers` | unique fragment of a sample at a position | `id_kmer`, `id_sample`, `pos_kmer`, `n_frags`, `n_obs` (sum of the variants' `n_obs`), `aligned_seq`. |
| `kmers_seq` | (variant, position) | links a variant (`id_sequence`) to the kmer it carries at each position (`id_kmer`): the information used by the phasing. |
| `assign_stats` | kmer | the features (`frequency`, `sd_byCol`, `sd_byRow`, `delta_sd_byCol`, `delta_sd_byRow`, `mean_byCol`, `mean_byRow`, `delta_mean_byCol`, `delta_mean_byRow`), the score (`proba`, 0-100) and the prediction (`pred`: 1 true, 0 artefact, -1 not classified). |
| `tSNE_statistics` | (embedding, parameter) | `tSNE_id`, `key`, `value`: parameters of each kept t-SNE (`perplexity`, `random_state`...). |
| `tSNE_results` | (embedding, kmer) | `tSNE_id`, `id_sequence` (an `id_kmer`), `axis1`, `axis2`. |
| `projects`, `replicates` | — | kept for compatibility (not used by the pipeline). |

Indexes on the columns used by the queries are created at every connection
(so databases from older versions benefit from them too).

---

## 3. Pre-processing (`load`)

`madam -a load` = `loading.load_raw_data` then `preprocessing.filter_and_align`.

### 3.1 Loading

- **Metadata** (`loading.load_metadata`): the table is read with pandas and
  stored in long format in `samples`, one row per (sample, column). Each
  sample gets a new `id_sample` (database-wide maximum + 1). The previous
  metadata of the same project, run and file are replaced.
- **Reads** (`loading.load_reads`): the reads are dereplicated (counted) and
  stored in `sequences`, in order of first appearance.

### 3.2 Assignment and trimming

`assignment.assign_and_trim`. For each sample, a regular expression is built
from the `MID_pattern` of the configuration and the sample's metadata:

- each element of the pattern is replaced by the value of the sample's
  column; `*column` takes the reverse complement;
- `read` becomes `[ATCGN-]*`, the insert to keep;
- IUPAC codes become character classes (`R` → `(A|G)`, `N` → `.`...);
- the expression is anchored at the start of the read (`re.match`).

The samples are processed by increasing `id_sample`; a read is assigned to the
**first** sample whose expression matches it and is no longer available to
the others. The tags and primers are removed (the read is split on the part
of the expression before the insert, anchored at the start, then on the part
after it, anchored at the end), and the
identical trimmed reads of a sample are merged into one variant (`n_obs`
summed). Unassigned reads are counted in the logs.

*Implementation:* each expression is compiled once per sample, and the reads
are indexed by the literal prefix of the expressions (the tag), so that only
the reads starting with the sample's tag are tested — this replaced a regular
expression compilation per (sample, read) and divided the time of this step
by ~30.

### 3.3 Filters

A filtered variant is not deleted: its flag is set to 0, and the next steps
only use variants whose three flags are 1.

1. **Size** (`filters.size_filter`): `size_min ≤ length(trimmed_seq) ≤ size_max`
   (each bound ignored if -1). A single SQL `UPDATE`.
2. **BLAST** (`filters.blast_filter`, if `BLAST_eValue ≠ -1`): a BLAST database
   is built from `reference_sequences` (`makeblastdb`), the trimmed variants
   of the run are searched with `blastn` (default task: megablast) with the
   given e-value; variants without any hit are flagged. The queries are split
   into `n_jobs` chunks searched in parallel.
3. **Markov** (`markov.markov_filter`, if `mask_sequences` is set): separates
   the locus from paralogs that the BLAST cannot distinguish. For each label
   of the mask file, a first-order transition matrix (4×4, rows A, T, C, G:
   frequency of each nucleotide following each nucleotide) is computed on its
   unique sequences. Each variant's own matrix is compared to the masks' with
   a χ² statistic, Σ (observed − expected)² / expected; the variant is kept if
   the closest label is the project name.

### 3.4 Alignment

`alignment.align_samples`: for each sample, its variants passing the filters
are aligned with MAFFT (default options); samples are aligned in parallel
(`n_jobs` MAFFT processes). The aligned sequences (lower case, `-` for gaps)
are stored in `variants.aligned_seq`. Aligning per sample makes all the
variants of a sample the same length, which the features need.

### 3.5 Cutting into kmers

`kmers.split_into_kmers`. With `fragment_size = -1` each aligned variant is a
single kmer (position 0). Otherwise, for a sample of aligned length `L`:

```
n_frags = ceil(L / fragment_size)
size    = ceil(L / n_frags)            # fragments of (almost) equal size
kmer i  = aligned_seq[i*size : (i+1)*size]
```

At each position, identical fragments of the sample's variants are merged
into one kmer (`n_obs` summed, ids in order of first appearance); `kmers_seq`
records which kmer each variant carries at each position.

---

## 4. Features (`extract`)

`features.extract_features`. Samples with `T1_Galan` reads or less (passing
the filters) are skipped (threshold T1 of Galan et al. 2010). For each sample
and each position, with the kmers of the position as the "reads":

1. Sort the kmers by decreasing `n_obs` (ties: database order) and keep the
   `max_var` first: the **most frequent variants** (MFV).
2. Start with an empty set of true sequences TS. For each MFV `v` in turn:
   - add `v` to TS;
   - build the **residual matrix**: one row per read (each kmer repeated
     `n_obs` times) that is not in TS, one column per alignment column; a cell
     is 1 if the read's nucleotide at that column is found in **no** TS
     sequence at that column (the position is "unexplained"), else 0;
   - `res_col` = column sums / number of columns, `res_row` = row sums /
     number of rows;
   - the features of `v` are:

| Feature | Definition |
|---|---|
| `frequency` | `n_obs(v)` / reads of the position |
| `sd_byCol`, `sd_byRow` | standard deviation (ddof = 1) of `res_col`, `res_row` |
| `mean_byCol`, `mean_byRow` | mean of `res_col`, `res_row` |
| `delta_*` | value for the previous MFV − value for `v` (0 for the first MFV) |

NaN values (a standard deviation of a single value) are replaced by 0.

**Interpretation.** Adding a true sequence explains many positions of many
reads: the residuals drop (large deltas). Adding an error variant explains
almost nothing. The residuals' dispersion by column tells whether the
remaining differences are concentrated (another allele) or scattered
(errors); by row, whether some reads are still far from every TS.

**Particular cases** (kept from the original implementation, see section 10):

- no read left outside TS: the residual matrix is a 2-row matrix of -1;
- a single read left: its row is wrapped into a (2, 1, L) array.

*Implementation:* the original built the full matrix (one row per read) with
Python loops. The new code works on the unique kmers weighted by `n_obs`
(column sums are exact integer products; the row vector is expanded with
`np.repeat` so that `np.std` sees the same values in the same order). It
gives bit-for-bit the same values as the original (verified on 3,410 kmers of
the MWE and by the regression tests against a verbatim copy of the original
functions, `tests/legacy_reference.py`), ~150 times faster.

---

## 5. Embedding (`embed`)

`tsne.embed`. The kmers of all the samples of the project are embedded
together in 2 dimensions with scikit-learn's t-SNE, using five features:
`frequency`, `sd_byCol`, `sd_byRow`, `delta_sd_byCol`, `delta_sd_byRow`
(the means are computed and stored, but not used).

For each perplexity, `nb_reps` t-SNE (random initialisation, early
exaggeration 12, 1000 iterations) are run and the one with the lowest
Kullback-Leibler divergence is kept. A perplexity must be lower than the
number of kmers. The runs are independent and executed in parallel
(`n_jobs` processes); each run has its own random state, drawn from the
project's seed, so the result does not depend on `n_jobs`.

---

## 6. Classification (`cluster`)

`clustering.cluster`.

1. **Votes.** For each kept embedding and each `eps` of the range `epsilons`,
   DBSCAN (`min_samples` = 5, scikit-learn's default) clusters the kmers in
   the t-SNE plane. A clustering with a single cluster is ignored. Each
   cluster (the noise, label -1, is treated as one cluster) is voted "true"
   if the mean frequency of its kmers is ≥ `threshold`; each kmer of a "true"
   cluster gets one vote.
2. **Score.** The votes are summed over all the embeddings and epsilons and
   rescaled to 0–100 (min–max). If all kmers have the same number of votes,
   all scores are 0 (nothing is predicted).
3. **Threshold.** Otsu's method splits the scores into two groups: the scores
   are sorted in decreasing order and split at the first index `t` minimising
   `var(high group) + var(low group)`. The threshold is the mean of the two
   scores on both sides of the split; kmers above it are predicted true
   (`pred = 1`).

Robustness comes from the vote: a kmer is "true" if it falls in a
high-frequency cluster for most neighbourhood sizes and perplexities, so no
single `eps` has to be chosen.

---

## 7. Phasing and export (`phase`)

`phase.phase_and_export`. For short amplicons (`fragment_size = -1`) there is
a single position: the true sequences of a sample are its kmers predicted
true. For long reads, the kmers predicted at each position must be reassembled
into haplotypes.

1. **Candidates per position** (`candidate_kmers`): the kmers predicted true,
   by decreasing frequency; if none, the most frequent kmer (so that every
   haplotype is complete; counted in `n_pos_no_valid`). If there are more
   candidates than the ploidy, only the `ploidy` most frequent are kept
   (`n_pos_over_ploidy`). The ploidy comes from the metadata column `ploidy`,
   else from `[Phase] ploidy`, else it is the largest number of candidates at
   a position.
2. **Homozygous positions** (one candidate) are shared by all haplotypes.
3. **Heterozygous positions** are phased with the reads (`phase_haplotypes`):
   each variant carries one kmer per position (`kmers_seq`). The haplotypes
   are built position by position, starting from a single empty haplotype:
   - each read is attributed to the haplotype(s) it agrees the most with
     (agreement score = number of positions where it carries the haplotype's
     kmer − number where it carries another candidate; ties are shared, reads
     with no positive agreement are uninformative);
   - `W[h, a]` = number of reads attributed to haplotype `h` carrying
     candidate `a` at the new position;
   - the (haplotype, kmer) pairs are chosen (`best_pairs`) so that every
     haplotype is extended and every candidate is used, with the minimal
     number of pairs and the maximal total weight (a maximum-weight edge
     cover, solved exactly as an assignment problem with
     `scipy.optimize.linear_sum_assignment`). With ploidy > 2, extra pairs
     are added up to the ploidy if each gathers at least
     `min_extra_support` of the linking reads.
   - The number of haplotypes never exceeds the ploidy: the cost is linear
     in the number of positions.
4. **Quality.** `n_pos_unlinked`: heterozygous positions that no read links
   to the previous ones (arbitrary phase). `phase_conf`: the lowest share,
   over the phased positions, of the linking reads consistent with the chosen
   pairs. `score_TS_n`: share of the informative reads attributed to
   haplotype n at the end; `rel_score` = score / best score.
5. **Export** (`export_all`): the haplotypes (sorted by decreasing score) are
   stored in `samples` (`seq_TS_<n>`...), then written to the summary table
   and one FASTA file per sample (see the user manual, section 5).

---

## 8. Determinism and reproducibility

- All the steps but the t-SNE are deterministic. The kmer identifiers follow
  the order of first appearance of the sequences, which breaks the ties
  between kmers of equal counts in the features (the order of the MFV). In
  the original implementation, this order came from a Python `set` and
  depended on the hash seed of the interpreter (`PYTHONHASHSEED`): two runs
  of the original code on the same data could give different features.
- The t-SNE uses the seed of the configuration / command line, or a random
  one written in the logs; with the same seed and data, the embedding is the
  same whatever `n_jobs`.
- Remaining sources of variation: versions of scikit-learn/numpy (t-SNE
  numerics), MAFFT and BLAST+.

---

## 9. Code map

| Module | Role |
|---|---|
| `cli.py` | command line (`madam`), actions |
| `config.py` | INI parsing, project configuration (`conf` dict: options, database connection, logs, output folder) |
| `db.py` | schema, indexes, connection |
| `loading.py` | metadata and reads loading |
| `assignment.py` | sample patterns, assignment, trimming |
| `filters.py` | size and BLAST filters |
| `markov.py` | Markov filter |
| `alignment.py` | MAFFT alignments |
| `kmers.py` | cutting into kmers |
| `preprocessing.py` | the `load` pipeline (assignment → kmers) |
| `features.py` | features |
| `tsne.py` | t-SNE |
| `clustering.py` | DBSCAN votes, Otsu |
| `phase.py` | phasing, summary and FASTA export |
| `graphics.py` | plots |
| `fasta.py`, `iupac.py`, `logs.py`, `progress.py`, `utils.py` | utilities |
| `benchmark.py` | simulator (`madam-benchmark`) |

All the pipeline functions take the configuration dict `conf` (and the run
number for the per-run steps): `conf["conn"]` is the SQLite connection,
`conf["logs"]` the logger. A custom loader (see `lizards/`) only has to fill
`samples` and `variants` (with `aligned_seq` and the filter flags) before
calling `split_into_kmers` and the classification steps.

---

## 10. Known particularities kept from the original implementation

The refactoring did not change the algorithm. The following behaviours,
which may be questionable, were kept on purpose and are documented by tests
(`tests/test_features.py`, `tests/test_regression.py`); changing them would
change the results:

- **Residual normalisation:** the column sums are divided by the number of
  columns and the row sums by the number of rows (one would expect the
  reverse); for the standard deviations this is a constant factor per
  position, but it changes the relative scale of the features.
- **Special cases** of the residuals (no read or a single read left, see
  section 4), which give arbitrary values (-1 residuals, NaN replaced by 0).
- **DBSCAN noise** (label -1) is treated as a cluster in the votes.
- **χ² with missing transitions:** if a mask has a null transition, the
  statistic is NaN; NaN are not ordered and the label order of the mask file
  then decides.
- **Megablast** (default `blastn` task): divergent alleles may have no hit
  (see the user manual, section 8).
- **First match wins** in the assignment of the reads to the samples.
