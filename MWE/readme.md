# Minimum working example

Two loci of the HLA class II (exon 2 of HLA-DQA1 and HLA-DQB1), each sequenced
in 3 runs of 454 pyrosequencing (multiplexed samples, tags + primers on both
ends of the reads).

| Folder | Content |
|---|---|
| `<locus>/fasta/` | raw reads of each run |
| `<locus>/csv/` | samples' metadata of each run (`;` separated: name, tags, primers, gene, species, population) |
| `<locus>/reference_sequences/` | reference sequence for the BLAST filter |
| `<locus>/masks/` | (DQB1 only) mask sequences of the Markov filter: DQB1 vs DQB2 |
| `<locus>/replicates_lists/` | pairs of replicated samples |
| `<locus>/<locus>.ini` | configuration |
| `<locus>/<locus>_pipeline.sh` | complete analysis |

Run from the root of the repository (MADaM installed, or with Docker, see
`docs/user_manual.md`):

```bash
bash MWE/DQB1/DQB1_pipeline.sh -j 4
```

Both configurations share the database `databases/MWE.db`; the results are
written in `DQB1_res/` and `DQA1_res/`.
