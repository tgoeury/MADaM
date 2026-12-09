# MADaM — Multiplexed Amplicon Data Miner

MADaM is an unsupervised classifier for pooled (multiplexed) amplicon
sequencing data. From the raw reads of a run and the tags/primers of each
individual, it identifies the **true sequences** (alleles) of every individual
and discards the artefacts (PCR/sequencing errors, chimeras, contaminants).

See [the user manual](docs/user_manual.md) and the
[algorithm documentation](docs/algorithm.md).

## Quick start

```bash
pip install .                    # requires Python >= 3.10, plus mafft and BLAST+ on the PATH
cd examples/synthetic
madam -a load -c synthetic.ini -f reads.fasta -m samples.csv -r 1 -v
madam -a classify -c synthetic.ini -v
ls synthetic_res/                # true sequences (fasta/ + summary table) and plots
```

With Docker (no local installation needed):

```bash
docker build -t madam .
cd examples/synthetic
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/data" madam -a load -c synthetic.ini -f reads.fasta -m samples.csv -r 1
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/data" madam -a classify -c synthetic.ini
```

## License

GPL-3.0, distributed as is and without any warranty. See [LICENSE](LICENSE) for the full text.
