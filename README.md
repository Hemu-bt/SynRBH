# SynRBH

**Synteny-supported reciprocal best hits for ortholog identification between two genomes**

Finds one-to-one orthologs between two genomes by reciprocal best hits (RBH) of their proteins, with optional gene-order (synteny) support.

**Author:** Dr. Himanshu Dubey, CSB-ISBR

## Requirements

- Python 3.8 or newer
- DIAMOND (default) or NCBI BLAST+ on your `PATH`

To install everything with conda:

```bash
conda env create -f environment.yml
conda activate synrbh
```

## Usage

```bash
# With annotation (recommended)
python synrbh.py -a A.faa -b B.faa --gff-a A.gff3 --gff-b B.gff3 -o out

# Proteins only
python synrbh.py -a A.faa -b B.faa -o out
```

Input files may be gzipped. Protein IDs must be unique, and at least 90% must match the annotation if you give one.

To check your installation on the small simulated dataset in `example/`:

```bash
bash example/run_example.sh
```

## Options

| Option | Default | Description |
|---|---|---|
| `-h`, `--help` | – | Show help |
| `--version` | – | Show version |
| `-a`, `-b` | required | Protein FASTA of genomes A and B |
| `--gff-a`, `--gff-b` | none | GFF3 or GTF of genomes A and B. Synteny needs both. |
| `-o` | `synrbh_out` | Output folder (overwritten) |
| `--engine` | `diamond` | `diamond` or `blastp` |
| `--sensitivity` | `--very-sensitive` | DIAMOND mode, written with `=`: `--sensitivity=--ultra-sensitive` |
| `--evalue` | `1e-6` | Maximum e-value |
| `--threads` | all CPUs | Number of threads |
| `--min-cov` | `50` | Minimum % coverage of both proteins. A large insertion in the longer one is allowed. |
| `--min-id` | `0` (off) | Minimum % identity |
| `--margin` | `0.05` | Score lead over the next hit that counts as clear; also the near-tie limit for rescue |
| `--window` | `10` | Synteny: genes checked on each side |
| `--min-neighbours` | `3` | Synteny: nearby pairs needed |
| `--no-rescue` | off | Do not settle ties by synteny |

These apply only to a genome without annotation:

| Option | Default | Description |
|---|---|---|
| `--isoforms` | `auto` | `header`: use gene names in headers and IDs. `sequence`: compare sequences. `auto`: header, then sequence. `none`: keep all proteins. |
| `--gene-regex` | none | Pattern whose first group is the gene name, e.g. `'^(\w+)\.t'`. Ignored with `--isoforms none`. |
| `--iso-cov` | `0.5` | Sequence method: minimum shared fraction of the shorter protein |
| `--iso-subs` | `0.005` | Sequence method: maximum scattered substitutions per shared residue |

## Output

| File | Contents |
|---|---|
| `rbh.tsv` | One-to-one pairs with confidence tier |
| `orthogroups.tsv` | 1:1, 1:many, many:1 and many:many groups |
| `dropped.tsv` | Genes without a pair, and why |
| `A.isoforms.tsv`, `B.isoforms.tsv` | Isoform groupings and the protein kept |

| Tier | Meaning |
|---|---|
| `1_syntenic` | Supported by gene order; most reliable |
| `1b_rescued` | Tie or near-tie settled by gene order |
| `2_clear_RBH` | Clear best hit, no synteny support; probable |
| `3_weak` | Small lead over the next hit; check by hand |

## Cautions

- **A missing pair does not mean a missing gene.** Check `dropped.tsv` and `orthogroups.tsv` first.
- **Remove transposable-element proteins before running.** They are not filtered and can create false pairs.
- **Without annotation, near-identical gene copies may be merged as isoforms.** Check the isoform files.
- **Use `--isoforms none` only if the file has one protein per gene.** Otherwise isoforms cause ties and repeated pairs.
- **A poor annotation gives wrong pairs.** If the true ortholog is missing, a paralog can take its place.
- **Check pairs marked `large_insertion = yes`.** Some may be fused or wrongly predicted genes.

## Limitations

- Tested only on simulated genomes, not real data.
- Compares two genomes at a time.
- Builds no gene trees, so paralogs left by gene loss can look like orthologs.
- Not suited to assemblies of the same species or unsplit polyploids, where ties are common.
- Keeps the longest isoform, which is not always the best one.
- Does not detect split or fused gene models.
- Synteny is weak in fragmented assemblies and distant species.
- Keeps the top 25 (DIAMOND) or 50 (BLASTP) hits per protein, so very large families may be incomplete.
- Always searches each genome against itself as well, which adds run time.

## Citation

If you use this script, please cite:

> Dubey, H. (2026). SynRBH: synteny-supported reciprocal best hits for ortholog identification between two genomes (version 1.0.0). CSB-ISBR.

Please also cite the search program you used (DIAMOND or BLAST+).

## License

MIT. See [LICENSE](LICENSE).
