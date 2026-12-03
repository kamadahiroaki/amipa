# AMIPA: Annotated Multi-resolution Interactive Pangenome Architecture

[日本語](README.ja.md)

AMIPA is a tool for viewing pangenome graphs in a web browser. You can check which haplotypes carry a structural variant, whether it disrupts genes, and whether sequencing reads support it, in one view that goes from the whole genome down to single bases.

## Try the demo

Demo: <https://amipa-demo.japaneast.cloudapp.azure.com> (nothing to install; the HPRC release 2 human graph with 464 haplotypes, 17 soybean strains, 16 Drosophila strains, 10 telomere-to-telomere ape assemblies and 50 E. coli strains)

![The 8p23.1 inversion: the graph with the ribbons of two haplotypes (top), Linear with one row per haplotype in its own order (bottom left) and a dot plot (bottom right)](docs/images/guide/tour-8p23-inversion.png)

The [demo tour](docs/en/guide/01-first-look.md) walks through:

- Looking over the whole graph, zooming in and jumping to a gene or a position
- The 8p23.1 inversion (about 4 Mb) as graph ribbons, as rows in Linear and as a dot plot
- The gene models of ACTN3 across all haplotypes, and the ones predicted to lose function (R577X)
- A single-base difference in the haplotype sequences, checked against the sequencing reads of the same sample
- Loading your own list of sites (BED, VCF, gene names) or a table of haplotype attributes, to focus on the samples and places you care about

## Features

- Continuous zoom on the graph, from whole chromosomes to individual nodes and bases
- Linear: all haplotypes, one row each, on a horizontal axis built from the graph and shared by all haplotypes, to compare order, orientation, deletions, duplications and inversions; differences between haplotypes are linked to the graph, down to a base-level alignment
- A contig's route against the reference, the shared axis or another haplotype, as a dot plot and a segment table with per-segment differences
- Per-haplotype genes, with loss-of-function flags and differences in gene presence and copy number
- Classes of haplotype-side insertions (repeat family, copy of the reference, tandem duplication), and lookups in Dfam, Ensembl VEP, BLAST and BLAT sent directly from your browser
- Aligned reads (GAF) under each haplotype, grouped by sample and label
- Lists of sites (BED, VCF, gene names) to visit one by one with marks and notes
- Figures (SVG, PNG) and data (GFA, BED, TSV, Newick, FASTA) for papers, with a list of external resources to cite

## Use your own data

View a database (Docker):

```bash
docker run --rm -p 3001:3001 -v /path/to/graph.amipa:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
# open http://localhost:3001
```

Build a database from your own GFA (Docker):

```bash
docker run --rm -v "$PWD:/work" -w /work -u "$(id -u):$(id -g)" \
  ghcr.io/kamadahiroaki/amipa-prep prep run --gfa /work/graph.gfa --out /work/graph.amipa --threads 8
```

With Apptainer or Singularity (for HPC clusters without Docker; with Singularity, type `singularity` instead of `apptainer`):

```bash
apptainer pull amipa-viewer.sif docker://ghcr.io/kamadahiroaki/amipa-viewer
apptainer pull amipa-prep.sif   docker://ghcr.io/kamadahiroaki/amipa-prep
apptainer exec --cleanenv -B "$PWD:/work" amipa-prep.sif \
  amipa prep run --gfa /work/graph.gfa --out /work/graph.amipa --threads 8
apptainer exec --cleanenv -B /path/to/graph.amipa:/data:ro amipa-viewer.sif amipa serve
```

A complete small example with human chrY (a few minutes) is in [examples/chrY/](examples/chrY/).

## Documentation

English: [docs/en/](docs/en/README.md) / 日本語: [docs/ja/](docs/ja/README.md)

- [User guide](docs/en/guide/01-first-look.md): starting with a tour of the demo, then each part of the viewer
- [Install](docs/en/setup/01-install.md) and [your first database](docs/en/setup/02-first-db.md)
- [Preparing your data](docs/en/setup/03-your-data.md), [large graphs](docs/en/setup/04-large-graphs.md), [serving](docs/en/setup/05-serve.md), [troubleshooting](docs/en/setup/troubleshooting.md)
- Reference: [commands](docs/en/reference/cli.md), [viewer settings](docs/en/reference/viewer-config.md), [database format](docs/en/reference/db-format.md), [preprocessing steps](docs/en/reference/pipeline.md)

## Repository layout

| Directory | Contents |
|---|---|
| `prep/` | Preprocessing: `amipa_prep/` (Python) and `core/` (Rust) |
| `viewer/` | Viewer: `backend/` (Express and SQLite) and `frontend/` (React and PixiJS) |
| `docker/` | The two image definitions (shared by Docker and Apptainer) |
| `deploy/` | Instructions for serving in the cloud |
| `docs/` | Documentation in English and Japanese |
| `examples/` | A first example (`chrY/`) and job-scheduler templates (`hpc/`) |
| `tests/` | Regression tests |

Contributing: see [CONTRIBUTING.md](CONTRIBUTING.md).

## License and citation

`prep/` is GPL-3.0-or-later (it uses Infomap in the same process); `viewer/` is MIT. Bundled components are listed in [NOTICE](NOTICE), and the reasoning is in [Licensing](docs/en/reference/licensing.md). Inside the containers, `amipa licenses` prints the same.

To cite AMIPA, see [CITATION.cff](CITATION.cff) (also "Cite this repository" on GitHub). Also cite the external tools of the steps you used; see [Citation](docs/en/reference/citation.md). The viewer's Export › External resources + citations lists the external resources used in a view.
