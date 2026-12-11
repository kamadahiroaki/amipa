# Example: a first run with human chrY

[日本語](README.ja.md)

Run this first. A whole genome takes about 11 hours, but chrY goes from (1) GFA to (2) DB to (3) the browser in a few minutes. It also confirms that the installation works.

| | |
|---|---|
| Input GFA | 83 MB (the per-chromosome graph chrY.vg of HPRC Minigraph-Cactus GRCh38 v1.1, converted to GFA) |
| Time | 2–4 min (8 threads) |
| Output | a DB of about 250 MB |
| Memory | 8 GB is enough |

## 1. Prepare the input

Only one GFA is needed. Annotations and reads are optional.

```bash
mkdir -p work && cd work
# GFA (pangenome graph). Use your own if you have one
#   see "Extracting the input GFA" below for taking chrY out of the HPRC graph
ls chrY.gfa

# optional: chromosome bands (UCSC)
wget -q https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz -O cytoBand.hg38.txt.gz
# optional: read alignments (GAF from vg giraffe --named-coordinates)
ls HG002.gaf.gz
```

## 2. Build the DB

```bash
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD:/work" -w /work ghcr.io/kamadahiroaki/amipa-prep \
  prep run --gfa /work/chrY.gfa --out /work/chrY.amipa --threads 8 \
      --band  /work/cytoBand.hg38.txt.gz \
      --reads HG002=/work/HG002.gaf.gz
```

Drop `--band` and `--reads` if you do not have those files.

With Apptainer:

```bash
apptainer exec --cleanenv -B "$PWD:/work" amipa-prep.sif \
  amipa prep run --gfa /work/chrY.gfa --out /work/chrY.amipa --threads 8
```

If a run fails, fix the cause and run the same command again: finished steps are skipped and the run continues from where it stopped (`amipa prep status --out chrY.amipa` shows the state).

## 3. Check and open

```bash
docker run --rm -v "$PWD/chrY.amipa:/data:ro" ghcr.io/kamadahiroaki/amipa-viewer check      # → RESULT: OK
docker run --rm -p 3001:3001 -v "$PWD/chrY.amipa:/data:ro" ghcr.io/kamadahiroaki/amipa-viewer serve
```

Then open <http://localhost:3001> in a browser.

## What you should get

```
chrY.amipa/
  manifest.json
  chrY.db            the main DB (multi-layer SQLite)
  chrY.db.distill/   the paths through the graph (input to Linear and its Bases level)
  chrY.db.trav       index for Linear
  chrY.db.tiled      tile index for drawing
  chrY.db.annot      when --band/--gene is given
  chrY.db.reads      when --reads is given
  chrY.db.xdepth     same (read depth along the horizontal axis shared by all haplotypes)
  reads/HG002.gaf.zst        same (the alignments themselves)
  work/                      intermediate files and logs; can be removed before sharing the DB
  state.json
```

If `amipa check` lists every sidecar as `ok`, the corresponding features work in the browser.

## Extracting the input GFA from the HPRC graph

HPRC also distributes the Minigraph-Cactus graphs per chromosome. The GFA in this example is the v1.1 chrY converted as follows (vg 1.56.0 reproduces it byte for byte).

```bash
curl -O https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/hprc-v1.1-mc-grch38.chroms/chrY.vg
vg convert -f -W chrY.vg > chrY.gfa     # -W: write haplotypes as P lines instead of W lines
```

To take one chromosome out of a whole-genome graph, keep only the segments and links on that chromosome's paths (e.g. `vg chunk -x <graph>.gbz -p GRCh38#0#chrY -c 0 | vg view - > chrY.gfa`).

If you also want reads, the node IDs in the paths of the GAF must match this GFA. Renumbering IDs in the extracted GFA breaks that, so align the reads to the same GFA (the same ID space). A mismatch stops the import at its first check (`--reads-force-mismatch` continues anyway).
