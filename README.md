<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo-dark.svg">
    <img src="assets/logo.svg" alt="CRISPRCut" width="360">
  </picture>
</p>

# CRISPRCut

Precomputed, off-target-verified SpCas9 guides for every protein-coding gene of
a genome, each one paired with primers for amplicon sequencing. Built for
non-model organisms, where no such resource exists. CRISPRCut is the
precomputed companion to [NEO-CRISPR](https://github.com/tdblab/NEO-CRISPR):
that tool designs guides on demand for a genome you supply, this one ships the
answers already computed and checked.

This repository covers *Wolffia australiana* (assembly ASM2967742v1, GCF_029677425.1): 13,704 coding genes, 136,980 guides, every one scanned against the whole 359 Mb genome.

Adding a species means running the pipeline below over its genome FASTA and
GTF; nothing in the site code is specific to one species. The species name shown
in the header comes from `data/meta.json`.

The site is **entirely static**. There is no server, no database and no API
call. Every page is HTML plus data files loaded from `data/`. It will run from
GitHub Pages, Cloudflare Pages, an S3 bucket, or a USB stick.

## The other species

This is one species of CRISPRCut. The list of all of them lives in
[`tdblab/CRISPRCut`](https://github.com/tdblab/CRISPRCut), and this site reads it
from there to fill the species switcher in its header. If the hub cannot be
reached, the switcher does not appear and everything else works as before.

Hub: **https://tirthadasbanerjee.com/CRISPRCut/**, which searches every species at
once. Its DEPLOY.md has the steps for putting all of this on GitHub Pages.

## What is in here

```
index.html              app shell
start.bat / start.sh    optional local web server, for development
assets/app.css          styles
assets/app.js           search, gene pages, exon map, export
data/meta.js            build parameters (also as meta.json)
data/search.js          search index over all genes
data/genes/LOC112/*.js  one file per gene: CDS, guides, primers
data/seqindex/*.js      sampled k-mer index for sequence search
data/guides_top.tsv     every published guide as one plain table
```

## Using it

Every part of the interface is explained on the **Manual** page inside the site,
in plain language and with no assumed CRISPR background. It sits next to Methods
in the top bar, or open `#/manual` directly. Methods covers how the data was
produced; the Manual covers how to read it.

## Running it locally

**Open `index.html`.** That is all: no server, no Python, no terminal. It
works from a folder, from a USB stick, and with no network at all.

This works because every data file is a classic script rather than JSON fetched
over the network (see *Data format* below). Browsers block `fetch()` over
`file://`, which is what breaks most static data sites when opened from disk;
loading a `<script>` from disk is still allowed, so CRISPRCut sidesteps it.

If you would rather serve it properly while developing, `start.bat` (Windows)
or `./start.sh` (macOS, Linux) will serve this folder at
<http://localhost:8765>.

## Data format

Each data file calls a single registry function with its payload:

```js
__ng("gene:LOC112044525", { "id": "LOC112044525", "sym": "Optix", ... });
```

The payload is ordinary JSON. To read one in a script, strip the wrapper:

```python
import json
raw = open("data/genes/LOC112/LOC112044525.js").read()
gene = json.loads(raw[raw.index(",") + 1 : raw.rindex(");")])
```

For anything bulk, use **`data/guides_top.tsv`** instead. It holds every published guide
for every gene, with scores, off-target counts and primers, as one plain table.
That is the intended route for reuse and needs no unwrapping.
`data/meta.json` is also kept as plain JSON.

The sequence-search shards hold base64-encoded `Uint32` pairs rather than JSON
numbers, which keeps that index at 20 MB instead of about 30 MB.

## Hosting

The steps are in [DEPLOY.md](DEPLOY.md), written for GitHub Desktop: unzip,
rename the folder to `crisprcut-bicyclus`, add it in Desktop, commit, publish, then
switch on Pages. It covers all five CRISPRCut repositories in order, and what to
do when something does not appear.

This site is served at **https://tirthadasbanerjee.com/crisprcut-bicyclus/**, because the
custom domain is configured on the `tdblab.github.io` repository and every
project site under that account is served beneath it.

There is no build step, so no GitHub Action is needed. Jekyll is turned off by
the `.nojekyll` file at the root of this folder. Do not delete it, or GitHub
would drop any directory whose name begins with an underscore.

Do not add a `CNAME` file here. The custom domain belongs to the
`tdblab.github.io` repository, and a `CNAME` file in this one would try to claim
the domain for this site alone.

### Size

268 MB across 13,866 files. GitHub blocks any single file over 100 MiB and
recommends a repository stay under 1 GB, so this sits inside both, but the first
clone or push takes a while. The largest file by far is
`data/guides_top.tsv`. If you ever need the repository smaller, move `data/` to
another host and change the `DATA` constant at the top of `assets/app.js`.

## Regenerating the data

Everything in `data/` comes from a genome FASTA and a RefSeq GTF, through the
scripts in `pipeline/`. `species.json` there holds this species' settings: its
name, assembly, genome size, and the layout choices the build needs.

| Step | Script | What it does |
| --- | --- | --- |
| 1 | `parse_gtf.py` | GTF to per-gene CDS models, representative transcript, isoform-shared CDS |
| 2 | `make_ann_csv.py` | builds the gene name table from the GTF |
| 3 | `enumerate_guides.py` | every NGG 23-mer inside a single coding exon, both strands, with a sequence-rule prescore |
| 4 | `otscan.c` | exhaustive off-target scan of the whole genome, complete to 4 mismatches |
| 5 | `integrate.py` | joins counts onto guides, annotates each hit by gene context, ranks |
| 6 | `design_primers.py` | Primer3 amplicons under 300 bp around each cut site |
| 7 | `kmercount.c` | counts each primer's 3' 18-mer against the genome |
| 8 | `build_site.py` | writes everything in `data/` |

Build the two C tools first:

```bash
gcc -O3 -march=native -fopenmp -DNBLK=5 -DBLKBITS=8 -o otscan5 otscan.c
gcc -O3 -march=native -o kmercount kmercount.c
```

`otscan` is the part that matters. It streams the genome once and tests every
NGG and NAG site on both strands against every guide. Completeness comes from
the pigeonhole principle rather than from sampling: a 20-mer differing at no
more than four positions must match one of five four-base blocks exactly, so
indexing all five blocks of every guide cannot miss a hit. Each hit records
which sequence it sits on in a 16-bit field, which matters for assemblies with
thousands of scaffolds. For Bicyclus anynana the run was 528,697 guides against
457 Mb. On two cores that took about nine minutes.

Check a finished build against the genome it came from:

```bash
node pipeline/test_assets.js .
node pipeline/test_ui.js .
node pipeline/test_seqsearch.js .
node pipeline/test_switcher.js .
python3 pipeline/test_otscan.py
python3 pipeline/verify_build.py . <the work directory with genome.fa>
```

`verify_build.py` is the one that matters most: it takes 4,000 random genes
straight out of the published site, re-reads every one of their guides, PAMs,
primers and amplicons from the genome FASTA, and reports any that disagree.

## Caveats worth repeating

These are predictions. Verify every oligo against your own sequence before
ordering, and confirm edits by sequencing.

- **Activity is not predicted.** Guides are ranked so that the first one listed
  is in the cleanest tier available for that gene and has a working primer pair,
  which is as much as can be guaranteed computationally. The score says how
  *specific* a guide is and whether its sequence has obvious defects. It does
  not say how well it cuts.
  Published activity models are trained on human and mouse data and have never
  been validated in Lepidoptera.
- **Off-targets are counted against the reference**, which is not the genome of
  your colony. Strain polymorphism creates and destroys sites.
- **Coding sequence only.** Guides never cross a splice junction and are never
  placed in UTRs, introns or regulatory regions.
- **Substitutions only.** Insertions and deletions within the protospacer are
  not searched.
