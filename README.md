# H5Nx Alignment-Free Phylogenetics (Mash + Neighbor-Joining)

A command-line bioinformatics pipeline written from scratch in Python to fetch homologous
Influenza A (H5Nx) viral gene segments from NCBI Entrez, compute alignment-free Mash
distances (exact and MinHash-sketched), reconstruct phylogenetic trees via Neighbor-Joining,
and quantitatively evaluate tree accuracy, metadata clustering, and computational scaling.

ICS 691G final project — Michael Lee.

## Scientific & Algorithmic Hypotheses

1. **Biological Clade Structure:** Within a single homologous Influenza A segment (e.g.
   Segment 4 hemagglutinin, ~1,700 bp), H5Nx isolates cluster by geographic region and host
   species, quantified with Fitch parsimony transitions against a 1,000-permutation
   (Maddison–Slatkin) null distribution.
2. **Alignment-Free Accuracy vs. $k$ & Sketch Size:** Short $k$-mers (e.g. $k=5$, only
   $4^5 = 1{,}024$ possible words) suffer random k-mer collisions on ~1.7 kb gene segments,
   degrading tree topology. Increasing $k$ to $11\text{–}15$ and using moderate MinHash sketch
   sizes ($s \ge 500$) reduces normalized Robinson–Foulds (RF) distance to the reference tree.
   *Caveat on what "accuracy" means here:* the reference is the **exact pairwise edit-distance
   (Levenshtein) NJ tree**, not a multiple-sequence-alignment or maximum-likelihood tree, and not
   a known true phylogeny. A low RF therefore shows that sketching reproduces the topology implied
   by exact pairwise distances, which is the quantity Mash approximates — it does not show that
   either tree recovers the real evolutionary history. Both trees inherit any bias shared by
   distance-based NJ on unaligned sequences, so errors common to both are invisible to this
   metric. Building an MSA or ML reference was out of scope for this project.
3. **Computational Scaling on HPC (KOA):** As sequence count $N$ grows, pairwise Mash distance
   computation scales as $O(N^2)$ while Neighbor-Joining reconstruction scales as $O(N^3)$ and
   eventually dominates total runtime.
4. **Segment Congruence (Reassortment Signal):** Influenza A has a segmented genome, so
   different segments can have different histories. Building one tree per segment over the
   *same* set of strains should give topologies that are correlated but not identical: the
   polymerase complex segments (PB2, PB1, PA) and NP should agree with one another more
   closely than either surface-glycoprotein segment (HA, NA) agrees with them, because
   reassortment shuffles surface segments between internal-gene backbones. Measured as
   pairwise normalized RF distance between per-segment trees, plus Spearman correlation of
   the underlying distance matrices.

Hypothesis 1 is tested by `main.py`, hypothesis 2 by `benchmark.py accuracy`,
hypothesis 3 by `benchmark.py scaling`, and hypothesis 4 by `benchmark.py segments`.

## Quick start

You need Python 3.10 or newer (tested on 3.11 to 3.13) and internet access to NCBI.
`setup.sh` creates a `.venv`, installs the requirements, and runs an offline check
(`check_install.py`) that builds a few small trees, so you know the install works before
downloading anything.

### On your own machine (macOS / Linux terminal)

```bash
git clone https://github.com/mlee-uhm/ics691g-bioinformatics.git
cd ics691g-bioinformatics
bash setup.sh
source .venv/bin/activate
python main.py --segment HA --entries 100 --k 11 --save-dir results/quickstart
```

`bash setup.sh` should end with "All checks passed" and "Setup complete". The last
command downloads about 100 HA records (under a minute) and writes the tree figures and a
Newick file to `results/quickstart/`. Drop `--save-dir` to open the plots in windows
instead. To use a particular interpreter, run `PYTHON=python3.12 bash setup.sh`.

On Windows, use WSL, or run the steps by hand: `py -m venv .venv`,
`.venv\Scripts\activate`, `python -m pip install -r requirements.txt`,
`python check_install.py`.

### On Koa (UH HPC)

**1. Get the code onto Koa.** Either clone it on the login node:

```bash
ssh <your_uh_username>@koa.its.hawaii.edu
git clone https://github.com/mlee-uhm/ics691g-bioinformatics.git
cd ics691g-bioinformatics
```

or, if `git` isn't available on the login node, copy it from your laptop (run this on
your laptop, from the folder that contains the repo). Leave out `.venv`, which only
works on the machine that built it:

```bash
rsync -av --exclude .venv --exclude results --exclude logs \
    ics691g-bioinformatics/ <your_uh_username>@koa.its.hawaii.edu:~/ics691g-bioinformatics/
```

**2. Set up (once, on the login node).** You don't need to load any modules first:

```bash
cd ~/ics691g-bioinformatics
bash setup.sh
```

Use `bash setup.sh` rather than `./setup.sh`, because copying with rsync or scp can drop
the execute bit. The script loads Koa's Python module (`lang/Python/3.13.5-GCCcore-14.3.0`)
itself, builds `.venv`, installs the requirements and runs the offline check. A good run
prints `>> Loading module ...`, then `>> Module Python: ... (3.13.5)`, and ends with
"Setup complete". To start over (for example after copying a new version over an old
one), delete the environment and run it again:

```bash
rm -rf .venv
bash setup.sh
```

**3. Submit a small test job** (about 15 minutes, from the project folder):

```bash
sbatch --time=00:15:00 --mem=4G --cpus-per-task=2 run_cpu.slurm --segment HA --entries 200 --k 11
```

`sbatch` replies `Submitted batch job 1234567`; that number is the job ID.

**4. Check on it and read the results.**

```bash
squeue -u $USER                      # still queued (PD) or running (R)? Empty = finished
sacct -j 1234567 --format=JobID,State,Elapsed,MaxRSS   # final state once it's done
cat logs/phylo_1234567.out           # program output
cat logs/phylo_1234567.err           # errors, if any
ls results/1234567/                  # figures (.png) and tree (.nwk)
```

Copy the results back to your laptop with
`rsync -av <your_uh_username>@koa.its.hawaii.edu:~/ics691g-bioinformatics/results/1234567 .`
(run on your laptop). See [Running on Koa](#running-on-koa-uh-hpc) for the full-size
experiments.

**If setup can't find Python.** `setup.sh` and `run_cpu.slurm` load the module on their
own, so this shouldn't come up. If it does, load the module yourself and point setup at
it:

```bash
module load lang/Python/3.13.5-GCCcore-14.3.0
rm -rf .venv
PYTHON=$(command -v python3) bash setup.sh
```

If Koa ever retires that module, pick another from `module avail lang/Python` and pass it
to both scripts: `PYTHON_MODULE=<name> bash setup.sh` and
`PYTHON_MODULE=<name> sbatch run_cpu.slurm ...`.

### Manual install

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python check_install.py
```

`requirements.txt` lists minimum versions, so pip picks whatever suits your Python. The
report's numbers were produced with biopython 1.88, numpy 2.5.3, scipy 1.18.1 and
matplotlib 3.11.2; install those exact versions if you need to reproduce them exactly.

### NCBI credentials (optional but recommended)

Downloads work without credentials at NCBI's 3 requests/second limit. An API key raises that
to 10 requests/second. Put them in a `.env` file in the project root (it is gitignored):

```bash
NCBI_API_KEY=your_key_here
NCBI_EMAIL=you@hawaii.edu
```

Then `set -a; source .env; set +a` locally, or let `run_cpu.slurm` load it on Koa. Plain
shell exports work just as well:

```bash
export NCBI_EMAIL=you@hawaii.edu
export NCBI_API_KEY=your_key_here
```

`NCBI_EMAIL` is the contact address NCBI uses to warn you about heavy usage before blocking
you, so setting it is worth doing even without a key. `phylo/config.py` reads both at import
time, `main.py` and `benchmark.py` expose them as `--email` and `--api-key` (the flags win
over the environment), and the midterm notebook reads `NCBI_EMAIL` the same way instead of
hard-coding an address. A key is free from NCBI → Account Settings → API Key Management.

## Data

The `data/` directory ships empty: GenBank files are regenerated rather than committed.
The first run of `main.py` or `benchmark.py` downloads what it needs into
`data/h5n_<segment>_<entries>.gb`, using a **segment-specific** Entrez query, so a request for
100 HA entries yields 100 HA records rather than a mixture of all eight segments.

To force a fresh download over an existing file, pass `--force-download`.

## Usage

```bash
# Default run: HA segment, 100 records, exact Mash k=11, interactive plots
python main.py

# Save figures and the Newick tree instead of opening windows
python main.py --segment HA --entries 500 --k 11 --save-dir results/ha500

# MinHash sketching instead of exact Jaccard
python main.py --segment HA --entries 500 --k 11 --sketch-size 1000 --no-plot

# Edit-distance tree (same CLI, different metric)
python main.py --segment HA --entries 100 --distance edit --save-dir results/edit

# Head-to-head Mash vs. edit distance, with RF topology comparison
python main.py --segment HA --entries 100 --compare-edit --save-dir results/compare

# Cross-segment comparison: one tree per segment on the strains they share
python main.py --segment HA --compare-segments PB2 PB1 PA --entries 1000 --save-dir results/segments
```

Key options (`python main.py --help` for the full list):

| Option | Meaning |
| --- | --- |
| `--segment` | One of PB2, PB1, PA, HA, NP, NA, MP, NS (default HA) |
| `--entries` | Records to fetch/load before length filtering (default 100) |
| `--distance` | `mash` (default) or `edit` |
| `--k` | k-mer size, 1–31 (default 11) |
| `--sketch-size` | MinHash sketch size; omit for exact Jaccard over all k-mers |
| `--tolerance` | Length filter window around the median (default 0.15) |
| `--permutations` | Fitch permutation count (default 1000) |
| `--save-dir` | Write PNGs and a `.nwk` tree here instead of showing plots |
| `--no-plot` | Skip plotting entirely |
| `--compare-segments` | Build a tree per segment on shared strains and compare them (see below) |
| `--count-strains` | With `--compare-segments`: print the strain overlap and stop |
| `--max-strains` / `--min-strains` | Cap / require a minimum for the shared strain set |
| `--data-file` | Use a specific GenBank file (with `--compare-segments`, its directory) |

### Experiments

```bash
# Hypothesis 2: normalized RF vs. k and sketch size -> CSV + PNG in results/
python benchmark.py accuracy --segment HA --n 200 \
    --ks 5 7 9 11 13 15 17 21 --sketch-sizes 100 500 1000 exact

# Hypothesis 3: runtime and peak memory vs. N -> CSV + PNG in results/
python benchmark.py scaling --segment HA --sizes 100 250 500 1000 2000 --k 11

# Hypothesis 4: one tree per segment on shared strains, compared pairwise -> CSVs + PNG
python benchmark.py segments --segments PB2 PB1 PA HA NP NA MP NS --entries 2000 --k 11
```

`accuracy` builds the edit-distance reference tree once (the slow step, $O(N^2 L^2 / 64)$) and
then sweeps every (k, sketch size) pair against it. `scaling` times the Mash distance matrix
and Neighbor-Joining separately and plots them on log-log axes against $O(N^2)$ and $O(N^3)$
reference slopes.

### Cross-segment comparison (`main.py --compare-segments`, `benchmark.py segments`)

Both entry points run the same code in `phylo/segment_compare.py`. Use `main.py
--compare-segments` for an ad-hoc comparison next to a normal single-segment run, and
`benchmark.py segments` as the experiment driver (it defaults to all eight segments and
takes `--data-dir`).

Robinson–Foulds distance is only meaningful between trees whose leaves carry the same
labels, but the same isolate has a different accession in every segment. So this mode keys
records by **strain name** (`/strain` on the GenBank source feature, falling back to the
`A/host/place/id/year` pattern in the description), intersects the strain sets across the
requested segments, and builds every tree over that shared set with the strain as the leaf
label. Within a segment, when several accessions share a strain name the longest sequence
wins, so a partial deposit cannot displace a full-length record.

With `--distance both` it does all of this twice, once for Mash and once for edit distance,
and then compares the two metrics *within* each segment: RF between that segment's Mash tree
and its edit-distance tree, the correlation of the two distance matrices, and the speedup.
That is `main.py --compare-edit`, run per segment on a common strain set.

For each segment pair it reports:

- **normalized RF distance** between the two topologies (0 = identical, 1 = no shared split), and
- **Pearson / Spearman correlation** of the two pairwise distance matrices, which keeps the
  branch-length information that RF discards.

It also re-runs the Fitch host/geography test per segment on the shared strain set, so the
clustering signal of Hypothesis 1 can be compared segment by segment on equal footing.

| Option | Meaning |
| --- | --- |
| `--segments` | Segments to compare, `benchmark.py` only (default: all eight) |
| `--entries` | Records to fetch per segment before filtering (default 1000) |
| `--distance` | `mash` (default), `edit`, or `both` (build and compare both trees) |
| `--k`, `--sketch-size` | Mash settings, as in `main.py` |
| `--no-tree-plots` | Skip the per-segment tree figures, keep the heatmaps |
| `--count-strains` | Report the strain overlap and stop, without building trees |
| `--max-strains` | Cap the shared set at a seeded random subset (default 1000; `0` = no cap) |
| `--min-strains` | Abort if fewer strains are shared than this (default 4) |
| `--permutations` | Fitch permutation count per segment (default 1000) |
| `--data-dir` | Directory holding the per-segment GenBank files (default `data/`) |

Outputs in `--save-dir`, per distance metric: `segments_rf_*.csv` (one row per segment pair),
`segments_summary_*.csv` (per-segment sizes, timings and Fitch results), `segments_*.png`
(the two heatmaps), and `segment_trees_*/` with one `.nwk` **and one `.png`** per segment
plus `shared_strains.txt`, which maps each leaf label to its per-segment accessions. With
`--distance both` there is also `segments_metric_agreement_*.csv`. Tree figures past 150
tips are drawn without leaf labels; instead each terminal branch is colored by geography and
each internal branch is colored when every tip below it with known geography shares one
country, so single-country clades read as blocks of color. The ten most frequent categories
get their own color (most frequent first), the rest share a mid grey "Other" entry, and tips
whose metadata is missing (`Unknown_Region`, `Unknown_Host`) are drawn in light grey with a
note under the legend rather than a legend entry of their own, matching the Fitch parsimony
test, which skips those tips.

**Redrawing figures without recomputing.** `replot_trees.py` rebuilds the per-segment PNGs
from the saved Newick files, so a palette or labelling change costs seconds instead of a
re-run:

```bash
python replot_trees.py results/<job>/segment_trees_n1000_edit --entries 2000
python replot_trees.py results/<job>/segment_trees_n1000_edit --entries 2000 --color-by host
```

It reads `shared_strains.txt` for the leaf-label-to-accession mapping and re-parses the
GenBank files in `data/` for metadata only; no distance matrix is computed.

**Subsampling.** The shared set is capped at 1,000 strains by default, drawn with
`numpy.random.default_rng(--seed)` from the sorted strain list, so a run is reproducible and
every segment uses the identical strains. Pass `--max-strains 0` to use all of them. The cap
exists mostly for the edit-distance path: Myers' algorithm costs ~3 ms per pair at 2.3 kb, so
all 1,924 shared strains across eight segments is roughly 12 hours, while 1,000 strains is
about 25 minutes per segment (~3.3 h for eight) and 500 is about 6 minutes per segment. The
run prints this estimate before it starts.

Note that the shared set is the *intersection* of per-segment downloads, so it is always
smaller than `--entries`: raise `--entries` if too few strains survive, and compare fewer
segments if the intersection collapses (each additional segment can only shrink it).

Check the size of that intersection before paying for the trees with `--count-strains`,
which downloads and parses the segments, prints how many strains each pair shares and how
the all-segment intersection shrinks as each segment is added, then stops:

```bash
python benchmark.py segments --segments PB2 PB1 PA HA NP NA MP NS --entries 2000 --count-strains
```

The downloaded GenBank files stay in `data/`, so the real run right afterwards re-uses them
instead of hitting NCBI again. With `--save-dir` the counts are also written to
`segments_overlap_<segments>.csv`.

## Running on Koa (UH HPC)

```bash
bash setup.sh                    # once: loads the Python module, builds .venv, creates logs/ results/
sbatch run_cpu.slurm --segment HA --entries 2000 --k 11 --no-plot

# Run the scaling experiment instead
SCRIPT=benchmark.py sbatch run_cpu.slurm scaling --sizes 100 250 500 1000 2000

# Or the cross-segment comparison
SCRIPT=benchmark.py sbatch run_cpu.slurm segments --segments PB2 PB1 PA HA NP NA MP NS --entries 2000
```

`run_cpu.slurm` submits to a CPU partition: the pipeline is pure NumPy/SciPy and never touches
a GPU, so requesting one only lengthens the queue wait. It runs from `$SLURM_SUBMIT_DIR`, loads
the same Python module as `setup.sh` before activating `.venv` (the venv needs that module's
libraries, so a fresh login session works without any manual `module load`), sets
`MPLBACKEND=Agg`, pins BLAS threads to the allocated CPUs, loads `.env` if present, and writes
output to `results/$SLURM_JOB_ID/`. Logs land in `logs/<job-name>_<job-id>.out`.
Submit from the project root: Slurm opens `logs/` before the script runs, so the job fails
silently if that folder is missing (`setup.sh` creates it).

**Troubleshooting on Koa**

- *"Python 3.10 or newer not found":* see "If setup can't find Python" in the
  [Quick start](#on-koa-uh-hpc). The message lists every interpreter it tried.
- *pip can't find biopython / numpy 2.x:* `.venv` was built with an old Python. Run
  `rm -rf .venv && bash setup.sh`.
- *`Permission denied` on `./setup.sh` or `.venv/bin/pip`:* the execute bit was lost when
  copying the folder. Use `bash setup.sh`, and `python -m pip ...` instead of `pip`.
- *`ModuleNotFoundError` or `libpython... not found` in the job log:* `.venv` was built with
  a different Python than the job loads, often because a `.venv` was copied from a laptop.
  Run `rm -rf .venv && bash setup.sh` on Koa, with the same `PYTHON_MODULE` you submit with.
- *Job ends instantly with no log file:* submit from the project folder, where `logs/`
  exists (`bash setup.sh` creates it).

## Repository Layout

```
setup.sh            One-step setup (Koa module, .venv, requirements, offline check)
load_python_module.sh  Loads the Koa Python module (sourced by setup.sh and run_cpu.slurm)
check_install.py    Offline smoke test of the install; no NCBI access needed
main.py             CLI: download -> filter -> distance -> NJ -> Fitch test -> plots
benchmark.py        Experiment driver: `accuracy` (H2), `scaling` (H3) and `segments` (H4)
                    subcommands
replot_trees.py     Redraw per-segment tree PNGs from saved Newick files
run_cpu.slurm       Koa batch script (CPU partition)
phylo/
  config.py           Segment definitions, Entrez query builder, defaults
  data_loader.py      Batched Entrez download with retries; GenBank parsing, segment
                      verification, length filtering, host/geo/strain metadata extraction
  kmer_distance.py    Base-4 k-mer encoding; exact Jaccard (sparse) and bottom-s MinHash;
                      Mash distance D = -ln(2J/(1+J))/k
  edit_distance.py    Myers bit-parallel Levenshtein distance matrix
  neighbor_joining.py Saitou-Nei Neighbor-Joining, O(N^3), with Newick serialization
  compare_edit.py     Mash vs. edit-distance tree comparison behind main.py --compare-edit
  metrics.py          Newick parser, unrooted Robinson-Foulds, Fitch parsimony +
                      Maddison-Slatkin permutation test
  segment_compare.py  Strain matching across segments, per-segment trees on a shared leaf
                      set, pairwise RF + distance-matrix correlation
  plot_tree.py        Metadata-colored tree figures, scaling curves, accuracy curves,
                      cross-segment heatmaps
data/               Downloaded GenBank files (gitignored)
report/             LaTeX final report: main.tex, references.bib, figures/
Midterm_Checkpoint.ipynb   Midterm notebook snapshot (k=5, unfiltered 100-record toy set)
```

## Method Notes & Caveats

- **k-mers are not canonicalized.** Distances use the strand as deposited in GenBank, which is
  consistent across same-segment influenza records. Reference Mash canonicalizes k-mers with
  their reverse complement; that matters for assemblies of mixed orientation, not here.
- **Unknown metadata is excluded** from the Fitch tests. Records with no `host` or
  `geo_loc_name` qualifier are labeled `Unknown_*` by the loader and dropped from both the
  observed score and the permutation null, so missing data cannot inflate or deflate clustering.
- **Peak memory is measured with `tracemalloc`,** which tracks Python-level allocations. The
  edit-distance path stores one Python big-int per sequence and so reports far less memory than
  the NumPy/SciPy Mash path, even though its runtime is orders of magnitude worse. Compare the
  two on runtime, not on reported memory.
- **Cross-segment matching is by strain name, not by accession.** Records whose strain cannot
  be parsed are dropped from the segment comparison, and a strain is only used when every
  requested segment has it. Comparing all eight segments therefore uses far fewer isolates
  than comparing two or three.
- **A high RF between two segment trees is not proof of reassortment.** Shorter segments (MP,
  NS, ~1 kb) carry fewer informative sites, so some of their disagreement is estimation noise
  rather than a real difference in history. The distance-matrix correlation is the gentler
  statistic to quote alongside RF, and comparing segments of similar length is the fairer
  test of Hypothesis 4.
- **Length filtering** keeps records within `--tolerance` of the median length, which removes
  partial CDS entries that would otherwise dominate edit distances.
- **The Monte Carlo p-value** is `(#null <= observed + 1) / (permutations + 1)`, so the smallest
  reportable p-value with 1,000 permutations is 1/1001.

## References

- Ondov, B.D. et al. (2016). Mash: fast genome and metagenome distance estimation using MinHash.
  *Genome Biology* 17:132.
- Saitou, N. & Nei, M. (1987). The neighbor-joining method. *Molecular Biology and Evolution* 4(4).
- Myers, G. (1999). A fast bit-vector algorithm for approximate string matching based on dynamic
  programming. *Journal of the ACM* 46(3).
- Maddison, W.P. & Slatkin, M. (1991). Null models for the number of evolutionary steps in a
  character on a phylogenetic tree. *Evolution* 45(5).
- Robinson, D.F. & Foulds, L.R. (1981). Comparison of phylogenetic trees. *Mathematical
  Biosciences* 53(1-2).
