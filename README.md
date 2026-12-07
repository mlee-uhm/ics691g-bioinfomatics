# H5Nx Alignment-Free Phylogenetics (Mash + Neighbor-Joining)

A command-line bioinformatics pipeline written from scratch in Python to fetch homologous Influenza A (H5Nx) viral gene segments from NCBI Entrez, compute alignment-free Mash distances (exact and MinHash-sketched), reconstruct phylogenetic trees via Neighbor-Joining, and quantitatively evaluate tree accuracy, metadata clustering, and computational scaling.

## Scientific & Algorithmic Hypotheses

1. **Biological Clade Structure:** Within a single homologous Influenza A segment (e.g., Segment 4 hemagglutinin, ~1,700 bp), H5Nx isolates exhibit statistically significant phylogenetic clustering by geographic region and host species (quantified via Fitch parsimony transitions compared against a 1,000-permutation null distribution).
2. **Alignment-Free Accuracy vs. $k$-mer & Sketch Size:** Short $k$-mers (e.g., $k=5$, only $4^5 = 1,024$ possible words) suffer severe random k-mer collisions on ~1.7 kb gene segments, degrading tree topology. Increasing $k$ to $11\text{–}15$ and using moderate MinHash sketch sizes ($s \ge 500$) substantially reduces normalized Robinson-Foulds (RF) distance relative to full k-mer or multiple-sequence-alignment (MSA) reference trees.
3. **Computational Scaling on HPC (KOA):** As sequence count $N$ scales into the thousands, pairwise Mash distance computation scales as $O(N^2)$ while Neighbor-Joining tree reconstruction dominates total runtime at $O(N^3)$.

## Installation

```bash
pip install -r requirements.txt