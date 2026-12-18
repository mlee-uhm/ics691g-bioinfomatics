"""Offline smoke test: confirms the environment can run the pipeline, without touching NCBI.

Builds a handful of random related sequences, computes Mash (exact and MinHash) and edit
distances, reconstructs Neighbor-Joining trees, compares them with Robinson-Foulds, and
renders a figure with the non-interactive backend. Takes a few seconds.

    python check_install.py
"""

import os
import sys
import tempfile

os.environ.setdefault("MPLBACKEND", "Agg")


def main():
    print(f"Python {sys.version.split()[0]} at {sys.executable}")
    if sys.version_info < (3, 10):
        sys.exit("Python 3.10 or newer is required.")

    try:
        import Bio
        import matplotlib
        import numpy as np
        import scipy
    except ImportError as exc:
        sys.exit(f"Missing dependency ({exc.name}). Run ./setup.sh or "
                 "'python -m pip install -r requirements.txt'.")

    print(f"numpy {np.__version__}, scipy {scipy.__version__}, "
          f"biopython {Bio.__version__}, matplotlib {matplotlib.__version__}")

    import matplotlib.pyplot as plt

    from phylo.edit_distance import edit_distance_matrix
    from phylo.kmer_distance import kmer_distance_matrix
    from phylo.metrics import robinson_foulds
    from phylo.neighbor_joining import neighbor_joining

    # A tiny "phylogeny": two clades of mutated copies of one random ancestor
    rng = np.random.default_rng(0)
    bases = np.array(list("ACGT"))
    ancestor = rng.choice(bases, size=600)

    def mutate(seq, rate):
        seq = seq.copy()
        hits = rng.random(seq.size) < rate
        seq[hits] = rng.choice(bases, size=hits.sum())
        return seq

    clades = [mutate(ancestor, 0.10), mutate(ancestor, 0.10)]
    seqs, labels = [], []
    for c, root in enumerate(clades):
        for i in range(4):
            seqs.append("".join(mutate(root, 0.02)))
            labels.append(f"clade{c}_{i}")

    trees = {}
    for name, D in (
        ("mash exact", kmer_distance_matrix(seqs, k=11)),
        ("mash sketch", kmer_distance_matrix(seqs, k=11, sketch_size=200)),
        ("edit", edit_distance_matrix(seqs)),
    ):
        if D.shape != (len(seqs), len(seqs)) or not np.allclose(D, D.T):
            sys.exit(f"{name}: distance matrix has the wrong shape or is not symmetric.")
        trees[name] = neighbor_joining(labels, D).newick()
        print(f"  {name:<12} distance matrix + NJ tree OK")

    rf = robinson_foulds(trees["mash exact"], trees["edit"])
    print(f"  Robinson-Foulds (mash vs edit): normalized RF = {rf['normalized_rf']:.2f} (random data, any value is fine)")

    with tempfile.TemporaryDirectory() as tmp:
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        fig.savefig(os.path.join(tmp, "check.png"))
        plt.close(fig)
    print("  matplotlib can write figures")

    print("\nAll checks passed. Next, try a small real run (downloads ~100 records from NCBI):")
    print("  python main.py --segment HA --entries 100 --k 11 --save-dir results/quickstart")


if __name__ == "__main__":
    main()
