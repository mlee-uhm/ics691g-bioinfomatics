import io
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from Bio import Phylo


def plot_tree(
    newick_str,
    color_by_id,
    label_by_id=None,
    title="Neighbor-Joining Tree",
    legend_title="Category",
    save_path=None,
    max_labels=150,
):
    """
    Render a Newick tree with leaves optionally relabeled (e.g., by host) and
    colored by a metadata dictionary (e.g., geography).
    """
    # Create phylogenetic tree
    phylo_tree = Phylo.read(io.StringIO(newick_str), "newick")
    # Get leaf nodes
    terminals = phylo_tree.get_terminals()

    # Color the nodes by color
    categories = sorted({color_by_id.get(t.name, "Unknown") for t in terminals})
    palette = list(mcolors.TABLEAU_COLORS.values()) + list(mcolors.CSS4_COLORS.values())
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(categories)}

    # Rename the leaf nodes and match colors
    label_colors = {}
    for term in terminals:
        orig_id = term.name
        cat = color_by_id.get(orig_id, "Unknown")
        display_name = (
            f"{label_by_id.get(orig_id, 'Unknown')} ({orig_id})"
            if label_by_id is not None
            else orig_id
        )
        term.name = display_name
        label_colors[display_name] = color_map[cat]

    # Beyond a few hundred tips the labels are unreadable and the figure takes minutes to
    # render, so drop the text and color the terminal branches themselves instead
    crowded = len(terminals) > max_labels
    if crowded:
        for term in terminals:
            term.color = label_colors[term.name]

    # Plot the figure
    height = max(8, min(40, len(terminals) * (0.04 if crowded else 0.25)))
    fig, ax = plt.subplots(figsize=(13, height))
    Phylo.draw(
        phylo_tree,
        axes=ax,
        do_show=False,
        label_colors=None if crowded else label_colors,
        label_func=(lambda c: None) if crowded else str,
    )
    if crowded:
        ax.set_ylabel(f"{len(terminals)} tips (labels hidden; branches colored by {legend_title.lower()})")
    ax.set_title(title)

    # Create legend
    handles = [mpatches.Patch(color=color_map[cat], label=cat) for cat in categories]
    ax.legend(
        handles=handles,
        title=legend_title,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        fontsize=8,
    )
    plt.tight_layout()

    # Save the image (a tall crowded tree at 300 dpi would be a huge file)
    if save_path:
        parent = os.path.dirname(save_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        plt.savefig(save_path, dpi=150 if crowded else 300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved figure to {save_path}")
    else:
        plt.show()


def plot_scaling_curves(results, save_path=None):
    """
    Plot empirical runtime (Mash O(N^2) vs NJ O(N^3)) and peak memory on log-log axes
    with theoretical reference slopes.
    """
    # Get the values we are going to plot
    ns = np.array([r["n_seqs"] for r in results], dtype=float)
    t_dist = np.array([r["distance_time_sec"] for r in results], dtype=float)
    t_nj = np.array([r["nj_time_sec"] for r in results], dtype=float)
    mem_mb = np.array([r["peak_memory_mb"] for r in results], dtype=float)

    # Graph on log-log axis
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

    ax1.loglog(ns, t_dist, "o-", label="Mash Distance (measured)")
    ax1.loglog(ns, t_nj, "s-", label="Neighbor-Joining (measured)")

    # Anchor theoretical O(N^2) and O(N^3) reference curves at the largest N
    ref_n2 = t_dist[-1] * (ns / ns[-1]) ** 2
    ref_n3 = t_nj[-1] * (ns / ns[-1]) ** 3
    ax1.loglog(ns, ref_n2, "--", alpha=0.5, label=r"$O(N^2)$ reference")
    ax1.loglog(ns, ref_n3, ":", alpha=0.5, label=r"$O(N^3)$ reference")

    ax1.set_xlabel("Number of Sequences (N)")
    ax1.set_ylabel("Runtime (seconds)")
    ax1.set_title("Runtime Scaling: Distance vs. Neighbor-Joining")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend()

    ax2.plot(ns, mem_mb, "D-", color="tab:green")
    ax2.set_xlabel("Number of Sequences (N)")
    ax2.set_ylabel("Peak Memory (MB)")
    ax2.set_title("Peak Memory Scaling")
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    if save_path:
        parent = os.path.dirname(save_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved scaling plot to {save_path}")
    else:
        plt.show()

def plot_segment_comparison(
    segments,
    rf_matrix,
    corr_matrix=None,
    corr_label="Spearman rho (distance matrices)",
    title="Cross-Segment Tree Comparison",
    save_path=None,
):
    """
    Heatmap of pairwise normalized Robinson-Foulds distance between per-segment trees,
    optionally beside a matrix-correlation heatmap of the same segment pairs.
    """
    panels = 1 if corr_matrix is None else 2
    fig, axes = plt.subplots(1, panels, figsize=(6.5 * panels, 5.6), squeeze=False)
    axes = axes[0]

    specs = [(axes[0], np.asarray(rf_matrix), "Normalized RF distance", "magma_r", 0.0, None)]
    if corr_matrix is not None:
        specs.append((axes[1], np.asarray(corr_matrix), corr_label, "viridis", None, 1.0))

    for ax, mat, label, cmap, vmin, vmax in specs:
        finite = mat[np.isfinite(mat)]
        lo = vmin if vmin is not None else (float(finite.min()) if finite.size else 0.0)
        hi = vmax if vmax is not None else (float(finite.max()) if finite.size else 1.0)
        if hi <= lo:
            hi = lo + 1e-9
        im = ax.imshow(mat, cmap=cmap, vmin=lo, vmax=hi)
        ax.set_xticks(range(len(segments)), segments, rotation=45, ha="right")
        ax.set_yticks(range(len(segments)), segments)
        ax.set_title(label)
        # Annotate each cell, switching text color on dark backgrounds
        span = hi - lo
        for i in range(len(segments)):
            for j in range(len(segments)):
                val = mat[i, j]
                if not np.isfinite(val):
                    continue
                shade = (val - lo) / span
                ax.text(
                    j,
                    i,
                    f"{val:.2f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color="white" if shade > 0.6 else "black",
                )
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle(title)
    plt.tight_layout()

    if save_path:
        parent = os.path.dirname(save_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved segment comparison plot to {save_path}")
    else:
        plt.show()


def plot_accuracy_curves(results, save_path=None):
    """
    Plot normalized Robinson-Foulds distance to the reference tree against k-mer size,
    with one line per sketch size (exact Jaccard shown as "exact").
    """
    by_sketch = {}
    for r in results:
        by_sketch.setdefault(r["sketch_size"], []).append((r["k"], r["normalized_rf"]))

    # Put "exact" last so the legend reads from smallest to largest sketch
    def order(key):
        return (key == "exact", int(key) if key != "exact" else 0)

    fig, ax = plt.subplots(figsize=(8, 5))
    for sketch in sorted(by_sketch, key=order):
        pts = sorted(by_sketch[sketch])
        label = "exact (all k-mers)" if sketch == "exact" else f"s = {sketch}"
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", label=label)

    ax.set_xlabel("k-mer size (k)")
    ax.set_ylabel("Normalized RF distance to reference tree")
    ax.set_title("Mash Tree Accuracy vs. k and Sketch Size")
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.3)
    ax.legend(title="Sketch size")
    plt.tight_layout()

    if save_path:
        parent = os.path.dirname(save_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved accuracy plot to {save_path}")
    else:
        plt.show()
