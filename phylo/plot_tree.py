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

    # Plot the figure
    height = max(8, min(40, len(terminals) * 0.25))
    fig, ax = plt.subplots(figsize=(13, height))
    Phylo.draw(
        phylo_tree,
        axes=ax,
        do_show=False,
        label_colors=label_colors,
    )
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

    # Save the image
    if save_path:
        parent = os.path.dirname(save_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved figure to {save_path}")
    else:
        plt.show()

# 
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