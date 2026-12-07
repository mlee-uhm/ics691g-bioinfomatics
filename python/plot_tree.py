import io
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from Bio import Phylo


def plot_tree(newick_str, label_map, title="Neighbor-Joining Tree", save_path=None):
    """
    Render a Newick tree with leaf labels colored by metadata (host or geography).

    Args:
        newick_str: Tree in Newick format.
        label_map: Dict mapping sequence ID -> category (e.g., host_by_id or geo_by_id).
        title: Plot title.
        save_path: Optional file path to save the figure (e.g., 'results/tree_host.png').
    """
    phylo_tree = Phylo.read(io.StringIO(newick_str), "newick")

    categories = sorted(set(label_map.values()))
    palette = list(mcolors.TABLEAU_COLORS.values())
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(categories)}

    label_colors = {
        seq_id: color_map[cat] for seq_id, cat in label_map.items()
    }

    fig, ax = plt.subplots(figsize=(12, 10))
    Phylo.draw(
        phylo_tree,
        axes=ax,
        do_show=False,
        label_colors=label_colors,
    )
    ax.set_title(title)

    handles = [
        mpatches.Patch(color=color_map[cat], label=cat) for cat in categories
    ]
    ax.legend(handles=handles, title="Category", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"Saved figure to {save_path}")
    else:
        plt.show()