"""Matplotlib figures: colored NJ trees, scaling curves, accuracy curves and segment heatmaps."""

import io
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from collections import Counter

from Bio import Phylo

# Ten colors chosen to stay distinct from each other, from black internal branches and from
# the two greys below (Tableau 10 minus its grey, plus a dark teal). The most frequent
# category always gets the first one.
CATEGORY_PALETTE = [
    "#1f77b4",  # blue
    "#ff7f0e",  # orange
    "#2ca02c",  # green
    "#d62728",  # red
    "#9467bd",  # purple
    "#8c564b",  # brown
    "#e377c2",  # pink
    "#bcbd22",  # olive
    "#17becf",  # cyan
    "#005f5f",  # dark teal
]
OTHER_COLOR = "#7f7f7f"  # mid grey: real categories outside the top ten
MISSING_COLOR = "#d3d3d3"  # light grey: no metadata recorded


def is_missing_category(value):
    """True for the loader's placeholders (Unknown_Region, Unknown_Host) and blank values.

    Mirrors the rule fitch_parsimony_test uses to skip tips, so the figures and the test
    agree on which tips have no metadata.
    """
    low = str(value).strip().lower()
    return low in ("", "n/a", "none") or low.startswith("unknown")


def _color_uniform_clades(clade, tip_category, color_of):
    """Color each internal clade whose known-metadata tips all share one category.

    Returns the set of known categories below `clade`. Tips are left for the caller.
    """
    if clade.is_terminal():
        cat = tip_category.get(clade.name, "Unknown")
        return set() if is_missing_category(cat) else {cat}
    cats = set()
    for child in clade.clades:
        cats |= _color_uniform_clades(child, tip_category, color_of)
    if len(cats) == 1:
        clade.color = color_of(next(iter(cats)))
    elif not cats:
        clade.color = color_of("Unknown")
    else:
        clade.color = "black"
    return cats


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

    # Missing metadata ("Unknown_Region", "Unknown_Host", ...) is not a category: Fitch
    # parsimony skips it, so it is drawn in light grey and kept out of the legend. Only the
    # most frequent categories get their own color; the rest share an "Other" color, so the
    # palette never runs into near-white or near-duplicate CSS colors.
    raw_cats = [color_by_id.get(t.name, "Unknown") for t in terminals]
    counts = Counter(c for c in raw_cats if not is_missing_category(c))
    n_missing = sum(1 for c in raw_cats if is_missing_category(c))
    ranked = [cat for cat, _ in counts.most_common()]
    if len(ranked) > len(CATEGORY_PALETTE):
        shown = ranked[: len(CATEGORY_PALETTE) - 1]
        other = set(ranked[len(shown):])
    else:
        shown, other = ranked, set()
    # Most frequent category first, so the dominant one gets the strongest color
    color_map = {cat: CATEGORY_PALETTE[i] for i, cat in enumerate(shown)}

    def color_of(cat):
        """Map a category to its color (grey for missing or rare categories)."""
        if is_missing_category(cat):
            return MISSING_COLOR
        return color_map.get(cat, OTHER_COLOR)

    # Rename the leaf nodes and match colors
    label_colors = {}
    tip_category = {}
    for term in terminals:
        orig_id = term.name
        cat = color_by_id.get(orig_id, "Unknown")
        tip_category[orig_id] = cat
        display_name = (
            f"{label_by_id.get(orig_id, 'Unknown')} ({orig_id})"
            if label_by_id is not None
            else orig_id
        )
        term.name = display_name
        label_colors[display_name] = color_of(cat)

    # Beyond a few hundred tips the labels are unreadable and the figure takes minutes to
    # render, so drop the text and color the terminal branches themselves instead
    crowded = len(terminals) > max_labels
    if crowded:
        # Color an internal branch when every tip below it with known metadata shares one
        # category, so single-category clades read as blocks of color instead of black
        _color_uniform_clades(phylo_tree.root, tip_category, color_of)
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
        ax.set_ylabel(
            f"{len(terminals)} tips (labels hidden; a branch is colored when all tips below it "
            f"share one {legend_title.lower()})"
        )
    ax.set_title(title)

    # Create legend
    handles = [mpatches.Patch(color=color_map[cat], label=f"{cat} ({counts[cat]})") for cat in shown]
    if other:
        n_other = sum(counts[c] for c in other)
        handles.append(
            mpatches.Patch(color=OTHER_COLOR, label=f"Other ({len(other)} categories, {n_other})")
        )
    legend = ax.legend(
        handles=handles,
        title=legend_title,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        fontsize=8,
    )
    if n_missing:
        # A note under the legend, not a legend entry: missing metadata is not a category
        legend.get_title().set_multialignment("left")
        ax.annotate(
            f"{n_missing} tip{'s' if n_missing != 1 else ''} with no recorded "
            f"{legend_title.lower()}\n"
            "drawn in light grey (excluded from Fitch test)",
            xy=(0, 0),
            xycoords=legend,
            xytext=(2, -4),
            textcoords="offset points",
            va="top",
            fontsize=7,
            color="dimgray",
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

    # One spec per panel: (axes, matrix, title, colormap, vmin, vmax)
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
    # Group (k, RF) points by sketch size, one line per sketch size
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
