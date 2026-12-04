#!/usr/bin/env python3
"""
Step 13: render the evolutionary tree with Ben's exact style (a faithful copy of his
pug_enzyme_evolution.ipynb tree code): semi-transparent kingdom colours,
"species|gene" leaf labels, legend, line width 3, scale 200.

Only two things are adapted: the tree file path and the leaf-label field
selection (our leaves are "species|accession|gene", so we show fields 0 and 2).

Usage (from the repo root):
  python3 13_render_tree_ben_style.py <gene>
"""

import argparse
import os
import sys

from ete3 import Tree, TreeStyle, NodeStyle, TextFace

# goi.py lives at the repo root, one level above this folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import goi

KINGDOM_COLORS = {
    "Fungi": "#e7eb6e",
    "Metazoa": "#ff220e68",
    "Plantae": "#2ca02c86",
    "Bacteria": "#8bedf1",
    "Archaea": "#f778d1",
}

def read_focused_accessions(gene):
    """Return the set of accessions in the focused list (bolded in the tree).

    The focused list is the single source of truth for "important" homologs:
    it already includes the GOI, the anchors and every characterised homolog,
    so there is nothing extra to hardcode here.
    """
    path = f"{gene}/1_homologs/focused_list.tsv"
    accessions = set()
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = header.index("uniprot_ac")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > idx and parts[idx]:
                accessions.add(parts[idx])
    return accessions

# species code -> kingdom (21 model species + anchor species).
KINGDOM = {
    "SCHPO": "Fungi", "SCHJY": "Fungi", "YEAST": "Fungi", "YARLI": "Fungi",
    "CANAL": "Fungi", "NEUCR": "Fungi",
    "HUMAN": "Metazoa", "MOUSE": "Metazoa", "RAT": "Metazoa", "DANRE": "Metazoa",
    "XENLA": "Metazoa", "DROME": "Metazoa", "WORM": "Metazoa",
    "ARATH": "Plantae", "MAIZE": "Plantae", "CHLRE": "Plantae", "MARPO": "Plantae",
    "BACSU": "Bacteria", "ECOLI": "Bacteria",
    "SACS2": "Archaea", "THEKO": "Archaea",
    "MACFA": "Metazoa", "SPHSK": "Bacteria", "AZOBR": "Bacteria",
    "MYCTU": "Bacteria", "STRCO": "Bacteria",
}


def to_qt_color(color):
    """Qt reads 8-digit hex as #AARRGGBB; convert from CSS-style #RRGGBBAA."""
    if len(color) == 9:
        return "#" + color[7:9] + color[1:7]
    return color


def to_text_color(color, factor=0.6):
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "#{:02x}{:02x}{:02x}".format(int(r * factor), int(g * factor), int(b * factor))


def leaf_kingdom(leaf):
    return KINGDOM.get(leaf.name.split("|")[0])


def leaf_label(leaf):
    # our leaves are "species|accession|gene"; Ben shows "species|gene"
    parts = leaf.name.split("|")
    return "|".join([parts[0], parts[2]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gene", choices=sorted(goi.load_goi()))
    args = ap.parse_args()
    gene = args.gene

    treefile = f"{gene}/2_phylogeny/concatenated_families/concatenated_families_tree.treefile"
    t = Tree(treefile, format=1)  # format=1 reads internal support labels
    t.ladderize()

    focused = read_focused_accessions(gene)

    LINE_WIDTH = 3
    default_color = "#000000"

    for node in t.traverse():
        kingdoms = {leaf_kingdom(leaf) for leaf in node.iter_leaves()}
        if len(kingdoms) == 1 and None not in kingdoms:
            kingdom_name = next(iter(kingdoms))
            color = to_qt_color(KINGDOM_COLORS[kingdom_name])
            text_color = to_text_color(KINGDOM_COLORS[kingdom_name][:7])
        else:
            color = default_color
            text_color = default_color

        ns = NodeStyle()
        ns["size"] = 0
        ns["hz_line_color"] = color
        ns["vt_line_color"] = color
        ns["hz_line_width"] = LINE_WIDTH
        ns["vt_line_width"] = LINE_WIDTH
        node.set_style(ns)

        if node.is_leaf():
            accession = node.name.split("|")[1] if "|" in node.name else ""
            bold = accession in focused
            node.add_face(TextFace(leaf_label(node), fsize=10, fgcolor=text_color, bold=bold),
                          column=0, position="branch-right")
        elif not node.is_root() and node.name:
            node.add_face(TextFace(node.name.split("/")[0], fsize=6, fgcolor="#555555"),
                          column=0, position="branch-top")

    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_scale = True
    ts.legend_position = 2  # 2 = top-right (ete3: 1=top-left, 2=top-right)
    for kingdom, color in KINGDOM_COLORS.items():
        legend_face = TextFace(f"  {kingdom}  ", fsize=10)
        legend_face.background.color = to_qt_color(color)
        ts.legend.add_face(legend_face, column=0)
    ts.scale = 200

    os.makedirs(f"{gene}/2_phylogeny/concatenated_families", exist_ok=True)
    out = f"{gene}/2_phylogeny/concatenated_families/concatenated_families_tree_ben_style.svg"
    t.render(out, tree_style=ts)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
