#!/usr/bin/env python3
import sys, csv
import numpy as np
import matplotlib.pyplot as plt
from ete3 import Tree

def read_id_to_label(path): #get protein full name from the syn id
    mapping, order = {}, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) == 1:
                pid, label = parts[0], parts[0]
            else:
                pid, label = parts[0], parts[1].strip()
            if pid not in mapping:
                mapping[pid] = label
                order.append(pid)
    return mapping, order

def tree_present_ids(tree, ids):
    present = {l.name for l in tree.iter_leaves()}
    keep    = [x for x in ids if x in present]
    miss    = [x for x in ids if x not in present]
    if miss:
        sys.stderr.write(f"missing:  ({len(miss)}): "
                         f"{', '.join(miss[:10])}{'…' if len(miss)>10 else ''}\n")
    return keep

def order_by_tree(tree, ids):
    has = set(ids)
    return [leaf.name for leaf in tree.iter_leaves() if leaf.name in has]

def distance_matrix(tree, ids, topology_only=False):
    node = {l.name: l for l in tree.iter_leaves()}
    n = len(ids)
    M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i+1, n):
            d = tree.get_distance(node[ids[i]], node[ids[j]], topology_only=topology_only)
            M[i, j] = M[j, i] = d
    return M

def save_matrix_tsv(labels, M, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label"] + labels)
        for i, lab in enumerate(labels):
            w.writerow([lab] + list(M[i]))

SUFFIX = " [synthetic bacterium JCVI-Syn3A]"
def strip_suffix(label):  #remove  [synthetic bacterium JCVI-Syn3A] to make the names shorter
    return label.replace(SUFFIX, "")

def plot_heatmap(labels, M, title, out_prefix):
    short_labels = [strip_suffix(l) for l in labels]
    fig_w = max(8, 0.30 * len(short_labels))
    fig_h = max(7, 0.30 * len(short_labels))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    im = ax.imshow(M, interpolation="nearest", aspect="equal")
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.set_ylabel("distance", rotation=90, va="center")

    ax.set_xticks(np.arange(len(short_labels)))
    ax.set_yticks(np.arange(len(short_labels)))
    ax.set_xticklabels(short_labels, rotation=90, fontsize=10)
    ax.set_yticklabels(short_labels, fontsize=10)

    ax.set_title(title, pad=10)
    ax.set_xlim(-0.5, len(short_labels)-0.5)
    ax.set_ylim(len(short_labels)-0.5, -0.5)
    plt.tight_layout()

    plt.savefig(out_prefix + ".png", dpi=300)
    plt.savefig(out_prefix + ".pdf")  #
    plt.close(fig)

def top_k_pairs(M, labels, k=10): #get the largest distances distances
    n = len(labels)
    iu = np.triu_indices(n, k=1)
    vals = M[iu]
    order = np.argsort(vals)[::-1]  #
    out = []
    for idx in order[:k]:
        i, j = iu[0][idx], iu[1][idx]
        out.append((labels[i], labels[j], float(vals[idx])))
    return out

def bottom_k_pairs(M, labels, k=10, exclude_zero=True): #get the smallest distances -> closest evolutioanry relationships
    n = len(labels)
    iu = np.triu_indices(n, k=1)
    vals = M[iu]
    if exclude_zero:
        mask = vals > 0
        iu = (iu[0][mask], iu[1][mask])
        vals = vals[mask]
    order = np.argsort(vals)
    out = []
    for idx in order[:k]:
        i, j = iu[0][idx], iu[1][idx]
        out.append((labels[i], labels[j], float(vals[idx])))
    return out

def write_pairs_tsv(pairs, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label1", "label2", "distance"])
        for a, b, d in pairs:
            w.writerow([a, b, d])

def write_all_pairs(M, labels, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label1", "label2", "distance"])
        n = len(labels)
        for i in range(n):
            for j in range(i+1, n):
                w.writerow([labels[i], labels[j], float(M[i, j])])

def main(nwk_path, ribo_txt, out_prefix):
    T = Tree(nwk_path, format=1)
    id2label, id_order = read_id_to_label(ribo_txt)

    ids_present = tree_present_ids(T, id_order)
    if len(ids_present) < 2:
        sys.stderr.write("not enough ids\n")
        sys.exit(1)

    ids = order_by_tree(T, ids_present)        
    labels = [id2label.get(x, x) for x in ids] 

    #matrices
    M_pat = distance_matrix(T, ids, topology_only=False)
    M_top = distance_matrix(T, ids, topology_only=True)

    save_matrix_tsv(labels, M_pat, f"{out_prefix}.patristic_matrix_labeled.tsv")
    write_all_pairs(M_pat, labels, f"{out_prefix}.patristic_all_pairs.tsv")
    # heatmaps
    plot_heatmap(labels, M_pat, "Patristic distance (branch-length sum)", f"{out_prefix}.patristic_heatmap")

    top10_pat    = top_k_pairs(M_pat, labels, k=10)
    bottom10_pat = bottom_k_pairs(M_pat, labels, k=10, exclude_zero=True)
    write_pairs_tsv(bottom10_pat, f"{out_prefix}.patristic_bottom10.tsv")

    def phead(msg): print("\n" + msg)
    phead("10 lowest patristic distance pairs:")
    for a,b,d in bottom10_pat:
        print(f"  {strip_suffix(a)} <> {strip_suffix(b)}    {d:.6f}")

    sys.stderr.write("everything done!\n")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("usage: python ribosomal_heatmaps_annotated.py tree.nwk ribosomal_proteins.txt out_prefix")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3])

