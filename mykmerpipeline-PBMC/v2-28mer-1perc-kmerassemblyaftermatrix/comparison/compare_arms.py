#!/usr/bin/env python3
"""Compare each v2 arm's partition against the two standing references:
the standard gene-based pipeline and the default v1-28mer-1perc k-mer arm.

Usage: compare_arms.py <out_dir> <std_csv> <v1_csv> <name>=<clusters.csv> ...
"""
import os, sys, json, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1]; STD = sys.argv[2]; V1 = sys.argv[3]
ARMS = [a.split("=", 1) for a in sys.argv[4:]]
os.makedirs(OUT, exist_ok=True)

def norm(b):
    return b.split("-")[0].strip('"')

def read_two(path, kcol, vcol):
    import csv
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            out[norm(row[kcol])] = row[vcol]
    return out

def contingency(a, b, keys):
    la = sorted({a[k] for k in keys}); lb = sorted({b[k] for k in keys})
    ia = {v: i for i, v in enumerate(la)}; ib = {v: i for i, v in enumerate(lb)}
    M = np.zeros((len(la), len(lb)), dtype=np.int64)
    for k in keys:
        M[ia[a[k]], ib[b[k]]] += 1
    return M, la, lb

def ari(M):
    from math import comb
    n = M.sum()
    s_ij = sum(comb(int(x), 2) for x in M.ravel())
    s_i = sum(comb(int(x), 2) for x in M.sum(1))
    s_j = sum(comb(int(x), 2) for x in M.sum(0))
    exp = s_i * s_j / comb(int(n), 2)
    mx = 0.5 * (s_i + s_j)
    return (s_ij - exp) / (mx - exp) if mx != exp else 0.0

def nmi(M):
    n = M.sum(); P = M / n
    pi = P.sum(1); pj = P.sum(0)
    nz = P > 0
    mi = float((P[nz] * np.log(P[nz] / np.outer(pi, pj)[nz])).sum())
    hi = -float((pi[pi > 0] * np.log(pi[pi > 0])).sum())
    hj = -float((pj[pj > 0] * np.log(pj[pj > 0])).sum())
    return mi / np.sqrt(hi * hj) if hi > 0 and hj > 0 else 0.0

std = read_two(STD, "Barcode", "CellType")
stdg = read_two(STD, "Barcode", "GeneralCellType")
v1 = read_two(V1, "Barcode", "cluster") if os.path.exists(V1) else {}
print(f"standard reference: {len(std):,} barcodes; v1 arm: {len(v1):,} barcodes", flush=True)

rows = []
for name, path in ARMS:
    cl = read_two(path, "Barcode", "cluster")
    umap = {}
    import csv as _csv
    with open(path, newline="") as fh:
        for r in _csv.DictReader(fh):
            umap[norm(r["Barcode"])] = (float(r["UMAP_1"]), float(r["UMAP_2"]))
    for ref_name, ref in (("standard_CellType", std), ("standard_GeneralCellType", stdg),
                          ("v1_28mer_1perc", v1)):
        keys = sorted(set(cl) & set(ref))
        if len(keys) < 100:
            print(f"  {name} vs {ref_name}: only {len(keys)} shared barcodes — skipped", flush=True)
            continue
        M, la, lb = contingency(cl, ref, keys)
        rows.append(dict(arm=name, reference=ref_name, n_shared=len(keys),
                         n_clusters_arm=len(la), n_groups_ref=len(lb),
                         ARI=round(ari(M), 4), NMI=round(nmi(M), 4)))
        print(f"  {name} vs {ref_name}: n={len(keys):,} ARI={ari(M):.4f} NMI={nmi(M):.4f}",
              flush=True)
        if ref_name == "standard_CellType":
            np.savetxt(f"{OUT}/{name}__contingency_vs_standard.csv",
                       M, fmt="%d", delimiter=",",
                       header="," .join(lb), comments="cluster," )
            with open(f"{OUT}/{name}__contingency_vs_standard.csv", "w") as fh:
                fh.write("cluster," + ",".join(lb) + "\n")
                for i, c in enumerate(la):
                    fh.write(c + "," + ",".join(str(int(x)) for x in M[i]) + "\n")
            # figure: UMAP by cluster + row-normalised contingency
            fig, axes = plt.subplots(1, 2, figsize=(15, 6))
            ks = [k for k in keys]
            xs = np.array([umap[k][0] for k in ks]); ys = np.array([umap[k][1] for k in ks])
            labs = np.array([cl[k] for k in ks])
            for u in sorted(set(labs), key=lambda z: int(z) if z.isdigit() else z):
                m = labs == u
                axes[0].scatter(xs[m], ys[m], s=2, label=u, rasterized=True)
            axes[0].set_xlabel("UMAP 1"); axes[0].set_ylabel("UMAP 2")
            axes[0].set_title(f"{name}\n{len(set(labs))} clusters, {len(ks):,} cells")
            axes[0].legend(markerscale=5, fontsize=7, frameon=False, ncol=2)
            Mn = M / np.maximum(M.sum(1, keepdims=True), 1)
            im = axes[1].imshow(Mn, aspect="auto", cmap="viridis", vmin=0, vmax=1)
            axes[1].set_xticks(range(len(lb))); axes[1].set_xticklabels(lb, rotation=90, fontsize=7)
            axes[1].set_yticks(range(len(la))); axes[1].set_yticklabels(la, fontsize=8)
            axes[1].set_xlabel("standard-pipeline CellType"); axes[1].set_ylabel("arm cluster")
            axes[1].set_title(f"row-normalised overlap\nARI {ari(M):.3f}  NMI {nmi(M):.3f}")
            fig.colorbar(im, ax=axes[1], fraction=0.03)
            fig.tight_layout()
            fig.savefig(f"{OUT}/{name}__vs_standard.png", dpi=180)
            plt.close(fig)

with open(f"{OUT}/agreement.csv", "w") as fh:
    fh.write("arm,reference,n_shared,n_clusters_arm,n_groups_ref,ARI,NMI\n")
    for r in rows:
        fh.write(",".join(str(r[k]) for k in
                 ("arm", "reference", "n_shared", "n_clusters_arm",
                  "n_groups_ref", "ARI", "NMI")) + "\n")

# cross-arm summary bar chart against the standard CellType partition
sel = [r for r in rows if r["reference"] == "standard_CellType"]
if sel:
    fig, ax = plt.subplots(figsize=(max(6, 1.6 * len(sel)), 4.5))
    names = [r["arm"] for r in sel]
    ax.bar(names, [r["ARI"] for r in sel], color="#4C72B0", label="ARI")
    ax.bar(names, [r["NMI"] for r in sel], color="#DD8452", alpha=0.6, width=0.5, label="NMI")
    for i, r in enumerate(sel):
        ax.text(i, r["ARI"], f"{r['ARI']:.3f}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("agreement with standard-pipeline CellType")
    ax.set_title("v2 variant arms vs the standard gene-based pipeline")
    ax.legend(frameon=False)
    plt.xticks(rotation=20, ha="right")
    fig.tight_layout(); fig.savefig(f"{OUT}/arms_vs_standard.png", dpi=180); plt.close(fig)
json.dump(rows, open(f"{OUT}/agreement.json", "w"), indent=1)
print("COMPARE_DONE", flush=True)
