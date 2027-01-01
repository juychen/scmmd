#!/usr/bin/env python
"""
Check whether MAST-significant peaks (region-level MC-vs-MW DAR) can
separate the snATAC libraries.

Features : union of BH<0.05 peaks from dar/region_peak_f01_20k (62,292)
Samples  : the 18 snATAC libraries (obs$sample in subset/{REGION}_20k_counts.h5ad)
Counts   : per-library pseudobulk = sum of per-cell counts over the feature peaks
Outputs  : /data2st1/junyi/output/atac1112/dar/region_peak_f01_20k/pseudobulk_18lib/
"""
import csv
import json
import os

import numpy as np
from scipy import sparse

BASE = "/data2st1/junyi/output/atac1112"
OUT = f"{BASE}/dar/region_peak_f01_20k/pseudobulk_18lib"
REGIONS = ["PFC", "AMY", "HIP"]
SIG_DIR = f"{BASE}/dar/region_peak_f01_20k"
CUTS = {"PFC": 0.0043947, "AMY": 0.0013848, "HIP": 0.0017162}


def read_strings(ds):
    return [x.decode() if isinstance(x, bytes) else x for x in ds[:]]


def load_region(reg):
    """Return X (csr counts), sample codes/cats, total_counts, var names."""
    import h5py

    p = f"{BASE}/subset/{reg}_20k_counts.h5ad"
    f = h5py.File(p, "r")
    var = read_strings(f["var"]["_index"])
    X = f["X"]
    shape = tuple(int(v) for v in X.attrs["shape"])
    M = sparse.csr_matrix(
        (X["data"][:].astype(np.float32), X["indices"][:], X["indptr"][:]),
        shape=shape,
    )
    obs = f["obs"]
    samp = obs["sample"]
    cats = read_strings(samp["categories"])
    codes = samp["codes"][:]
    tc = obs["total_counts"][:]
    f.close()
    M.eliminate_zeros()
    return M, cats, codes, tc, var


def main():
    os.makedirs(OUT, exist_ok=True)

    # --- per-region significant peaks -------------------------------------
    feats = []  # (region, peak, coef, p)
    for reg in REGIONS:
        path = f"{SIG_DIR}/tmp.degene.result.region_peak_f01_20k_{reg}.csv"
        with open(path) as fh:
            for r in csv.DictReader(fh):
                p = float(r["Pr(>Chisq)"])
                if p <= CUTS[reg]:
                    feats.append((reg, r["primerid"], float(r["coef"]), p))
    print(f"features: {len(feats)}", flush=True)
    feat_names = [f[1] for f in feats]
    region_of = np.array([f[0] for f in feats])

    samples = []  # sample label -> index
    counts = {}  # sample -> np.array over features (float32)
    meta = []

    for reg in REGIONS:
        M, cats, codes, tc, var = load_region(reg)
        print(f"{reg}: X {M.shape} nnz={M.nnz}", flush=True)
        var_idx = {v: i for i, v in enumerate(var)}
        rows = np.array([var_idx.get(n, -1) for n in feat_names], dtype=np.int64)
        keep = (rows >= 0) & (region_of == reg)
        r_rows = rows[keep]
        fidx = np.where(keep)[0]
        # per-sample sums
        for c, name in enumerate(cats):
            sel = codes == c
            if sel.sum() == 0:
                continue
            sub = M[sel][:, r_rows]
            v = np.asarray(sub.sum(axis=0)).ravel().astype(np.float32)
            # store
            vec = np.zeros(len(feats), dtype=np.float32)
            vec[fidx] = v
            counts[name] = vec
            meta.append(
                dict(
                    sample=name,
                    region=reg,
                    n_cells=int(sel.sum()),
                    total_fragments=float(tc[sel].sum()),
                    n_features_nonzero=int((v > 0).sum()),
                )
            )
    names = [m["sample"] for m in meta]
    C = np.vstack([counts[n] for n in names])  # samples x features
    print("matrix", C.shape, "total counts", C.sum(), flush=True)

    # --- normalization ----------------------------------------------------
    tot = np.array([m["total_fragments"] for m in meta])
    cpm = C / tot[:, None] * 1e6
    cpm_l = np.log1p(cpm)

    # z-score per feature across samples (only features detected in >=2 samples)
    nz = (C > 0).sum(axis=0)
    keep_feat = nz >= 2
    mu = cpm_l[:, keep_feat].mean(axis=0)
    sd = cpm_l[:, keep_feat].std(axis=0)
    sd[sd == 0] = 1.0
    Z = (cpm_l[:, keep_feat] - mu) / sd
    print("Z", Z.shape, flush=True)

    # --- PCA --------------------------------------------------------------
    from sklearn.decomposition import PCA

    pca = PCA(n_components=min(10, Z.shape[0] - 1), random_state=0)
    P = pca.fit_transform(Z)
    print("explained", np.round(pca.explained_variance_ratio_[:5], 3).tolist(), flush=True)

    # --- write tables -----------------------------------------------------
    with open(f"{OUT}/features.tsv", "w") as fh:
        fh.write("region\tpeak\tcoef\tp\n")
        for reg, name, coef, p in feats:
            fh.write(f"{reg}\t{name}\t{coef:.6f}\t{p:.6g}\n")

    with open(f"{OUT}/samples.tsv", "w") as fh:
        fh.write("sample\tregion\tcondition\tn_cells\ttotal_fragments\tn_features_nonzero\tPC1\tPC2\tPC3\n")
        for i, m in enumerate(meta):
            cond = "MC" if m["sample"].startswith("MC") else "MW"
            fh.write(
                f"{m['sample']}\t{m['region']}\t{cond}\t{m['n_cells']}\t{m['total_fragments']:.0f}"
                f"\t{m['n_features_nonzero']}\t{P[i,0]:.4f}\t{P[i,1]:.4f}\t{P[i,2]:.4f}\n"
            )

    np.save(f"{OUT}/counts.npy", C)

    with open(f"{OUT}/pca.json", "w") as fh:
        json.dump(
            dict(
                explained=[float(x) for x in pca.explained_variance_ratio_],
                samples=names,
                regions=[m["region"] for m in meta],
                coords=P.tolist(),
            ),
            fh,
        )

    # --- distance / clustering -------------------------------------------
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import pdist, squareform

    D = squareform(pdist(Z, metric="correlation"))
    order = leaves_list(linkage(pdist(Z, metric="correlation"), method="average"))
    with open(f"{OUT}/distance_correlation.tsv", "w") as fh:
        fh.write("sample\t" + "\t".join(names) + "\n")
        for i, n in enumerate(names):
            fh.write(n + "\t" + "\t".join(f"{1-D[i,j]:.4f}" for j in range(len(names))) + "\n")
    with open(f"{OUT}/clust_order.txt", "w") as fh:
        for i in order:
            fh.write(f"{names[i]}\t{meta[i]['region']}\t{'MC' if names[i].startswith('MC') else 'MW'}\n")

    # --- condition score --------------------------------------------------
    # mean z of MC-high vs MW-high peaks (direction from coef sign)
    coef = np.array([f[2] for f in feats])[keep_feat]
    mc_hi = coef > 0
    mw_hi = coef < 0
    score_mc = Z[:, mc_hi].mean(axis=1)
    score_mw = Z[:, mw_hi].mean(axis=1)
    with open(f"{OUT}/condition_scores.tsv", "w") as fh:
        fh.write("sample\tregion\tcondition\tscore_MCpeaks\tscore_MWpeaks\tdelta\n")
        for i, n in enumerate(names):
            cond = "MC" if n.startswith("MC") else "MW"
            fh.write(
                f"{n}\t{meta[i]['region']}\t{cond}\t{score_mc[i]:.4f}\t{score_mw[i]:.4f}"
                f"\t{score_mc[i]-score_mw[i]:.4f}\n"
            )
    print("done", flush=True)


if __name__ == "__main__":
    main()
