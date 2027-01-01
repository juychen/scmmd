#!/usr/bin/env python
"""Negative control: same pseudobulk/score pipeline on random non-significant peaks."""
import csv
import json

import numpy as np
from scipy import sparse
import h5py

BASE = "/data2st1/junyi/output/atac1112"
OUT = f"{BASE}/dar/region_peak_f01_20k/pseudobulk_18lib"
REGIONS = ["PFC", "AMY", "HIP"]
N_RAND = 12000
rng = np.random.default_rng(7)


def strs(ds):
    return [x.decode() if isinstance(x, bytes) else x for x in ds[:]]


def main():
    sig = {}
    for reg in REGIONS:
        p = f"{BASE}/dar/region_peak_f01_20k/tmp.degene.result.region_peak_f01_20k_{reg}.csv"
        sig[reg] = {r["primerid"] for r in csv.DictReader(open(p))}
        print(reg, "sig", len(sig[reg]), flush=True)

    rows = []
    for reg in REGIONS:
        f = h5py.File(f"{BASE}/subset/{reg}_20k_counts.h5ad", "r")
        var = strs(f["var"]["_index"])
        X = f["X"]
        M = sparse.csr_matrix((X["data"][:].astype(np.float32), X["indices"][:], X["indptr"][:]),
                              shape=tuple(int(v) for v in X.attrs["shape"]))
        M.eliminate_zeros()
        samp = f["obs"]["sample"]
        cats = strs(samp["categories"])
        codes = samp["codes"][:]
        tc = f["obs"]["total_counts"][:]
        f.close()
        det = np.asarray((M > 0).sum(axis=0)).ravel()
        ok = np.where((det >= 200) & (~np.isin(var, list(sig[reg]))))[0]
        pick = rng.choice(ok, size=min(N_RAND, len(ok)), replace=False)
        for c, name in enumerate(cats):
            sel = codes == c
            if sel.sum() == 0:
                continue
            v = np.asarray(M[sel][:, pick].sum(axis=0)).ravel()
            rows.append(dict(sample=name, region=reg, cond="MC" if name.startswith("MC") else "MW",
                             n=int(sel.sum()), tot=float(tc[sel].sum()), vals=v))
        print(reg, "done", flush=True)

    samples = sorted({r["sample"] for r in rows})
    vecs = {}
    for r in rows:
        v = np.zeros(N_RAND * 3, dtype=np.float32)
        off = REGIONS.index(r["region"]) * N_RAND
        v[off:off + len(r["vals"])] = r["vals"]
        vecs[r["sample"]] = v
    names = samples
    C = np.vstack([vecs[n] for n in names])
    tot = np.array([r["tot"] for r in sorted(rows, key=lambda x: samples.index(x["sample"]))])
    cpm = np.log1p(C / tot[:, None] * 1e6)
    meta = {r["sample"]: r for r in rows}

    out = []
    for reg in REGIONS:
        idx = [i for i, n in enumerate(names) if meta[n]["region"] == reg]
        off = REGIONS.index(reg) * N_RAND
        Z = (cpm[np.ix_(idx, range(off, off + N_RAND))])
        Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-9)
        # random half split as pseudo "MC-high"/"MW-high"
        d = Z[:, : N_RAND // 2].mean(1) - Z[:, N_RAND // 2:].mean(1)
        for k, i in enumerate(idx):
            out.append((names[i], reg, meta[names[i]]["cond"], d[k]))
    sep = sum(1 for s, r, c, d in out if (c == "MC" and d > 0) or (c == "MW" and d < 0))
    print("random-peak control separated:", sep, "/", len(out))
    with open(f"{OUT}/control_random_scores.tsv", "w") as fh:
        fh.write("sample\tregion\tcondition\tdelta_random\n")
        for s, r, c, d in out:
            fh.write(f"{s}\t{r}\t{c}\t{d:.4f}\n")


if __name__ == "__main__":
    main()
