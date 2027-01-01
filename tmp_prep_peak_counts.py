#!/usr/bin/env python3
"""Prepare peak-matrix h5ad for MAST: X = raw counts (from layers/count),
add obs$total_counts = full peak-matrix depth per cell.

Why: 11darmast_dmr_cums.R expects X=counts and uses obs$total_counts to do
CPM(log1p, scale=1e5) against the FULL peak depth. The subset/*_20k.h5ad
files have X = log-normalized data and raw counts in layers/count.
"""
import sys, os, time
import h5py
import numpy as np

SRC_DIR = "/data2st1/junyi/output/atac1112/subset"

def prep(region):
    src = f"{SRC_DIR}/{region}_20k.h5ad"
    dst = f"{SRC_DIR}/{region}_20k_counts.h5ad"
    t0 = time.time()
    with h5py.File(src, "r") as f:
        C = f["layers"]["count"]
        data = C["data"][:]
        indices = C["indices"][:]
        indptr = C["indptr"][:]
        shape = tuple(C.attrs["shape"])
        n_obs = shape[0]
        totals = np.array([int(data[indptr[i]:indptr[i+1]].sum()) for i in range(n_obs)],
                          dtype=np.int64)
        print(f"[{region}] shape={shape} nnz={len(data)} total_counts median={np.median(totals):.0f} "
              f"min={totals.min()} max={totals.max()} t={time.time()-t0:.0f}s", flush=True)

        with h5py.File(dst, "w") as o:
            X = o.create_group("X")
            X.attrs["encoding-type"] = "csr_matrix"
            X.attrs["encoding-version"] = "0.1.0"
            X.attrs["shape"] = np.array(shape, dtype=np.int64)
            X.create_dataset("data", data=data, dtype="uint32")
            X.create_dataset("indices", data=indices, dtype="int64")
            X.create_dataset("indptr", data=indptr, dtype="int64")

            # obs: copy everything, then add total_counts
            so = f["obs"]
            od = o.create_group("obs")
            od.attrs["encoding-type"] = "dataframe"
            od.attrs["encoding-version"] = "0.2.0"
            od.attrs["_index"] = so.attrs.get("_index", "_index")
            order = list(so.attrs.get("column-order", []))
            for k in so.keys():
                so.copy(k, od)
            od.create_dataset("total_counts", data=totals)
            order = [str(x) for x in order]
            if "total_counts" not in order:
                order.append("total_counts")
            od.attrs["column-order"] = np.array(order, dtype=object)

            # var index only (feature names) + minimal attrs
            sv = f["var"]
            vd = o.create_group("var")
            vd.attrs["encoding-type"] = "dataframe"
            vd.attrs["encoding-version"] = "0.2.0"
            vd.attrs["_index"] = sv.attrs.get("_index", "_index")
            if "_index" in sv:
                sv.copy("_index", vd)
            # uns: keep only a minimal marker (schard does not need it)
    print(f"[{region}] wrote {dst} ({os.path.getsize(dst)/1e9:.2f} GB) t={time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    for r in (sys.argv[1:] or ["PFC", "AMY", "HIP"]):
        prep(r)
