#!/usr/bin/env python
"""
Build IGV-ready BED files from the region-level peak DAR results
(dar/region_peak_f01_20k/*).

Outputs
-------
* region_peak_f01_20k_sig_BH0.05.bed          (all 3 regions, sorted, BH<0.05)
* region_peak_f01_20k_sig_BH0.05.gene.name.bed (name column = gene name if annotated)
"""
import csv
import os

OUT = "/data2st1/junyi/output/atac1112/dar/region_peak_f01_20k"
ANN = "/data2st1/junyi/output/atac1112/dar/celltype.L2/MAST_dar_annotated.csv"
REGIONS = ["PFC", "AMY", "HIP"]


def load_anno():
    m = {}
    if not os.path.exists(ANN):
        return m
    with open(ANN, newline="") as fh:
        for row in csv.DictReader(fh):
            n = row.get("names")
            if n and n not in m:
                m[n] = row.get("gene_name") or ""
    return m


def main():
    anno = load_anno()
    print(f"annotation peaks: {len(anno)}")

    rows = []
    for reg in REGIONS:
        path = f"{OUT}/tmp.degene.result.region_peak_f01_20k_{reg}.csv"
        n_keep = 0
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                # BH cutoff per region (already summarized, recomputed here from p)
                rows.append((reg, r))
        print(f"{reg}: read {len(rows)} cumulative rows", flush=True)

    # per-region BH threshold on p
    cuts = {}
    for reg in REGIONS:
        pv = sorted(float(r["Pr(>Chisq)"]) for (g, r) in rows if g == reg)
        n = len(pv)
        k = 0
        for i, p in enumerate(pv, 1):
            if p <= i / n * 0.05:
                k = i
        cuts[reg] = pv[k - 1] if k else -1.0
        print(f"{reg}: n={n} BH<0.05={k} cutoff={cuts[reg]:.6g}")

    out_all = open(f"{OUT}/region_peak_f01_20k_sig_BH0.05.bed", "w")
    out_all.write(
        "#chrom\tstart\tend\tname\tscore\tstrand\tregion\tcoef\tpadjust_BH\tqvalue\tgene_name\n"
    )

    recs = []
    for reg, r in rows:
        try:
            p = float(r["Pr(>Chisq)"])
        except (TypeError, ValueError):
            continue
        if not (p <= cuts[reg]):
            continue
        name = r["primerid"]
        try:
            chrom, ri = name.split(":")
            start, end = ri.split("-")
            start, end = int(start), int(end)
        except ValueError:
            continue
        gene = anno.get(name, "")
        coef = float(r["coef"])
        score = min(1000.0, -1.0 * __import__("math").log10(max(p, 1e-300)))
        recs.append((reg, chrom, start, end, name, score, coef, p, gene))

    recs.sort(key=lambda t: (t[0], t[1], t[2], t[3]))
    for reg, chrom, start, end, name, score, coef, p, gene in recs:
        lab = f"{gene}|{name}" if gene else name
        out_all.write(
            f"{chrom}\t{start}\t{end}\t{lab}\t{score:.2f}\t.\t{reg}\t{coef:.4f}\t{p:.6g}\t{gene}\n"
        )
    out_all.close()
    print(f"BED rows: {len(recs)} -> {OUT}/region_peak_f01_20k_sig_BH0.05.bed")


if __name__ == "__main__":
    main()
