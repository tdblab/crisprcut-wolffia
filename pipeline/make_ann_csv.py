#!/usr/bin/env python3
"""Build the name table build_site.py reads, straight from a RefSeq GTF.

Species with no curated fly orthologs leave those columns empty; the site
hides that part of the page when its species file says there are none."""
import csv, re, sys

GTF, OUT = sys.argv[1], sys.argv[2]
attr = re.compile(r'(\S+) "([^"]*)"')
rows = {}
with open(GTF) as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.split("\t", 9)
        if len(f) < 9 or f[2] != "gene":
            continue
        d, xrefs = {}, []
        for k, v in attr.findall(f[8]):
            (xrefs.append(v) if k == "db_xref" else d.__setitem__(k, v))
        gid = d.get("gene_id")
        if not gid:
            continue
        gene_id = next((x[7:] for x in xrefs if x.startswith("GeneID:")), "")
        other = next((x for x in xrefs if not x.startswith("GeneID:")), "")
        rows[gid] = {
            "Locus": gid, "Short_Name": gid,
            "Gene_Name": d.get("description", ""), "Name_Basis": "NCBI RefSeq",
            "Fly_Symbol": "", "FlyBase_ID": "", "Fly_Confidence": "",
            "Fly_Evalue": "", "Fly_Identity": "", "Fly_Coverage": "",
            "NCBI_Protein_Name": d.get("description", ""),
            "NCBI_GeneID": gene_id, "Chromosome": f[0], "Protein_IDs": "",
            "Longest_Protein_aa": "", "Original_Name": gid, "Notes": other,
        }
cols = list(next(iter(rows.values())).keys())
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for r in rows.values():
        w.writerow(r)
print("genes in name table:", len(rows))
