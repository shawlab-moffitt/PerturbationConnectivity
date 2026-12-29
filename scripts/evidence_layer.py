#!/usr/bin/env python3
"""Annotate every scored pair with outside support: ChIP-seq and protein interactions.

A pair score says two regulators move the same genes in opposite or the same
direction. It cannot say whether they meet on the DNA, or whether their proteins
touch. This joins both to each pair so the network can show which candidates have
support beyond expression.

    python3 scripts/evidence_layer.py

Reads, all optional except the network itself:
    results/reproduced/TF_network/nodes.csv, same_line_edges.csv
    data/chipseq/chip_coverage.csv        from fetch_chipseq.py, preferred
    data/chipseq/gtrd_chipseq_metadata.tsv  fallback, with data/interactions/uniprot.tsv.gz
    data/interactions/human_pairs.csv, human_self.csv   from fetch_interactions.py

Writes:
    results/reproduced/TF_network/edge_evidence.csv   one row per pair that has any
    results/reproduced/TF_network/edge_evidence.json  the same, keyed for the site

ChIP-seq support comes at two scopes, because binding in the pair's own cell line
is the strong claim and binding anywhere in human is the weak one. Both are kept
so the site can offer either. Protein evidence is split three ways: experiments
that tested a binary interaction, membership of a curated complex, and STRING's
physical score, which includes predictions and so is never counted as experiment.
"""

import argparse, csv, gzip, io, json, os, re, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.normpath(os.path.join(HERE, ".."))
NET = os.path.join(PROJ, "results", "reproduced", "TF_network")
CHIP = os.path.join(PROJ, "data", "chipseq")
INT = os.path.join(PROJ, "data", "interactions")
MOT = os.path.join(PROJ, "data", "motifs")

norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
EXPERIMENT = ("biogrid_experiments", "intact_experiments", "uniprot_binary", "lit_bm", "huri")
COMPLEX = ("corum_complex", "complexportal_complex")


def read_network():
    need = [os.path.join(NET, f) for f in ("nodes.csv", "same_line_edges.csv")]
    for p in need:
        if not os.path.exists(p):
            sys.exit(f"cannot find {p} -- run perturbation_connectivity.py first")
    with open(need[0], newline="") as f:
        nodes = list(csv.DictReader(f))
    with open(need[1], newline="") as f:
        edges = list(csv.DictReader(f))
    return nodes, edges


def chip_counts(lines):
    """(TF, line) -> experiments in that line, and TF -> experiments anywhere."""
    per_line, anywhere = defaultdict(int), defaultdict(int)
    cov = os.path.join(CHIP, "chip_coverage.csv")
    if os.path.exists(cov):
        with open(cov, newline="") as f:
            for r in csv.DictReader(f):
                n = int(r["experiments"])
                anywhere[r["TF"]] += n
                if r["cell_line"] and r["cell_line"] != "(other)":
                    per_line[(r["TF"], r["cell_line"])] += n
        return per_line, anywhere, "ChIP-Atlas (chip_coverage.csv)"

    meta = os.path.join(CHIP, "gtrd_chipseq_metadata.tsv")
    uni = os.path.join(INT, "uniprot.tsv.gz")
    if not (os.path.exists(meta) and os.path.exists(uni)):
        return per_line, anywhere, None
    acc2gene = {}
    with io.TextIOWrapper(gzip.open(uni, "rb"), encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = (row.get("Gene Names (primary)") or "").split()
            if g and row.get("Entry"):
                acc2gene[row["Entry"]] = g[0]
    want = {l: norm(l) for l in lines if norm(l)}
    with open(meta, encoding="utf-8", errors="replace", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("specie") != "Homo sapiens":
                continue
            gene = acc2gene.get(str(row.get("tf_uniprot_id", "")).split("-")[0])
            title = row.get("title")
            if not gene or not title:
                continue
            anywhere[gene] += 1
            t = norm(title)
            for l, nl in want.items():
                if nl in t:
                    per_line[(gene, l)] += 1
    return per_line, anywhere, "GTRD metadata (gtrd_chipseq_metadata.tsv)"


def ppi_for(genes):
    """Interaction evidence for pairs among `genes`, and genes that bind themselves."""
    pairs, selves = {}, {}
    hp = os.path.join(INT, "human_pairs.csv")
    if os.path.exists(hp):
        with open(hp, newline="") as f:
            for r in csv.DictReader(f):
                a, b = r["gene_A"], r["gene_B"]
                if a not in genes or b not in genes:
                    continue
                exp = sum(int(float(r[c] or 0)) for c in EXPERIMENT if c in r)
                cx = sum(int(float(r[c] or 0)) for c in COMPLEX if c in r)
                st = int(float(r.get("string_experimental") or 0))
                if not (exp or cx or st):
                    continue
                pairs[tuple(sorted((a, b)))] = dict(
                    exp=exp, cx=cx, string=st, sources=int(float(r.get("n_sources") or 0)),
                    names=(r.get("complex_names") or "")[:160])
    hs = os.path.join(INT, "human_self.csv")
    if os.path.exists(hs):
        with open(hs, newline="") as f:
            for r in csv.DictReader(f):
                if r["gene"] not in genes:
                    continue
                v = (sum(int(float(r[c] or 0)) for c in ("biogrid_experiments", "intact_experiments", "lit_bm", "huri") if c in r)
                     + int(float(r.get("uniprot_self") or 0))
                     + int(float(r.get("uniprot_subunit_homodimer") or 0))
                     + int(float(r.get("complexportal_multi_copy") or 0)))
                if v:
                    selves[r["gene"]] = v
    return pairs, selves


def motifs_for(genes):
    """Pairwise motif similarity, from fetch_motifs.py. Empty if it has not run."""
    sim = {}
    path = os.path.join(MOT, "motif_similarity.csv")
    if not os.path.exists(path):
        return sim, None
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            a, b = r["gene_A"], r["gene_B"]
            if a in genes and b in genes:
                sim[tuple(sorted((a, b)))] = (float(r["similarity"]), int(r["shared"]),
                                              r.get("dimer_profile", ""))
    return sim, path


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.parse_args()

    nodes, edges = read_network()
    lines = sorted({n["line"] for n in nodes})
    genes = {n["TF"] for n in nodes}
    print(f"network: {len(genes)} regulators, {len(lines)} cell lines, {len(edges)} pairs")

    per_line, anywhere, chip_src = chip_counts(lines)
    print(f"ChIP-seq source: {chip_src or 'none found -- the ChIP layer will be empty'}")
    if chip_src:
        print(f"  {len(anywhere)} factors with any experiment, "
              f"{len(per_line)} factor x cell-line combinations")

    ppi, selves = ppi_for(genes)
    print(f"protein interactions: {len(ppi)} pairs among these regulators, "
          f"{len(selves)} that bind themselves")

    motif, mpath = motifs_for(genes)
    if mpath:
        print(f"motif similarity: {len(motif)} pairs scored among these regulators")
    else:
        print("motif similarity: no motif_similarity.csv -- run fetch_motifs.py")

    rows, index = [], {}
    for e in edges:
        a, b, line = e["A"], e["B"], e["line"]
        cla, clb = per_line.get((a, line), 0), per_line.get((b, line), 0)
        caa, cab = anywhere.get(a, 0), anywhere.get(b, 0)
        scope = "line" if (cla and clb) else "any" if (caa and cab) else ""
        ev = ppi.get(tuple(sorted((a, b))), {})
        mo = motif.get(tuple(sorted((a, b))))
        if not (scope or ev or mo):
            continue
        rows.append(dict(A=a, B=b, line=line, chip_line_A=cla, chip_line_B=clb,
                         chip_any_A=caa, chip_any_B=cab, chip_scope=scope,
                         ppi_experiments=ev.get("exp", 0), ppi_complex=ev.get("cx", 0),
                         ppi_string=ev.get("string", 0), ppi_sources=ev.get("sources", 0),
                         complex_names=ev.get("names", ""),
                         homodimer_A=selves.get(a, 0), homodimer_B=selves.get(b, 0),
                         motif_similarity=round(mo[0], 3) if mo else "",
                         motif_shared=mo[1] if mo else "",
                         dimer_profile=mo[2] if mo else ""))
        index[f"{a}|{b}|{line}"] = [cla, clb, caa, cab, ev.get("exp", 0), ev.get("cx", 0),
                                    ev.get("string", 0), selves.get(a, 0), selves.get(b, 0),
                                    ev.get("names", ""),
                                    mo[1] if mo else -1,              # 1 shared, 0 not, -1 unknown
                                    round(mo[0], 2) if mo else 0,
                                    1 if (mo and mo[2]) else 0]

    out = os.path.join(NET, "edge_evidence.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["A", "B", "line"])
        w.writeheader()
        w.writerows(rows)
    meta = dict(chip_source=chip_src or "", pairs_total=len(edges), pairs_with_evidence=len(rows),
                chip_line=sum(1 for r in rows if r["chip_scope"] == "line"),
                chip_any=sum(1 for r in rows if r["chip_scope"] in ("line", "any")),
                ppi_experiment=sum(1 for r in rows if r["ppi_experiments"]),
                ppi_complex=sum(1 for r in rows if r["ppi_complex"]),
                ppi_string_only=sum(1 for r in rows if r["ppi_string"] and not r["ppi_experiments"] and not r["ppi_complex"]),
                motif_source=os.path.basename(mpath) if mpath else "",
                motif_scored=sum(1 for r in rows if r["motif_shared"] != ""),
                motif_shared=sum(1 for r in rows if r["motif_shared"] == 1))
    with open(os.path.join(NET, "edge_evidence.json"), "w") as f:
        json.dump(dict(meta=meta, edges=index), f, separators=(",", ":"), sort_keys=True)

    print(f"\n{len(rows)} of {len(edges)} pairs have some support")
    for k, v in meta.items():
        if k != "chip_source":
            print(f"  {k:18} {v}")
    print(f"\nwrote {os.path.relpath(out, PROJ)} and edge_evidence.json")


if __name__ == "__main__":
    main()
