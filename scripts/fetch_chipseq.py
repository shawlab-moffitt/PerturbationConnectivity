#!/usr/bin/env python3
"""Download ChIP-Atlas gene-level binding for the regulators in the network.

For every antigen it holds, ChIP-Atlas publishes a table of the genes bound
within a fixed distance of the TSS, one column per experiment.  That is what
separates a direct effect from sequestration, and it is one modest file per
regulator instead of a genome of peaks.

    # the two mechanism tests (Jurkat TAL1/E-proteins, GM12878 NF-kB)
    python3 scripts/fetch_chipseq.py --tfs TAL1,TCF3,TCF12,GATA3,LMO1,RUNX1,MYB,ARID5B,NFKB1,NFKB2,RELA

    # every regulator in the network that ChIP-Atlas has analysed
    python3 scripts/fetch_chipseq.py

Writes into data/chipseq/:
    target/<TF>.<distance>.tsv   exactly as downloaded
    chip_binding.csv.gz         gene, TF, cell_type, experiment, score
    chip_coverage.csv           regulator x cell line x experiments
    sources.json                URL, bytes, SHA-256 and date for every file

Parsing always uses every file present in target/, whatever --tfs limited the
downloading to, so the tables can never be rebuilt from a subset by accident.
"""

import argparse, csv, gzip, hashlib, io, json, os, re, sys, time, urllib.request, zipfile
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(PROJ, "data", "chipseq")
UA = {"User-Agent": "perturbation-connectivity/1.0 (research use)"}
DBA = "https://dbarchive.biosciencedbc.jp/data/chip-atlas/LATEST"
BASE = "https://chip-atlas.dbcls.jp/data"
SRX_RE = re.compile(r"^[SED]RX\d+$")

norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())


def looks_wrong(path):
    """Return a reason the file is not the data we asked for, or None."""
    size = os.path.getsize(path)
    if size < 200:
        return f"only {size} bytes"
    with open(path, "rb") as f:
        head = f.read(512)
    if path.endswith(".zip") and not head.startswith(b"PK"):
        return "not a zip file"
    if head.lstrip()[:200].lower().startswith((b"<!doctype html", b"<html")):
        return "a web page, not data"
    return None


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def download(urls, path, refresh=False, quiet=False):
    """Fetch the first candidate URL that returns real data. Returns (path, record)."""
    rec = {"file": os.path.relpath(path, OUT)}
    if os.path.exists(path) and not refresh:
        if bad := looks_wrong(path):
            print(f"  {rec['file']}: saved file is {bad}; downloading again")
        else:
            rec |= {"status": "already present", "bytes": os.path.getsize(path),
                    "sha256": sha256(path)}
            return path, rec
    os.makedirs(os.path.dirname(path), exist_ok=True)
    for url in urls:
        try:
            t0 = time.time()
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r, open(path + ".part", "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            if bad := looks_wrong(path + ".part"):
                raise ValueError(f"server returned {bad}")
            os.replace(path + ".part", path)
            rec |= {"status": "downloaded", "url": url, "bytes": os.path.getsize(path),
                    "seconds": round(time.time() - t0, 1), "sha256": sha256(path),
                    "retrieved": time.strftime("%Y-%m-%d", time.gmtime())}
            if not quiet:
                print(f"  {rec['file']}: {rec['bytes'] / 1e6:.1f} MB in {rec['seconds']} s")
            return path, rec
        except Exception as e:
            if os.path.exists(path + ".part"):
                os.remove(path + ".part")
            rec.setdefault("tried", []).append({"url": url, "error": f"{type(e).__name__}: {e}"})
    rec["status"] = "failed"
    print(f"  {rec['file']}: FAILED -- {rec['tried'][-1]['error'][:140]}")
    return None, rec


def opentext(path):
    """Open a plain or zipped tab file as lines of str."""
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        names = [n for n in z.namelist() if not n.endswith("/")]
        return io.TextIOWrapper(z.open(max(names, key=lambda n: z.getinfo(n).file_size)),
                                encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def network(project):
    """The regulators and cell lines the network actually scored."""
    nodes = os.path.join(project, "results", "reproduced", "TF_network", "nodes.csv")
    if not os.path.exists(nodes):
        sys.exit(f"cannot find {nodes} -- run perturbation_connectivity.py first")
    tfs, lines = set(), set()
    with open(nodes, newline="") as f:
        for row in csv.DictReader(f):
            tfs.add(row["TF"])
            lines.add(row["line"])
    return sorted(tfs), sorted(lines)


def analysed(path, genome):
    """Antigens whose target-gene analysis ChIP-Atlas has run for this genome."""
    with opentext(path) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    head = [h.strip().lower() for h in rows[0]]
    def col(*words):
        for i, h in enumerate(head):
            if all(w in h for w in words):
                return i
        return None
    i_ag, i_gen, i_rec = col("antigen"), col("genome"), col("target", "genes")
    if i_ag is None or i_gen is None:
        sys.exit(f"unexpected analysisList columns: {rows[0]}")
    out = set()
    for r in rows[1:]:
        if len(r) <= max(i_ag, i_gen):
            continue
        if r[i_gen].strip() != genome:
            continue
        if i_rec is not None and len(r) > i_rec and r[i_rec].strip() == "-":
            continue
        out.add(r[i_ag].strip())
    return out


def parse_target(path, tf, lines, all_cells, min_score, writer, counts):
    """Stream one target-gene table into long-format rows."""
    wanted = {l: norm(l) for l in lines}
    with opentext(path) as f:
        reader = csv.reader(f, delimiter="\t")
        try:
            head = next(reader)
        except StopIteration:
            return 0
        keep = []                        # (index, column text, experiment, cell text, line)
        for i, h in enumerate(head[1:], start=1):
            toks = [t.strip() for t in h.split("|")]
            srx = next((t for t in toks if SRX_RE.match(t)), "")
            if not srx:                  # an average column, not an experiment
                continue
            cell = " | ".join(t for t in toks if t != srx and t != tf)
            n = norm(h)
            hit = [l for l, nl in wanted.items() if nl and nl in n]
            if not hit and not all_cells:
                continue
            keep.append((i, h, srx, cell, hit[0] if hit else ""))
        if not keep:
            return 0
        for _, _, srx, _, line in keep:
            counts[(tf, line or "(other)")].add(srx)
        rows = 0
        for r in reader:
            if not r:
                continue
            gene = r[0].strip()
            for i, _, srx, cell, line in keep:
                if i >= len(r):
                    continue
                v = r[i].strip()
                if not v:
                    continue
                try:
                    score = float(v)
                except ValueError:
                    continue
                if score <= min_score:
                    continue
                writer.writerow([gene, tf, cell, srx, line, round(score, 1)])
                rows += 1
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genome", default="hg38")
    p.add_argument("--distance", type=int, default=5, choices=(1, 5, 10),
                   help="kb from the TSS that counts as bound (default 5)")
    p.add_argument("--tfs", help="comma-separated regulators to download (default: all in the network)")
    p.add_argument("--all-cell-types", action="store_true",
                   help="keep every cell type, not just the network's cell lines")
    p.add_argument("--min-score", type=float, default=0.0,
                   help="drop binding scores at or below this (default 0)")
    p.add_argument("--max-gb", type=float, default=8.0, help="stop downloading past this much")
    p.add_argument("--peaks", help="comma-separated experiment IDs whose peak BED to fetch as well")
    p.add_argument("--experiment-list", action="store_true",
                   help="also fetch the full experiment list (~29 MB zipped)")
    p.add_argument("--refresh", action="store_true", help="re-download files already present")
    a = p.parse_args()

    os.makedirs(os.path.join(OUT, "target"), exist_ok=True)
    sources, tfs, lines = {}, *network(PROJ)
    print(f"network: {len(tfs)} regulators across {len(lines)} cell lines")

    path, sources["analysisList"] = download(
        [f"{BASE}/metadata/analysisList.tab", f"{DBA}/chip_atlas_analysis_list.zip"],
        os.path.join(OUT, "analysisList.tab"), a.refresh)
    if not path:
        sys.exit("could not fetch the antigen list, so there is nothing to select from")
    have = analysed(path, a.genome)
    print(f"ChIP-Atlas has target-gene tables for {len(have)} antigens in {a.genome}")

    if a.experiment_list:
        _, sources["experimentList"] = download(
            [f"{DBA}/chip_atlas_experiment_list.zip", f"{BASE}/metadata/experimentList.tab"],
            os.path.join(OUT, "experimentList.zip"), a.refresh)

    want = [t.strip() for t in a.tfs.split(",")] if a.tfs else tfs
    todo = [t for t in want if t in have]
    missing = [t for t in want if t not in have]
    print(f"downloading {len(todo)} of {len(want)} requested"
          + (f"; no table for {len(missing)}: {', '.join(missing[:8])}"
             f"{' ...' if len(missing) > 8 else ''}" if missing else ""))

    got, total = [], 0
    for i, tf in enumerate(todo, 1):
        dest = os.path.join(OUT, "target", f"{tf}.{a.distance}.tsv")
        path, rec = download([f"{BASE}/{a.genome}/target/{tf}.{a.distance}.tsv"], dest,
                             a.refresh, quiet=True)
        sources[f"target/{tf}"] = rec
        if path:
            got.append(tf)
            total += rec.get("bytes", 0)
            print(f"  [{i}/{len(todo)}] {tf}: {rec.get('bytes', 0) / 1e6:.1f} MB"
                  f"  (running total {total / 1e9:.2f} GB)")
        if total > a.max_gb * 1e9:
            print(f"  stopping at {total / 1e9:.2f} GB; raise --max-gb to continue")
            break

    for srx in filter(None, (a.peaks or "").split(",")):
        srx = srx.strip()
        _, sources[f"peaks/{srx}"] = download(
            [f"{BASE}/{a.genome}/eachData/bed05/{srx}.05.bed"],
            os.path.join(OUT, "peaks", f"{srx}.05.bed"), a.refresh)

    # parse everything on disk, not just this run's downloads
    on_disk = sorted(f for f in os.listdir(os.path.join(OUT, "target"))
                     if f.endswith(f".{a.distance}.tsv"))
    print(f"\nparsing {len(on_disk)} tables in data/chipseq/target/")
    rows, counts = 0, defaultdict(set)
    binding = os.path.join(OUT, "chip_binding.csv.gz")
    with gzip.open(binding, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "TF", "cell_type", "experiment", "cell_line", "score"])
        for name in on_disk:
            tf = name[: -len(f".{a.distance}.tsv")]
            n = parse_target(os.path.join(OUT, "target", name), tf, lines,
                             a.all_cell_types, a.min_score, w, counts)
            rows += n
    print(f"  {rows:,} gene-experiment rows -> {os.path.relpath(binding, PROJ)}")

    cov = os.path.join(OUT, "chip_coverage.csv")
    with open(cov, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["TF", "cell_line", "experiments"])
        for (tf, line), srxs in sorted(counts.items()):
            w.writerow([tf, line, len(srxs)])
    matched = {(t, l) for (t, l) in counts if l != "(other)"}
    print(f"  {len(matched)} regulator x cell-line pairs covered"
          f" -> {os.path.relpath(cov, PROJ)}")

    sources["_run"] = {"genome": a.genome, "distance_kb": a.distance,
                       "min_score": a.min_score, "tables_parsed": len(on_disk),
                       "rows": rows, "date": time.strftime("%Y-%m-%d", time.gmtime())}
    with open(os.path.join(OUT, "sources.json"), "w") as f:
        json.dump(sources, f, indent=1, sort_keys=True)
    print(f"  provenance -> {os.path.relpath(os.path.join(OUT, 'sources.json'), PROJ)}")


if __name__ == "__main__":
    main()
