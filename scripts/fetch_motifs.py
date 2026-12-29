#!/usr/bin/env python3
"""Score how alike two regulators' DNA binding motifs are, from JASPAR.

Two factors with the same motif compete for the same sites. Two factors with
different motifs that still oppose each other must be doing it some other way,
by sequestration or through a shared cofactor. Expression alone cannot tell
those apart, and neither can binding data: this can.

    python3 scripts/fetch_motifs.py

Reads results/reproduced/TF_network/nodes.csv for the regulators to cover, and
downloads the JASPAR CORE vertebrate profiles into data/motifs/.

Writes:
    data/motifs/motif_similarity.csv  one row per regulator pair that has a score
    data/motifs/motif_coverage.csv    which regulators have a profile, and which
    data/motifs/sources.json          URL, bytes, SHA-256 and date

Similarity is the mean per-column Pearson correlation of the two position
frequency matrices, over the best alignment: every offset with at least four
overlapping columns, on both strands, divided by the length of the longer
matrix so that a short match inside a long motif cannot score 1. The JASPAR
non-redundant CORE set is used, which is curated and has one profile per
factor; the UNVALIDATED collection is left out, as JASPAR advises. Where JASPAR
holds a dimer profile naming both factors, such as TAL1::TCF3, that is recorded
separately and counts as a shared motif whatever the correlation says.

The 0.55 cut-off was set against pairs whose answer is known rather than picked
for roundness. Above it sit TCF3/TCF12 at 1.00, NFKB1/NFKB2 at 0.84, E2F1/E2F2
at 0.84, MAX/MYC at 0.78, MLX/MLXIP at 0.60, NFKB1/RELA at 0.59 and RELA/RELB
at 0.57. Below it sit GATA3/TCF3 at 0.36, TAL1/GATA3 at 0.34, TP53/TCF3 at 0.21
and RELA/GATA3 at 0.13. It is the 96th percentile of all pairs scored.

The cut-off has a known blind spot. A factor whose JASPAR profile is a composite
of two half-sites scores low against either partner alone: TAL1/TCF3 reaches
only 0.44 and GATA1/TAL1 only 0.29, though both are real E-box partnerships,
because TAL1's profiles carry a GATA half-site. The dimer rule is what catches
these, and it is why that rule overrides the correlation rather than adding to it.
"""

import argparse, csv, hashlib, io, json, os, re, sys, time, urllib.request, zipfile
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(PROJ, "data", "motifs")
NET = os.path.join(PROJ, "results", "reproduced", "TF_network")
UA = {"User-Agent": "perturbation-connectivity/1.0 (research use)"}
BASE = "https://jaspar.elixir.no/download/data"
SOURCES = [f"{BASE}/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt",
           f"{BASE}/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"]
MIN_OVERLAP = 4


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def download(path, refresh=False):
    rec = {"file": os.path.basename(path)}
    if os.path.exists(path) and not refresh and os.path.getsize(path) > 1000:
        return path, rec | {"status": "already present", "bytes": os.path.getsize(path),
                            "sha256": sha256(path)}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    for url in SOURCES:
        try:
            t0 = time.time()
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r, open(path + ".part", "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            head = open(path + ".part", "rb").read(200).lstrip()
            if not head.startswith(b">"):
                raise ValueError("not a JASPAR matrix file")
            os.replace(path + ".part", path)
            print(f"  {os.path.getsize(path) / 1e6:.1f} MB in {time.time() - t0:.1f} s  <- {url}")
            return path, rec | {"status": "downloaded", "url": url, "sha256": sha256(path),
                                "bytes": os.path.getsize(path),
                                "retrieved": time.strftime("%Y-%m-%d", time.gmtime())}
        except Exception as e:
            if os.path.exists(path + ".part"):
                os.remove(path + ".part")
            rec.setdefault("tried", []).append({"url": url, "error": f"{type(e).__name__}: {e}"})
    print("  FAILED --", rec["tried"][-1]["error"][:140])
    return None, rec | {"status": "failed"}


def parse_jaspar(path):
    """-> [(matrix_id, name, 4 x L list of counts)]"""
    out, mid, name, rows = [], None, None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if mid and len(rows) == 4:
                    out.append((mid, name, rows))
                parts = line[1:].split(None, 1)
                mid, name, rows = parts[0], (parts[1].strip() if len(parts) > 1 else ""), []
            else:
                nums = re.findall(r"[\d.]+", line.split("[", 1)[-1])
                if nums:
                    rows.append([float(x) for x in nums])
    if mid and len(rows) == 4:
        out.append((mid, name, rows))
    return out


def to_ppm(rows):
    import numpy as np
    m = np.array(rows, dtype=float)                 # 4 x L, order A C G T
    m = m + 0.25                                    # pseudocount
    return m / m.sum(axis=0, keepdims=True)


def similarity(a, b):
    """Mean per-column Pearson over the best gapless alignment, both strands."""
    import numpy as np
    best = -1.0
    la, lb = a.shape[1], b.shape[1]
    for mat in (b, b[::-1, ::-1]):                  # forward, then reverse complement
        for off in range(-(lb - MIN_OVERLAP), la - MIN_OVERLAP + 1):
            s, e = max(0, off), min(la, off + lb)
            if e - s < MIN_OVERLAP:
                continue
            x, y = a[:, s:e], mat[:, s - off:e - off]
            xc, yc = x - x.mean(axis=0), y - y.mean(axis=0)
            den = np.sqrt((xc ** 2).sum(axis=0) * (yc ** 2).sum(axis=0))
            with np.errstate(invalid="ignore", divide="ignore"):
                col = np.where(den > 0, (xc * yc).sum(axis=0) / den, 0.0)
            best = max(best, col.sum() / max(la, lb))
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--refresh", action="store_true")
    p.add_argument("--threshold", type=float, default=0.55,
                   help="score at or above which motifs count as shared (default 0.55)")
    a = p.parse_args()
    try:
        import numpy as np
    except ImportError:
        sys.exit("this needs numpy: pip install numpy")

    nodes = os.path.join(NET, "nodes.csv")
    if not os.path.exists(nodes):
        sys.exit(f"cannot find {nodes} -- run perturbation_connectivity.py first")
    with open(nodes, newline="") as f:
        genes = sorted({r["TF"] for r in csv.DictReader(f)})
    print(f"network: {len(genes)} regulators")

    print("Downloading JASPAR CORE vertebrates")
    path, rec = download(os.path.join(OUT, "jaspar_core_vertebrates.txt"), a.refresh)
    if not path:
        sys.exit("no profiles, so there is nothing to compare")
    mats = parse_jaspar(path)
    print(f"  {len(mats)} profiles parsed")

    want = set(genes)
    bygene, dimer = {}, {}
    for mid, name, rows in mats:
        parts = [n.strip().upper() for n in re.split(r"::", name) if n.strip()]
        hit = [n for n in parts if n in want]
        if not hit:
            continue
        ppm = to_ppm(rows)
        for g in hit:
            bygene.setdefault(g, []).append((mid, name, ppm))
        if len(parts) > 1 and len(hit) > 1:         # a dimer profile naming two of ours
            for x, y in combinations(sorted(hit), 2):
                dimer.setdefault((x, y), []).append(f"{mid} {name}")
    print(f"  {len(bygene)} of {len(genes)} regulators have a profile; "
          f"{len(dimer)} pairs have a dimer profile")

    rows_out, n = [], 0
    pairs = list(combinations(sorted(bygene), 2))
    for i, (x, y) in enumerate(pairs):
        if i % 5000 == 0 and i:
            print(f"  {i:,} of {len(pairs):,} pairs")
        best, ba, bb = -1.0, "", ""
        for mx, nx, px in bygene[x]:
            for my, ny, py in bygene[y]:
                if mx == my:                        # the same dimer profile on both sides
                    continue
                s = similarity(px, py)
                if s > best:
                    best, ba, bb = s, mx, my
        d = dimer.get((x, y), [])
        if best < -0.5 and not d:
            continue
        n += 1
        rows_out.append(dict(gene_A=x, gene_B=y, similarity=round(best, 4),
                             shared=int(best >= a.threshold or bool(d)),
                             matrix_A=ba, matrix_B=bb, dimer_profile="; ".join(d)))

    os.makedirs(OUT, exist_ok=True)
    sim = os.path.join(OUT, "motif_similarity.csv")
    with open(sim, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0]))
        w.writeheader()
        w.writerows(rows_out)
    cov = os.path.join(OUT, "motif_coverage.csv")
    with open(cov, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "profiles", "matrix_ids"])
        for g in genes:
            v = bygene.get(g, [])
            w.writerow([g, len(v), "; ".join(m for m, _, _ in v)])

    # Calibration: pairs whose answer is known, and the shape of the distribution.
    by = {(r["gene_A"], r["gene_B"]): r for r in rows_out}
    look = lambda x, y: by.get((x, y)) or by.get((y, x))
    print("\nreference pairs (same family should score high, different families low):")
    for x, y, note in [("TAL1", "TCF3", "both bHLH, E-box"), ("TCF3", "TCF12", "E-proteins"),
                       ("NFKB1", "RELA", "both Rel, kB site"), ("NFKB1", "NFKB2", "both Rel"),
                       ("MAX", "MYC", "bHLH-LZ, E-box"), ("E2F1", "E2F2", "both E2F"),
                       ("TAL1", "GATA3", "bHLH vs zinc finger"), ("RELA", "GATA3", "unrelated"),
                       ("TP53", "TCF3", "unrelated"), ("MLX", "MLXIP", "both bHLH-LZ")]:
        r = look(x, y)
        print(f"  {x:7} {y:8} {r['similarity']:7.3f}  {note}" if r
              else f"  {x:7} {y:8}      --  {note} (one has no profile)")
    vals = sorted(r["similarity"] for r in rows_out)
    if vals:
        import statistics
        qs = [vals[int(q * (len(vals) - 1))] for q in (0.5, 0.9, 0.95, 0.99)]
        print(f"\ndistribution over {len(vals):,} pairs: median {qs[0]:.3f}, "
              f"90th {qs[1]:.3f}, 95th {qs[2]:.3f}, 99th {qs[3]:.3f}, max {vals[-1]:.3f}")
        for t in (0.5, 0.6, 0.7, 0.8):
            print(f"  at threshold {t}: {sum(v >= t for v in vals):,} pairs share a motif")

    shared = sum(r["shared"] for r in rows_out)
    with open(os.path.join(OUT, "sources.json"), "w") as f:
        json.dump({"jaspar": rec, "threshold": a.threshold, "profiles": len(mats),
                   "regulators_with_profile": len(bygene), "pairs_scored": n,
                   "pairs_sharing": shared, "dimer_pairs": len(dimer),
                   "method": "mean per-column Pearson over the best gapless alignment, "
                             "both strands, divided by the longer matrix length"},
                  f, indent=1)
    print(f"\n{n:,} pairs scored, {shared:,} at or above {a.threshold}")
    print(f"wrote {os.path.relpath(sim, PROJ)} and {os.path.relpath(cov, PROJ)}")


if __name__ == "__main__":
    main()
