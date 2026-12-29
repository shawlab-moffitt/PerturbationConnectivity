"""Download public protein-interaction data and build one table of human pairs.

Writes to data/interactions/ in the project folder:
  sources.json      what was downloaded, when, with sizes and SHA-256
  human_pairs.csv   one row per gene pair, one column per source
  human_self.csv    self-interactions and SUBUNIT text (homodimer evidence)

Each source is optional: if one fails the rest still run, and sources.json
records the failure. Run again to refresh; files already present are kept
unless --refresh is given.
"""
import argparse, csv, gzip, hashlib, io, json, os, re, sys, time, urllib.request, zipfile
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "data", "interactions"))
UA = {"User-Agent": "perturbation-connectivity/1.0 (research use)"}
TAXID = "9606"

# Each source lists candidate URLs; the first that downloads is used.
SOURCES = {
    "biogrid": ["https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ORGANISM-LATEST.tab3.zip"],
    "intact": ["https://ftp.ebi.ac.uk/pub/databases/intact/current/psimitab/intact.zip"],
    "uniprot": ["https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606"
                "&fields=accession,gene_primary,cc_subunit,cc_interaction,xref_ensembl&format=tsv&compressed=true"],
    # The plain physical links file carries only combined_score, which folds in
    # text-mining and evidence transferred from other species. Only the detailed
    # file separates the experimental channel, which is the one we keep.
    "string_links": ["https://stringdb-downloads.org/download/protein.physical.links.detailed.v12.0/"
                     "9606.protein.physical.links.detailed.v12.0.txt.gz"],
    "string_alias": ["https://stringdb-downloads.org/download/protein.aliases.v12.0/"
                     "9606.protein.aliases.v12.0.txt.gz"],
    "corum": ["https://mips.helmholtz-muenchen.de/corum/download/humanComplexes.txt.zip",
              "https://mips.helmholtz-muenchen.de/corum/download/allComplexes.txt.zip",
              "https://mips.helmholtz-muenchen.de/corum/download/releases/current/humanComplexes.txt.zip"],
    "complexportal": ["https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv"],
    "litbm": ["http://www.interactome-atlas.org/data/Lit-BM.tsv"],
    "huri": ["http://www.interactome-atlas.org/data/HuRI.tsv"],
}
EXT = {"biogrid": ".zip", "intact": ".zip", "uniprot": ".tsv.gz", "string_links": ".detailed.txt.gz",
       "string_alias": ".txt.gz", "corum": ".zip", "complexportal": ".tsv",
       "litbm": ".tsv", "huri": ".tsv"}

# A server that has lost a file often answers with its own web page instead. Catch that
# here, or the page gets saved and parsed as if it were data.
MAGIC = {".zip": b"PK\x03\x04", ".gz": b"\x1f\x8b"}


def looks_wrong(path):
    """Return a reason the file is not the data we asked for, or None if it looks right."""
    size = os.path.getsize(path)
    if size < 200:                                    # an error page or a stub
        return f"only {size} bytes"
    with open(path, "rb") as f:
        head = f.read(512)
    for ext, magic in MAGIC.items():
        if path.endswith(ext) and not head.startswith(magic):
            return f"not a {ext.lstrip('.')} file"
    if head.lstrip()[:200].lower().startswith((b"<!doctype html", b"<html")):
        return "a web page, not data"
    return None


def download(name, refresh=False):
    """Fetch one source. Returns (path, record) with record ready for sources.json."""
    path = os.path.join(OUT, name + EXT[name])
    rec = {"file": os.path.basename(path)}
    if os.path.exists(path) and not refresh:
        if bad := looks_wrong(path):
            print(f"  {name}: the saved file is {bad}; downloading again")
        else:
            rec |= {"status": "already present", "bytes": os.path.getsize(path),
                    "sha256": sha256(path)}
            return path, rec
    for url in SOURCES[name]:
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
            print(f"  {name}: {rec['bytes'] / 1e6:.1f} MB in {rec['seconds']} s")
            return path, rec
        except Exception as e:                      # try the next candidate URL
            if os.path.exists(path + ".part"):
                os.remove(path + ".part")
            rec.setdefault("tried", []).append({"url": url, "error": f"{type(e).__name__}: {e}"})
    rec["status"] = "failed"
    print(f"  {name}: FAILED -- {rec['tried'][-1]['error'][:120]}")
    return None, rec


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def opentext(path, inner=None):
    """Open a plain, gzipped or zipped text file as lines of str."""
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        names = [n for n in z.namelist() if not n.endswith("/")]
        if inner:
            names = [n for n in names if inner in n] or names
        return io.TextIOWrapper(z.open(max(names, key=lambda n: z.getinfo(n).file_size)),
                                encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def key(a, b):
    return "|".join(sorted((a, b)))


def parse_biogrid(path, pairs, self_ev):
    """Physical human interactions, counted by number of reporting experiments."""
    f = opentext(path, "Homo_sapiens")
    rd = csv.DictReader(f, delimiter="\t")
    n = 0
    for row in rd:
        if row.get("Experimental System Type") != "physical":
            continue
        if row.get("Organism ID Interactor A") != TAXID or row.get("Organism ID Interactor B") != TAXID:
            continue
        a, b = row.get("Official Symbol Interactor A", "-"), row.get("Official Symbol Interactor B", "-")
        if a in ("-", "") or b in ("-", ""):
            continue
        n += 1
        if a == b:
            self_ev[a]["biogrid_experiments"] += 1
        else:
            pairs[key(a, b)]["biogrid_experiments"] += 1
    f.close()
    return n


# PSI-MI terms. Physical evidence classes: a measured contact, a measured physical
# association, or co-complex membership from a pull-down. Everything else in the file
# is either not a contact (colocalization), not physical (genetic interaction), or not
# measured at all (prediction, interolog transfer, inference by author or curator).
PHYSICAL = ("MI:0407", "MI:0915", "MI:0914")
NOT_MEASURED = ("MI:0063", "MI:0064", "MI:0362", "MI:0363", "MI:0364", "MI:1176")


def parse_intact(path, pairs, self_ev, dropped=None):
    """PSI-MITAB. Gene symbols come from the alias columns, species from the taxid columns."""
    f = opentext(path, "intact.txt")
    gene = re.compile(r"[:(]([A-Za-z0-9._-]+)\(gene name\)")
    n = 0
    for line in f:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 12 or TAXID not in c[9] or TAXID not in c[10]:
            continue
        if not any(t in c[11] for t in PHYSICAL):
            if dropped is not None:
                dropped["not a physical evidence class"] += 1
            continue
        if any(t in c[6] for t in NOT_MEASURED):
            if dropped is not None:
                dropped["predicted or inferred, not measured"] += 1
            continue
        ga, gb = gene.search(c[4]), gene.search(c[5])
        if not (ga and gb):
            continue
        a, b = ga.group(1), gb.group(1)
        n += 1
        if a == b:
            self_ev[a]["intact_experiments"] += 1
        else:
            pairs[key(a, b)]["intact_experiments"] += 1
    f.close()
    return n


ENSG = re.compile(r"(ENSG\d+)")
HOMO = re.compile(r"homodimer|homotetramer|homotrimer|homo-?oligomer|homo-?multimer")


def parse_uniprot(path, pairs, self_ev, subunit, ensg):
    """SUBUNIT free text, the curated interactions, and id maps for the other sources.

    "Interacts with" holds accessions only, and a partner's own row may come later in
    the file, so the accessions are collected first and resolved on a second pass.
    """
    raw = {}
    with opentext(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = (row.get("Gene Names (primary)") or "").split()
            if not g:
                continue
            g = g[0]
            if row.get("Entry"):
                ACC2GENE[row["Entry"]] = g
            for e in ENSG.findall(row.get("Ensembl") or ""):
                ensg.setdefault(e, g)
            txt = row.get("Subunit structure") or ""
            if txt:
                subunit[g] = re.sub(r"\s+", " ", txt)[:1000]
                if HOMO.search(txt.lower()):
                    self_ev[g]["uniprot_subunit_homodimer"] = 1
            if row.get("Interacts with"):
                raw[g] = row["Interacts with"]

    n = unmapped = 0
    for g, cell in raw.items():
        for acc in cell.split(";"):
            acc = acc.strip().split("-")[0]           # drop any isoform suffix
            if not acc:
                continue
            partner = ACC2GENE.get(acc)
            if not partner:                           # unreviewed or another species
                unmapped += 1
                continue
            n += 1
            if partner == g:
                self_ev[g]["uniprot_self"] = 1
            else:
                pairs[key(g, partner)]["uniprot_binary"] = 1
    if unmapped:
        print(f"    ({unmapped} partner accessions were not in the reviewed human set)")
    return n


def parse_string(links, alias, pairs):
    """STRING's experimental channel only, mapped from Ensembl protein ids to symbols.

    The combined score is not used. It mixes in text-mining and curated-database
    transfer, neither of which is an experiment. Where the file separates evidence
    carried over from other species by homology, that column is left out too.
    """
    # Exact source labels, best first. A substring test is wrong here: the alias
    # file carries 21 sources whose names start "Ensembl_HGNC", among them
    # entrez_id, omim_id, ccds_id and enzyme_id, so matching on the prefix and
    # keeping the first hit maps every protein to a number instead of a symbol.
    PREF = ("Ensembl_HGNC_symbol", "UniProt_GN_Name", "BioMart_HUGO", "preferred_name")
    best = {}
    with opentext(alias) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 3 or c[2] not in PREF:
                continue
            rank = PREF.index(c[2])
            if c[0] not in best or rank < best[c[0]][0]:
                best[c[0]] = (rank, c[1])
    sym = {k: v for k, (_, v) in best.items()}
    if sym and sum(v.isdigit() for v in sym.values()) > len(sym) // 20:
        raise ValueError("STRING aliases look like identifiers, not gene symbols")
    n = 0
    with opentext(links) as f:
        head = (next(f, "") or "").split()
        # The physical subnetwork's detailed file names the channel "experimental";
        # the whole-network one names it "experiments". Either is the same evidence.
        col = next((head.index(c) for c in ("experimental", "experiments") if c in head), None)
        if col is None:
            raise ValueError(
                "this STRING links file has no per-channel scores (columns: "
                + " ".join(head) + "). Delete data/interactions/string_links*.txt.gz "
                "and run again to fetch the detailed physical file.")
        for line in f:
            c = line.split()
            if len(c) <= col:
                continue
            score = int(c[col])
            if score <= 0:                            # no experimental evidence in human
                continue
            a, b = sym.get(c[0]), sym.get(c[1])
            if not (a and b) or a == b:
                continue
            n += 1
            k = key(a, b)
            pairs[k]["string_experimental"] = max(pairs[k]["string_experimental"], score)
    return n


def parse_corum(path, pairs, self_ev, complexes):
    """Protein complexes: every pair of subunits in a complex, and single-subunit complexes."""
    f = opentext(path)
    rd = csv.DictReader(f, delimiter="\t")
    n = 0
    for row in rd:
        col = next((k for k in row if k and "gene" in k.lower()
                    and ("subunit" in k.lower() or "name" in k.lower())), None)
        subs = sorted({s.strip() for s in (row.get(col) or "").split(";") if s.strip()})
        if not subs:
            continue
        n += 1
        name = (row.get("ComplexName") or "").strip()
        if len(subs) == 1:
            self_ev[subs[0]]["corum_single_subunit_complex"] = 1
            complexes[subs[0]].add(name)
        for i, a in enumerate(subs):
            for b in subs[i + 1:]:
                pairs[key(a, b)]["corum_complex"] = 1
                complexes[key(a, b)].add(name)
    f.close()
    return n


def parse_complexportal(path, pairs, self_ev, complexes):
    """Human complexes from EBI. Stoichiometry says how many copies of each subunit."""
    f = opentext(path)
    rd = csv.DictReader(f, delimiter="\t")
    n = 0
    for row in rd:
        col = next((k for k in row if k and "stoich" in k.lower()), None)
        name = (row.get("Recommended name") or "").strip()
        subs = {}
        for part in (row.get(col) or "").split("|"):
            m = re.match(r"([A-Za-z0-9_.-]+)\((\d+)\)", part.strip())
            if m:
                subs[m.group(1).split("-")[0]] = int(m.group(2))
        if not subs:
            continue
        n += 1
        for a, copies in subs.items():
            if copies >= 2:                           # two or more copies of one subunit
                g = ACC2GENE.get(a, a)
                self_ev[g]["complexportal_multi_copy"] = 1
                complexes[g].add(name)
        genes = sorted({ACC2GENE.get(a, a) for a in subs})
        for i, a in enumerate(genes):
            for b in genes[i + 1:]:
                pairs[key(a, b)]["complexportal_complex"] = 1
                complexes[key(a, b)].add(name)
    f.close()
    return n


def parse_tsv_pairs(path, pairs, column, self_ev, ensg):
    """Lit-BM / HuRI: two Ensembl gene id columns, mapped to symbols via UniProt."""
    n = unmapped = 0
    with opentext(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 2 or not c[0].startswith("ENSG"):
                continue
            a, b = ensg.get(c[0].split(".")[0]), ensg.get(c[1].split(".")[0])
            if not (a and b):                         # no symbol for one of them
                unmapped += 1
                continue
            n += 1
            if a == b:
                self_ev[a][column] = 1
            else:
                pairs[key(a, b)][column] = 1
    if unmapped:
        print(f"    ({unmapped} rows had no gene symbol and were left out)")
    return n


COUNTS = ["biogrid_experiments", "intact_experiments", "string_experimental", "uniprot_binary",
          "corum_complex", "complexportal_complex", "lit_bm", "huri"]
SELF = ["biogrid_experiments", "intact_experiments", "uniprot_self",
        "uniprot_subunit_homodimer", "corum_single_subunit_complex",
        "complexportal_multi_copy", "lit_bm", "huri"]
ACC2GENE = {}   # UniProt accession -> gene symbol, filled by parse_uniprot


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refresh", action="store_true", help="download again even if the file is present")
    ap.add_argument("--only", nargs="*", choices=sorted(SOURCES),
                    help="download only these; every file already on disk is still parsed")
    ap.add_argument("--allow-bad-cert", action="store_true",
                    help="accept interactome-atlas.org's mismatched certificate (Lit-BM, HuRI)")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    if a.allow_bad_cert:
        import ssl
        ctx = ssl.create_default_context()
        ctx.check_hostname, ctx.verify_mode = False, ssl.CERT_NONE
        urllib.request.install_opener(
            urllib.request.build_opener(urllib.request.HTTPSHandler(context=ctx)))
        print("Certificates are not being checked for this run.\n")
    want = a.only or sorted(SOURCES)

    print("Downloading into", OUT)
    paths, rec = {}, {}
    for name in want:
        paths[name], rec[name] = download(name, a.refresh)

    pairs = defaultdict(lambda: defaultdict(int))
    self_ev = defaultdict(lambda: defaultdict(int))
    subunit, ensg, complexes = {}, {}, defaultdict(set)

    for name in SOURCES:                              # parse every file already downloaded,
        if not paths.get(name):                       # not only the ones fetched just now
            kept = os.path.join(OUT, name + EXT[name])
            if os.path.exists(kept) and not looks_wrong(kept):
                paths[name] = kept
                rec.setdefault(name, {"status": "kept from an earlier run",
                                      "file": os.path.basename(kept),
                                      "bytes": os.path.getsize(kept)})

    print("Parsing")
    if paths.get("uniprot"):                          # first: it maps ids for the others
        print("  uniprot interactions:", parse_uniprot(paths["uniprot"], pairs, self_ev, subunit, ensg))
    elif paths.get("litbm") or paths.get("huri") or paths.get("complexportal"):
        print("  note: without UniProt there is no id map, so names may stay as accessions")
    if paths.get("biogrid"):
        print("  biogrid rows:", parse_biogrid(paths["biogrid"], pairs, self_ev))
    if paths.get("intact"):
        dropped = defaultdict(int)
        print("  intact rows:", parse_intact(paths["intact"], pairs, self_ev, dropped))
        for why, k in sorted(dropped.items(), key=lambda x: -x[1]):
            print(f"    ({k:,} human rows left out: {why})")
    if paths.get("string_links") and paths.get("string_alias"):
        print("  string edges:", parse_string(paths["string_links"], paths["string_alias"], pairs))
    if paths.get("corum"):
        print("  corum complexes:", parse_corum(paths["corum"], pairs, self_ev, complexes))
    if paths.get("complexportal"):
        print("  complex portal:", parse_complexportal(paths["complexportal"], pairs, self_ev, complexes))
    if paths.get("litbm"):
        print("  lit-bm rows:", parse_tsv_pairs(paths["litbm"], pairs, "lit_bm", self_ev, ensg))
    if paths.get("huri"):
        print("  huri rows:", parse_tsv_pairs(paths["huri"], pairs, "huri", self_ev, ensg))

    pair_file = os.path.join(OUT, "human_pairs.csv")
    with open(pair_file, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene_A", "gene_B", *COUNTS, "n_sources", "complex_names"])
        for k in sorted(pairs):
            v = pairs[k]
            a_, b_ = k.split("|")
            n = sum(1 for c in COUNTS if v.get(c))
            w.writerow([a_, b_, *[v.get(c, 0) for c in COUNTS], n, "; ".join(sorted(complexes.get(k, ()))[:5])])

    self_file = os.path.join(OUT, "human_self.csv")
    with open(self_file, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", *SELF, "n_sources", "complex_names", "uniprot_subunit_text"])
        for g in sorted(set(self_ev) | set(subunit)):
            v = self_ev.get(g, {})
            n = sum(1 for c in SELF if v.get(c))
            w.writerow([g, *[v.get(c, 0) for c in SELF], n,
                        "; ".join(sorted(complexes.get(g, ()))[:5]), subunit.get(g, "")])

    with open(os.path.join(OUT, "sources.json"), "w") as f:
        json.dump({"retrieved": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                   "sources": rec, "pairs": len(pairs), "self": len(self_ev)}, f, indent=1)

    print(f"\n{len(pairs):,} gene pairs -> {pair_file}")
    print(f"{len(self_ev):,} genes with self-interaction or homodimer text -> {self_file}")
    failed = [n for n in want if rec.get(n, {}).get("status") == "failed"]
    if rec.get("corum", {}).get("status") == "failed":
        print("\nCORUM answered with its download page for every URL tried. Its site now loads"
              "\nfiles through the page itself. Download humanComplexes.txt.zip by hand from"
              "\nhttps://mips.helmholtz-muenchen.de/corum/ , save it in data/interactions/ as"
              "\ncorum.zip, and run this again: files already on disk are parsed as they are."
              "\nComplex Portal covers much of the same ground and needs no hand-holding.")
    if any("CERTIFICATE_VERIFY_FAILED" in str(rec.get(n, {}).get("tried", "")) for n in want):
        print("\ninteractome-atlas.org serves a certificate belonging to another host, so Lit-BM")
        print("and HuRI were refused. IntAct already holds most of their content. To fetch them")
        print("anyway, add --allow-bad-cert, which stops certificate checking for the whole run.")
    if failed:
        print("\nFailed, so the table is missing them:", ", ".join(failed))
        print("See sources.json for the exact errors.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
