#!/usr/bin/env python3
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, Moffitt Cancer Center
"""Perturbation connectivity: raw GPSAdb counts -> DD/UU/DU/UD matrices, TAL1/E-protein test, TF network page.

    python scripts/perturbation_connectivity.py                  # use every archive found in data/gpsadb
    python scripts/perturbation_connectivity.py --archives core  # only the five archives of the first analysis
    python scripts/perturbation_connectivity.py --download       # first fetch every missing archive (2.4 GB)

Levels for a pair of knockdowns (A, B), per downstream gene:
    DD down/down   UU up/up   DU down in A, up in B   UD up in A, down in B
"""
import argparse, hashlib, itertools, json, os, re, shutil, time, urllib.request, warnings, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import special, stats
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform
from statsmodels.nonparametric.smoothers_lowess import lowess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
DATA, REF = ROOT / "data/gpsadb", ROOT / "data/reference"
ZENODO = "https://zenodo.org/records/23585244/files/"
TFURL = "https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/"
PRE = "GPSAdb-2026.10.22-"
CORE = ["D10001-D10400", "D10401-D10818", "D21649-D22076", "D22077-D22542", "D24683-D25298"]
METHODS = ["knockout", "shRNA", "siRNA", "CRISPRi"]
LEVELS = ["DD", "UU", "DU", "UD"]
FDR, TH = 0.05, np.log2(1.5)                       # one cut-off everywhere: 5% FDR and 1.5-fold
# Datasets whose GPSAdb label or knockdown failed a manual check
EXCLUDE = {"D21948": "TAL1 RNA not reduced", "D25064": "TAL1 add-back, not a knockdown"}
PARTNERS = ["LMO1", "LDB1", "CBFA2T3", "LMO2"]     # TAL1-complex members that are not TFs
FAMILIES = {"TAL1 and E-proteins": ["TAL1", "LYL1", "TCF3", "TCF4", "TCF12", "LMO1", "LMO2", "LDB1", "GATA3"],
            "NF-kB": ["NFKB1", "NFKB2", "RELA", "RELB", "REL"]}

# Textbook relations used to check the scores. Every same-line pair that matches a row is reported, whatever it shows.
KNOWN = {"antagonists": [(["RB1"], ["E2F1", "E2F2", "E2F3"]), (["SMARCA4", "SMARCB1", "ARID1A"], ["EZH2", "SUZ12", "EED"]),
                         (["RELA", "RELB", "REL"], ["NFKB1", "NFKB2"]), (["TAL1", "LYL1"], ["TCF3", "TCF4", "TCF12"]), (["TP53"], ["MDM2", "MDM4"]),
                         (["MYC", "MYCN"], ["MXD1", "MNT", "MXI1", "MGA"])],
         "partners": [(["EWSR1"], ["FLI1", "ERG"]), (["MEF2A", "MEF2B", "MEF2C", "MEF2D"],) * 2, (["E2F1", "E2F2", "E2F3"],) * 2, (["EZH2", "SUZ12", "EED"],) * 2,
                      (["SMARCA4", "SMARCB1", "ARID1A"],) * 2, (["NFKB1", "NFKB2"],) * 2, (["RELA", "RELB", "REL"],) * 2, (["TCF3", "TCF4", "TCF12"],) * 2,
                      (["TAL1", "LYL1"], ["LMO1", "LMO2", "LDB1", "GATA1", "GATA2", "GATA3"]), (["MYC", "MYCN"], ["MAX"]), (["MLX"], ["MLXIP"]),
                      (["YAP1", "WWTR1"], ["TEAD1", "TEAD4"]), (["HIF1A", "EPAS1"], ["ARNT"])]}


def known_relation(a, b):
    for kind, sets in KNOWN.items():
        if any((a in x and b in y) or (b in x and a in y) for x, y in sets):
            return kind
    return ""


# ---------- inputs ----------
def fetch(name, folder, base, suffix=""):
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / name
    if not p.exists():
        print("downloading", name, flush=True)
        part = p.with_suffix(p.suffix + ".part")
        with urllib.request.urlopen(base + name + suffix, timeout=120) as r, open(part, "wb") as f:
            shutil.copyfileobj(r, f, 1 << 20)
        part.rename(p)
    return p


class Store:
    """Metadata, gene annotation and lazy access to the count files inside the archives."""
    def __init__(self, mode, download):
        want = [PRE + "metadata.zip"] + [f"{PRE}counts-{r}.zip" for r in CORE]
        if download:
            fetch("SHA256SUMS", DATA, ZENODO, "?download=1")
            listed = [l.split()[1].lstrip("*") for l in open(DATA / "SHA256SUMS") if l.strip()]
            for n in want if mode == "core" else [n for n in listed if n.startswith(PRE) and n.endswith(".zip")]:
                fetch(n, DATA, ZENODO, "?download=1")
        missing = [n for n in ["SHA256SUMS"] + want if not (DATA / n).exists()]
        if missing:
            raise SystemExit("Missing in data/gpsadb (use --download): " + ", ".join(missing))
        sums = {l.split()[1].lstrip("*"): l.split()[0] for l in open(DATA / "SHA256SUMS") if l.strip()}
        use = want if mode == "core" else sorted(p.name for p in DATA.glob(PRE + "*.zip"))
        for n in use:
            if hashlib.sha256((DATA / n).read_bytes()).hexdigest() != sums[n]:
                raise SystemExit("Checksum mismatch: " + n)
        self.archives = [n for n in use if "-counts-" in n]
        print("archives verified:", len(self.archives))
        mz = zipfile.ZipFile(DATA / (PRE + "metadata.zip"))
        self.meta = pd.read_csv(mz.open("metadata_detail_table.csv"))
        self.meta["num"] = self.meta.Dataset.str[1:].astype(int)
        rng = [tuple(map(int, re.search(r"D(\d+)-D(\d+)", n).groups())) for n in self.archives]
        self.meta["have"] = self.meta.num.map(lambda v: any(a <= v <= b for a, b in rng))
        ga = pd.read_csv(mz.open("gene_annotation_table.csv"))
        ga = ga[ga.gene_biotype == "protein_coding"].drop_duplicates("gene_id")
        self.G = np.array(ga.gene_id)
        self.gi = pd.Index(self.G)
        self.sym = np.array(ga.gene_name)
        self.ens = {}
        for s, i in zip(ga.gene_name, ga.gene_id):
            self.ens[s] = i
        self.z = {}
        for n in self.archives:
            zf = zipfile.ZipFile(DATA / n)
            for x in zf.namelist():
                self.z[os.path.basename(x)] = (zf, x)
        self.pb = self.meta.set_index("Dataset").pbgene
        self.pe = self.meta.set_index("Dataset").pb_ENSEMBL
        self.cache, self.raw, self.smp = {}, {}, {}

    def samples(self, d):
        if d not in self.smp:
            zf, x = self.z[d + "_metadata.csv"]
            self.smp[d] = pd.read_csv(zf.open(x), dtype=str)
        return self.smp[d]

    def raw_signs(self, d):
        """Uncorrected calls only, kept in one byte per gene so that thousands of datasets fit in memory."""
        if d not in self.raw:
            held = d in self.cache
            l, _, q, _ = self.de(d)
            self.raw[d] = signs(l, q)
            if not held:
                del self.cache[d]
        return self.raw[d]

    def keep_only(self, ds):
        for d in set(self.cache) - set(ds):
            del self.cache[d]

    def de(self, d):
        """(log2FC, t, FDR, residual df) over all protein-coding genes; NaN where not tested."""
        if d not in self.cache:
            zf, x = self.z[d + "_expression.csv"]
            X = pd.read_csv(zf.open(x), index_col=0)
            q = self.samples(d).set_index("sample").loc[X.columns]
            X = X[X.index.isin(self.gi)]
            X = X[~X.index.duplicated()]
            tr = (q.group == "treat").values
            keep, l, t, qv, d0 = moderated_t(X.values, tr)
            ix = self.gi.get_indexer(X.index)[keep]
            out = np.full((3, len(self.G)), np.nan, np.float32)
            out[0, ix], out[1, ix], out[2, ix] = l, t, qv
            self.cache[d] = (*out, d0 + len(tr) - 2)
        return self.cache[d]

    def target(self, d):
        return self.gi.get_indexer([self.pe[d]])[0]


# ---------- statistics ----------
def bh(p):
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    r = np.empty_like(q)
    r[o] = np.minimum(q, 1)
    return r


def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        t = special.polygamma(1, y)
        d = t * (1 - t / x) / special.polygamma(2, y)
        y += d
        if abs(d / y) < 1e-8:
            break
    return y


def moderated_t(X, tr):
    """Median-of-ratios size factors, logCPM, then a limma-trend style moderated t-test."""
    lib = X.sum(0)
    keep = ((X / lib * 1e6) >= 1).sum(1) >= 2
    Y = X[keep].astype(float)
    L = np.log(Y[(Y > 0).all(1)])
    sf = np.exp(np.median(L - L.mean(1, keepdims=True), 0))
    eff = sf / np.exp(np.log(sf).mean()) * np.exp(np.log(lib).mean())
    E = np.log2((Y + .5) / (eff + 1) * 1e6)
    a, b = E[:, tr], E[:, ~tr]
    n1, n2 = a.shape[1], b.shape[1]
    df = n1 + n2 - 2
    lfc = a.mean(1) - b.mean(1)
    s2 = (((a - a.mean(1, keepdims=True)) ** 2).sum(1) + ((b - b.mean(1, keepdims=True)) ** 2).sum(1)) / df
    s2 = np.maximum(s2, 1e-6)
    A = E.mean(1)
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    fit = lowess(e, A, frac=.3, delta=.05 * (A.max() - A.min()), return_sorted=False)
    v = np.mean((e - fit) ** 2) - special.polygamma(1, df / 2)
    if v > 1e-3:
        d0 = 2 * trigamma_inverse(v)
        s0 = np.exp(fit + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s0 = 1e6, np.exp(fit)
    sp = (d0 * s0 + df * s2) / (d0 + df)
    t = lfc / np.sqrt(sp * (1 / n1 + 1 / n2))
    return keep, lfc, t, bh(2 * stats.t.sf(abs(t), min(d0 + df, 1e6))), d0


def recentre(lfc, t, ref, df):
    """Subtract a reference profile (median of batch peers), keep the standard error, recompute FDR."""
    l = lfc - ref
    tn = l * np.abs(t / np.where(lfc == 0, np.nan, lfc))
    ok = np.isfinite(tn)
    q = np.full(len(l), np.nan)
    q[ok] = bh(2 * stats.t.sf(abs(tn[ok]), min(df, 1e6)))
    return l, tn, q


def peer_median(st, ds):
    P = np.stack([st.de(d)[0] for d in ds])
    return np.where(np.isfinite(P).sum(0) >= 3, np.nanmedian(P, 0), np.nan)


def signs(l, q):
    """-1 down, +1 up, 0 unchanged, 9 not testable."""
    return np.where(np.isfinite(q), ((q < FDR) & (l >= TH)).astype(int) - ((q < FDR) & (l <= -TH)).astype(int), 9).astype(np.int8)


def bicm(M, W, it):
    """Expected memberships that keep every list size and every gene's frequency (maximum entropy)."""
    M, W = M.astype(np.float32), W.astype(np.float32)
    r, c = M.sum(1, dtype=float), M.sum(0, dtype=float)
    tot = r.sum() + 1
    x, y = (r + .01) / np.sqrt(tot), (c + 1e-9) / np.sqrt(tot)
    rows = [slice(i, i + 100) for i in range(0, len(M), 100)]      # blocks of rows keep memory flat
    for _ in range(it):
        x1, dn = np.empty_like(x), np.zeros_like(y)
        for k in rows:
            x1[k] = r[k] / np.maximum((W[k] * y / (1 + np.outer(x[k], y))).sum(1), 1e-12)
            dn += (W[k] * x1[k][:, None] / (1 + np.outer(x1[k], y))).sum(0)
        y1 = c / np.maximum(dn, 1e-12)
        d = max(abs(x1 - x).max() / (x1.max() + 1e-9), abs(y1 - y).max() / (y1.max() + 1e-9))
        x, y = x1, y1
        if d < 1e-6:
            break
    P = np.empty(M.shape, np.float64 if M.size < 1e7 else np.float32)
    for k in rows:
        o = np.outer(x[k], y)
        P[k] = W[k] * o / (1 + o)
    return P


def above_chance(x, y, wt=None):
    """(opposing, concordant) sharing of two sign vectors: 0 = chance, 1 = largest possible overlap."""
    wt = np.ones(len(x)) if wt is None else wt
    n, s = wt.sum(), lambda m: (wt * m).sum()
    xu, xd, yu, yd = x == 1, x == -1, y == 1, y == -1
    a, b, c, d = s(xu), s(xd), s(yu), s(yd)
    eo, mo, ec, mc = (a * d + b * c) / n, min(a, d) + min(b, c), (a * c + b * d) / n, min(a, c) + min(b, d)
    return (s(xu & yd) + s(xd & yu) - eo) / max(mo - eo, 1), (s(xu & yu) + s(xd & yd) - ec) / max(mc - ec, 1)


def jaccard(A, B, W, small=0):
    I = A @ B.T
    na, nb = A @ W.T, W @ B.T
    with np.errstate(all="ignore"):
        return I, np.where((na >= small) & (nb >= small), 1 - I / (na + nb - I), np.nan)


def save(df, path, **k):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, **k)


def write_gmt(path, sets):
    """Gene-set file read by GSEA, clusterProfiler, fgsea and Enrichr: name, description, genes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join("\t".join([n, d, *g]) + "\n" for n, d, g in sets))


def finish(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------- step 1: K-562 and Hep G2 matrices ----------
def step_encode(st, out, S):
    m = st.meta
    enc = m[(m.num <= 10818) & m.CellLineName.isin(["K-562", "Hep G2"]) & m.method.isin(METHODS)].reset_index(drop=True)
    rows = []
    for d in enc.Dataset:
        q = st.samples(d)
        l, t, qv, df = st.de(d)
        j = st.target(d)
        rows.append((q[q.group == "control"].Experiment_name.iloc[0], l[j] if j >= 0 else np.nan, qv[j] if j >= 0 else np.nan))
    enc[["ctrl", "tLFC", "tQ"]] = rows
    u = enc[(enc.tLFC < 0) & (enc.tQ < FDR)].sort_values("tLFC").drop_duplicates(["CellLineName", "method", "pbgene"])
    u = u[u.method != "CRISPRi"].sort_values(["CellLineName", "method", "pbgene"])     # CRISPRi: two control groups only
    u["layer"] = u.CellLineName + " " + u.method.replace({"knockout": "KO"})
    w = u[u.groupby(["layer", "ctrl"]).pbgene.transform("size") >= 5].reset_index(drop=True)
    C, R = np.full((len(w), len(st.G)), 9, np.int8), np.full((len(w), len(st.G)), 9, np.int8)
    TA, T0 = np.full(C.shape, np.nan), np.full(C.shape, np.nan)
    for _, ix in w.groupby(["layer", "ctrl"]).groups.items():
        for i in ix:
            d = w.Dataset[i]
            l, t, qv, df = st.de(d)
            c = recentre(l, t, peer_median(st, [w.Dataset[k] for k in ix if k != i]), df)
            j = st.target(d)
            C[i], R[i], TA[i], T0[i] = signs(c[0], c[2]), signs(l, qv), c[1], t
            for M in (C, R):
                M[i, j] = 9
            TA[i, j] = T0[i, j] = np.nan
    S["encode_datasets"], S["encode_genes"] = len(w), int(w.pbgene.nunique())
    edges, shared = [], {}
    for layer in sorted(w.layer.unique()):
        k = np.where(w.layer == layer)[0]
        nm, ct, tag = w.pbgene.values[k], w.ctrl.values[k], layer.replace(" ", "_")
        a, b = np.triu_indices(len(k), 1)
        same = ct[a] == ct[b]
        for kind, M in (("corrected", C), ("uncorrected", R)):
            W = (M[k] != 9).astype(float)
            Wk = W.sum(0) > 0
            W, U, D = W[:, Wk], (M[k][:, Wk] == 1).astype(float), (M[k][:, Wk] == -1).astype(float)
            PU, PD = bicm(U, W, 300), bicm(D, W, 300)
            z = {}
            tab = dict(layer=layer, A=nm[a], B=nm[b], same_control_group=same)
            for lev, X, Y, PX, PY in (("DD", D, D, PD, PD), ("UU", U, U, PU, PU), ("DU", D, U, PD, PU), ("UD", U, D, PU, PD)):
                Ex = PX @ PY.T
                V = Ex - (PX ** 2) @ (PY ** 2).T
                O, J = jaccard(X, Y, W, 10)
                z[lev] = (O - Ex) / np.sqrt(V + 1e-9)
                tab.update({lev: O[a, b].astype(int), "E_" + lev: Ex[a, b], "z_" + lev: z[lev][a, b]})
                if kind == "corrected":
                    f = out / "distance_matrices_corrected"
                    zz = z[lev].copy()
                    np.fill_diagonal(zz, np.nan)
                    save(pd.DataFrame(J, nm, nm).round(4), f / f"{tag}_{lev}_jaccard_distance.csv")
                    save(pd.DataFrame(O.astype(int), nm, nm), f / f"{tag}_{lev}_shared_gene_count.csv")
                    save(pd.DataFrame(zz, nm, nm).round(3), f / f"{tag}_{lev}_excess_over_chance_z.csv")
            shared.setdefault(layer, {})[kind] = float(np.median(((z["DD"] + z["UU"]) / 2)[a, b][same]))
            if kind == "corrected":
                t_, P = pd.DataFrame(tab), []
                for lev in LEVELS:                  # empirical z within deciles of expected overlap
                    x = t_["z_" + lev]
                    g = pd.qcut(t_["E_" + lev].rank(method="first"), 10, labels=False)
                    md = x.groupby(g).transform("median")
                    sd = (x - md).abs().groupby(g).transform("median") * 1.4826
                    P.append(stats.norm.sf((x - md) / np.maximum(sd, 1)))
                qv = bh(np.concatenate(P)).reshape(4, -1)
                for i, lev in enumerate(LEVELS):
                    t_["q_" + lev] = qv[i]
                    t_["edge_" + lev] = (qv[i] < FDR) & (t_[lev] >= 10) & ((t_[lev] + .5) / (t_["E_" + lev] + .5) >= 1.5)
                edges.append(t_)
    h = pd.concat(edges, ignore_index=True)
    e = h[h[["edge_" + l for l in LEVELS]].any(axis=1)]
    save(e.round(4), out / "encode_pilot/pilot_edges.csv", index=False)
    save(w[["Dataset", "pbgene", "layer", "ctrl", "tLFC"]].round(3), out / "encode_pilot/pilot_datasets_used.csv", index=False)
    S["encode_edges"] = len(e)
    S["shared_control_excess"] = shared
    # does a knockdown recognise itself in the other cell line?
    def self_match(T, la, lb):
        ia, ib = np.where(w.layer == la)[0], np.where(w.layer == lb)[0]
        g = np.isfinite(T[np.r_[ia, ib]]).mean(0) > .95
        X, Y = [np.nan_to_num(np.clip(T[i][:, g], -10, 10)) for i in (ia, ib)]
        c = np.corrcoef(X - X.mean(0), Y - Y.mean(0))[:len(ia), len(ia):]
        s = w.pbgene.values[ia][:, None] == w.pbgene.values[ib][None]
        return int(s.sum()), float(np.mean([(c[i] < c[i, j]).mean() > .95 for i, j in zip(*np.where(s))]))
    la, lb = "Hep G2 shRNA", "K-562 shRNA"
    S["same_gene_top5pct"] = dict(uncorrected=self_match(T0, la, lb), corrected=self_match(TA, la, lb))
    # do edges repeat between cell lines more than chance (gene-label permutation)?
    gs = sorted(set(w[w.layer == la].pbgene) & set(w[w.layer == lb].pbgene))
    ii = {x: i for i, x in enumerate(gs)}
    def mat(layer, lev):
        q = h[(h.layer == layer) & h.A.isin(gs) & h.B.isin(gs)]
        M, i, j = np.zeros((len(gs),) * 2, bool), q.A.map(ii).values, q.B.map(ii).values
        M[i, j] = q["edge_" + lev]
        M[j, i] = q["edge_" + {"DU": "UD"}.get(lev, lev)]
        return M
    rng, rep = np.random.default_rng(1), {}
    mats = {l: (mat(la, l), mat(lb, l), .5 if l != "DU" else 1) for l in ("DD", "UU", "DU")}
    perms = [rng.permutation(len(gs)) for _ in range(1000)]
    for l, (X, Y, f) in mats.items():
        nul = [(X & Y[np.ix_(p, p)]).sum() * f for p in perms]
        rep["DU/UD" if l == "DU" else l] = dict(observed=int((X & Y).sum() * f), chance=round(float(np.mean(nul)), 2))
    S["edges_in_both_lines"] = rep
    fig, ax = plt.subplots(figsize=(6, 3), layout="constrained")
    y = np.arange(len(shared))
    ax.scatter([v["uncorrected"] for v in shared.values()], y, marker="s", c="#8A8A8A", label="uncorrected")
    ax.scatter([v["corrected"] for v in shared.values()], y, c="#1F5FA8", label="corrected")
    ax.axvline(0, c="k", lw=.7, ls=":")
    ax.set_yticks(y, list(shared))
    ax.set_xlabel("Median DD/UU excess over chance (z), pairs sharing controls")
    ax.legend(frameon=False)
    finish(fig, out / "encode_pilot/shared_control_check.png")


# ---------- step 2: TAL1 and E-proteins in Jurkat ----------
SERIES = {"TAL1": "D22357", "TCF3": "D22351", "TCF12": "D22353", "LMO1": "D22354", "GATA3": "D22352", "RUNX1": "D22356",
          "MYB": "D22355", "ARID5B": "D22350"}


def step_tal1(st, out, S):
    f, ser = out / "TAL1_Eprotein_Jurkat", list(SERIES)
    de = {k: st.de(d) for k, d in SERIES.items()}
    g = np.where(np.all([np.isfinite(v[0]) for v in de.values()], 0))[0]
    g = g[np.argsort(st.G[g])]
    L = pd.DataFrame({k: v[0][g].astype(float) for k, v in de.items()})
    T = pd.DataFrame({k: v[1][g].astype(float) for k, v in de.items()})
    Q = pd.DataFrame({k: v[2][g].astype(float) for k, v in de.items()})
    df = {k: v[3] for k, v in de.items()}
    own = {k: np.where(st.sym[g] == k)[0] for k in ser}

    def corrected(k, ref):
        return recentre(L[k].values, T[k].values, L[ref].median(axis=1).values, df[k])

    # 2a. level matrices, each knockdown against the median of the other seven
    s7 = np.stack([signs(*[corrected(k, [x for x in ser if x != k])[i] for i in (0, 2)]) for k in ser])
    for i, k in enumerate(ser):
        s7[i, own[k]] = 0
    W = np.ones(s7.shape)
    for lev, a, b in (("DD", -1, -1), ("UU", 1, 1), ("DU", -1, 1), ("UD", 1, -1)):
        save(pd.DataFrame(jaccard((s7 == a) * 1., (s7 == b) * 1., W)[1], ser, ser).round(4), f / f"Jurkat_{lev}_jaccard_distance.csv")

    # 2b. gene classes that agree with and without control correction (reference: the five non-bHLH knockdowns)
    peers = ["LMO1", "GATA3", "RUNX1", "MYB", "ARID5B"]
    trio = ["TAL1", "TCF3", "TCF12"]
    raw = {k: signs(L[k].values, Q[k].values).astype(int) for k in trio}
    cor5 = {k: corrected(k, peers) for k in trio}
    fix = {k: signs(cor5[k][0], cor5[k][2]).astype(int) for k in trio}
    for k in trio:
        raw[k][own[k]] = 0
    names = {(-1, -1): "DD", (1, 1): "UU", (1, -1): "UD", (-1, 1): "DU"}
    def level(s):
        E = np.where(s["TCF3"] * s["TCF12"] == -1, 0, np.sign(s["TCF3"] + s["TCF12"]))
        return np.array([names.get(x, "") for x in zip(s["TAL1"], E)])
    r = pd.DataFrame({"ensembl": st.G[g], "gene": st.sym[g]})
    for k in trio:
        r[k + "_log2FC"], r[k + "_FDR"], r[k + "_log2FC_corr"], r[k + "_FDR_corr"] = L[k], Q[k], cor5[k][0], cor5[k][2]
    p = raw["TCF3"] * raw["TCF12"]
    r["E_support"] = np.select([p == 1, p == -1, raw["TCF3"] != 0, raw["TCF12"] != 0], ["both", "conflict", "TCF3 only", "TCF12 only"], "none")
    r["level_uncorrected"], r["level_corrected"] = level(raw), level(fix)
    r["level"] = np.where(r.level_uncorrected == r.level_corrected, r.level_uncorrected, "")
    ab = st.de("D25064")                               # independent study: TAL1 restored in TAL1-depleted Jurkat
    r["TAL1_addback_log2FC"], r["TAL1_addback_FDR"] = ab[0][g], ab[2][g]
    save(r[(r.level_uncorrected != "") | (r.level_corrected != "")].sort_values(["level", "TAL1_log2FC"], ascending=False).round(4),
         f / "tal1_eprotein_genes.csv", index=False)
    about = {"DD": "down on TAL1 loss and on E-protein loss", "UU": "up on TAL1 loss and on E-protein loss",
             "UD": "up on TAL1 loss, down on E-protein loss", "DU": "down on TAL1 loss, up on E-protein loss"}
    gs = out / "gene_sets"
    write_gmt(gs / "tal1_eprotein_levels.gmt", [(f"TAL1_vs_Eprotein__JURKAT__{l}", about[l], sorted(r.gene[r.level == l])) for l in LEVELS])
    write_gmt(gs / "tal1_eprotein_background.gmt", [("TAL1_vs_Eprotein__JURKAT__background", "genes tested in all eight Jurkat knockdowns", sorted(set(r.gene)))])
    chk = {}
    for lev in LEVELS:
        v = r.TAL1_addback_log2FC[(r.level == lev) & r.TAL1_addback_log2FC.notna()]
        chk[lev] = dict(genes=int((r.level == lev).sum()), measured=len(v), as_predicted=int(((v > 0) if lev[0] == "D" else (v < 0)).sum()))
    S["tal1_levels_vs_addback"] = chk

    # 2c. antagonism score: does loss of A raise the genes that B activates, beyond A's own up/down balance?
    def pair(a, b, mode):
        ref, o = [x for x in ser if x not in (a, b)], []
        for k in (a, b):
            if mode == "batch_corrected":
                l, _, q = corrected(k, ref)
            else:
                l, q = L[k].values, bh(2 * stats.t.sf(T[k].abs(), df[k]))
            s = signs(l, q).astype(int)
            s[np.r_[own[a], own[b]]] = 0
            o.append(s)
        return o
    rows, cl = [], {}
    for mode in ("batch_corrected", "uncorrected"):
        for a, b in itertools.permutations(ser, 2):
            x, y = pair(a, b, mode)
            if ser.index(a) < ser.index(b):
                cl[mode, a, b] = (x, y)
            n = lambda i, j: int(((x == i) & (y == j)).sum())
            UD, DD, U0, D0, DU, UU = n(1, -1), n(-1, -1), n(1, 0), n(-1, 0), n(-1, 1), n(1, 1)
            s = np.log2((UD + .5) * (D0 + .5) / ((DD + .5) * (U0 + .5)))
            se = np.sqrt(sum(1 / (v + .5) for v in (UD, DD, U0, D0))) / np.log(2)
            rows.append(dict(correction=mode, lost_gene_A=a, activator_B=b, UD=UD, DD=DD, DU=DU, UU=UU, UD_proportion=UD / max(UD + DD, 1),
                             baseline_proportion=U0 / max(U0 + D0, 1), antagonism_score_log2OR=s, CI95_low=s - 1.96 * se, CI95_high=s + 1.96 * se,
                             fisher_p=stats.fisher_exact([[UD, DD], [U0, D0]])[1]))
    sc = pd.DataFrame(rows).sort_values(["correction", "antagonism_score_log2OR"], ascending=[True, False])
    save(sc.round(4), f / "jurkat_antagonism_scores.csv", index=False)
    top = sc[(sc.correction == "batch_corrected")].iloc[0]
    x = sc[(sc.correction == "batch_corrected") & (sc.lost_gene_A == "TAL1") & (sc.activator_B == "TCF3")].iloc[0]
    v, w = cl["batch_corrected", "TAL1", "TCF3"]
    S["antagonism_example"] = dict(genes=len(g), UD=int(x.UD), DD=int(x.DD), up_elsewhere=int(((v == 1) & (w == 0)).sum()), down_elsewhere=int(((v == -1) & (w == 0)).sum()),
                                   score=float(x.antagonism_score_log2OR), low=float(x.CI95_low), high=float(x.CI95_high))
    S["top_antagonist_pair"] = [top.lost_gene_A, top.activator_B, round(top.antagonism_score_log2OR, 3), round(top.CI95_low, 3), round(top.CI95_high, 3)]

    # 2d. gene score: weaker of the TAL1 and E-protein effects, positive when they oppose
    md = L[peers].median(axis=1)
    se = (L / T).abs()
    zt = (L.TAL1 - md) / se.TAL1
    ze = ((L.TCF3 - md) / se.TCF3 + (L.TCF12 - md) / se.TCF12) / np.sqrt(2)
    r["antagonism_z"] = np.minimum(zt.abs(), ze.abs()) * np.where(np.sign(zt) != np.sign(ze), 1, -1)
    act = (fix["TCF3"] == -1) | (fix["TCF12"] == -1)
    save(r[act].sort_values("antagonism_z", ascending=False)[["ensembl", "gene", "antagonism_z", "level", "E_support"] + [k + "_log2FC" for k in trio] +
         ["TAL1_addback_log2FC"]].round(3), f / "tal1_gene_antagonism_scores.csv", index=False)
    ok = act & r.TAL1_addback_log2FC.notna().values
    S["fall_on_addback"] = {n: round(float((r.TAL1_addback_log2FC[ok & c] < 0).mean()), 3) for n, c in
                            (("score>2", r.antagonism_z > 2), ("score<-2", r.antagonism_z <= -2))}

    # 2e. pair-specific sharing matrices, resampling of TAL1's nearest partners, clustering figure
    M = {}
    for mode in ("batch_corrected", "uncorrected"):
        o, c = np.zeros((8, 8)), np.zeros((8, 8))
        for i, j in itertools.combinations(range(8), 2):
            o[i, j], c[i, j] = above_chance(*cl[mode, ser[i], ser[j]])
        M[mode] = (o + o.T, c + c.T)
        rng, hit = np.random.default_rng(3), 0
        for _ in range(1000):
            wt = rng.multinomial(len(g), np.full(len(g), 1 / len(g))).astype(float)
            v = [above_chance(*cl[mode, "TAL1", k], wt)[0] for k in ser[1:]]
            hit += {ser[1:][i] for i in np.argsort(v)[-2:]} == {"TCF3", "TCF12"}
        S.setdefault("TCF3_TCF12_are_TAL1_top_two", {})[mode] = hit / 1000
    fig, axs = plt.subplots(2, 1, figsize=(6, 9), layout="constrained")
    for ax, X, t, cm in zip(axs, M["batch_corrected"], ("opposing (UD + DU)", "concordant (DD + UU)"), ("Oranges", "Blues")):
        d = 1 - np.clip(X, 0, 1)
        np.fill_diagonal(d, 0)
        save(pd.DataFrame(d, ser, ser).round(3), f / f"Jurkat_8TF_{t.split()[0]}_distance_pair_specific.csv")
        od = dendrogram(linkage(squareform(d, checks=False), "average", optimal_ordering=True), no_plot=True)["leaves"]
        V = X[np.ix_(od, od)].copy()
        np.fill_diagonal(V, np.nan)
        im = ax.imshow(np.clip(V, 0, None), cmap=cm)
        for i, j in itertools.permutations(range(8), 2):
            ax.text(j, i, f"{V[i, j]:.2f}", ha="center", va="center", fontsize=8, color="w" if V[i, j] > .65 * np.nanmax(V) else "k")
        ax.set_xticks(range(8), [ser[i] for i in od], rotation=45)
        ax.set_yticks(range(8), [ser[i] for i in od])
        ax.set_title("Sharing above chance: " + t, loc="left")
        fig.colorbar(im, ax=ax, shrink=.7, label="0 = chance, 1 = maximum")
    finish(fig, f / "tal1_ud_clustering.png")
    fig, ax = plt.subplots(figsize=(6, 5), layout="constrained")
    ax.scatter(r.TCF3_log2FC, r.TAL1_log2FC, s=3, c="#D0D0D0", lw=0)
    for lev, c, m in (("UD", "#C2410C", "^"), ("DU", "#8A5A00", "v"), ("DD", "#1F5FA8", "s"), ("UU", "#4B8F8C", "D")):
        k = r.level == lev
        ax.scatter(r.TCF3_log2FC[k], r.TAL1_log2FC[k], s=24, c=c, marker=m, lw=0, label=f"{lev} ({k.sum()})")
    for n in ("RAG1", "RAG2", "PTCRA", "RORC"):
        x = r[r.gene == n].iloc[0]
        ax.annotate(n, (x.TCF3_log2FC, x.TAL1_log2FC), xytext=(-6, 8), textcoords="offset points", ha="right", fontstyle="italic", fontsize=9)
    ax.axhline(0, c="k", lw=.6)
    ax.axvline(0, c="k", lw=.6)
    ax.set_xlabel("TCF3 (E2A) knockdown, log2 fold change")
    ax.set_ylabel("TAL1 knockdown, log2 fold change")
    ax.legend(frameon=False)
    finish(fig, f / "tal1_eprotein_levels.png")


# ---------- step 3: TF network across cell lines ----------
def step_network(st, out, S):
    f = out / "TF_network"
    st.keep_only([])
    broad = set((REF / "hs_hgnc_tfs.txt").read_text().split())
    curated = set((REF / "hs_hgnc_curated_tfs.txt").read_text().split())
    m = st.meta[st.meta.have & st.meta.method.isin(METHODS)]
    grp = pd.Series({d: "|".join(sorted(q.loc[q.group == "control", "sample"])) for d in m.Dataset for q in [st.samples(d)]})
    size = grp.map(grp.value_counts())
    cand = m[m.pbgene.isin(broad | set(PARTNERS)) & ~m.Dataset.isin(EXCLUDE)]
    big = set(cand.Dataset[cand.Dataset.map(size) >= 5].map(grp))
    need = set(cand.Dataset) | set(grp.index[grp.isin(big)])
    usable = []
    for d in grp.index:                                # every dataset that is a candidate or a batch peer
        if d in need:
            n = st.samples(d).group.eq("treat")
            if min(n.sum(), (~n).sum()) >= 2:
                st.de(d)
                usable.append(d)
    peers = {}
    for d in usable:
        peers.setdefault(grp[d], []).append(d)
    rows, call, eff = [], [], []
    for c in cand.itertuples():
        d = c.Dataset
        j = st.target(d)
        if d not in st.cache or j < 0:
            continue
        l, t, q, df = st.de(d)
        if not (q[j] < FDR and l[j] < 0):              # the target's RNA must fall
            continue
        how, tt = "none", t[j]
        if size[d] >= 5:
            pe = [x for x in peers[grp[d]] if x != d and st.pb[x] != c.pbgene]
            if len(pe) >= 4:
                l, _, q = recentre(l, t, peer_median(st, pe), df)
                how = "peers"
        s = signs(l, q)
        s[j] = 9
        rows.append(dict(Dataset=d, TF=c.pbgene, line=c.CellLineName, method=c.method, cg=grp[d], correction=how, tt=tt, nU=(s == 1).sum(), nD=(s == -1).sum()))
        call.append(s)
        eff.append(l.astype(np.float32))
    K = pd.DataFrame(rows)
    fell = len(K)
    K["i"] = range(len(K))
    K = K[(K.nU >= 30) & (K.nD >= 30)].sort_values("tt").drop_duplicates(["TF", "line"]).sort_values(["line", "TF"]).reset_index(drop=True)
    X, F = np.stack([call[i] for i in K.i]), np.stack([eff[i] for i in K.i])
    del call, eff
    st.keep_only(set(K.Dataset) | {d for ds in peers.values() if len(ds) >= 5 for d in ds})
    K["curated_TF"] = K.TF.isin(curated)
    n = len(K)
    S["network"] = dict(nodes=n, genes=int(K.TF.nunique()), curated_TFs=int(K.TF[K.curated_TF].nunique()), curated_nodes=int(K.curated_TF.sum()),
                        cell_lines=int(K.line.nunique()))
    S["funnel"] = dict(all_datasets=len(st.meta), loss_of_function=len(m), regulators=len(cand), target_fell=fell, nodes=n,
                       nodes_corrected=int((K.correction == "peers").sum()), protein_coding_genes=len(st.G))
    W = (X != 9).astype(np.float32)
    g = (W.sum(0) >= .3 * n) & (((X == 1) | (X == -1)).sum(0) >= 2)
    XF = np.where(g, X, 9)                             # all genes, untested ones marked 9
    X, W = X[:, g], W[:, g]
    U, D = (X == 1).astype(np.float32), (X == -1).astype(np.float32)
    PU, PD = bicm(U, W, 150).astype(np.float32), bicm(D, W, 150).astype(np.float32)
    nu, nd = U @ W.T, D @ W.T
    k = lambda O, E, M: np.clip((O - E) / np.maximum(M - E, 1), -1, 1)
    UD, UDe, mx = U @ D.T, PU @ PD.T, np.minimum(nu, nd.T)
    opp = k(UD + UD.T, UDe + UDe.T, mx + mx.T)
    con = k(U @ U.T + D @ D.T, PU @ PU.T + PD @ PD.T, np.minimum(nu, nu.T) + np.minimum(nd, nd.T))
    cg, line, tf = K.cg.values, K.line.values, K.TF.values
    bad = (cg[:, None] == cg[None]) & (K.correction.values == "none")[:, None] & ~np.eye(n, dtype=bool)
    opp[bad] = con[bad] = 0                            # shared controls that cannot be corrected
    lab = [f"{a}|{b}" for a, b in zip(tf, line)]
    for name, M in (("UD_directional_distance_row_up_column_down", k(UD, UDe, mx)), ("opposing_UD_plus_DU_distance", opp), ("concordant_DD_plus_UU_distance", con)):
        M = 1 - np.clip(M.astype(float), 0, 1)
        M[bad] = np.nan
        np.fill_diagonal(M, np.nan if "UD_dir" in name else 0)
        save(pd.DataFrame(M, lab, lab).round(3), f / f"{name}.csv")
    save(pd.DataFrame(UD.astype(int), lab, lab), f / "UD_shared_gene_count_row_up_column_down.csv")

    def same_batch(a, b):
        """Two knockdowns from one batch: correct both with the same peers, leaving out the pair itself."""
        rf = [d for d in peers[grp[a]] if st.pb[d] not in (st.pb[a], st.pb[b])]
        if len(rf) < 3:
            return None
        ref, s, fc = peer_median(st, rf), [], []
        for d in (a, b):
            l, t, _, df = st.de(d)
            l, _, q = recentre(l, t, ref, df)
            s.append(signs(l, q))
            fc.append(l)
        for d in (a, b):
            if st.target(d) >= 0:
                s[0][st.target(d)] = s[1][st.target(d)] = 9
        ok = (s[0] != 9) & (s[1] != 9)
        full = (np.where(ok, s[0], 9), np.where(ok, s[1], 9), *fc)
        x, y = s[0][ok], s[1][ok]
        if min((x != 0).sum(), (y != 0).sum()) < 40:
            return None
        c = lambda i, j: int(((x == i) & (y == j)).sum())
        return (*above_chance(x, y), c(1, -1), c(-1, 1), c(-1, -1), c(1, 1), full)

    def small_batch(a, b):
        """Batches too small to correct: score uncorrected. Read it only against other small-study pairs (N3)."""
        s = [st.raw_signs(d).copy() for d in (a, b)]
        for d in (a, b):
            if st.target(d) >= 0:
                s[0][st.target(d)] = s[1][st.target(d)] = 9
        ok = (s[0] != 9) & (s[1] != 9)
        x, y = s[0][ok], s[1][ok]
        if min((x != 0).sum(), (y != 0).sum()) < 40:
            return None
        c = lambda i, j: int(((x == i) & (y == j)).sum())
        return (*above_chance(x, y), c(1, -1), c(-1, 1), c(-1, -1), c(1, 1), (np.where(ok, s[0], 9), np.where(ok, s[1], 9)))

    # Splitting the control samples does not remove same-study similarity: controls as a group differ from all
    # knockdowns. So small studies are ranked against ordinary pairs from other small studies instead.
    N3, N3g = [], []
    for ctl, ds in grp.groupby(grp).groups.items():
        if 2 <= len(ds) <= 8:
            for a_, b_ in itertools.combinations(ds, 2):
                if st.pb[a_] != st.pb[b_] and min(min(q.eq("treat").sum(), q.eq("control").sum()) for q in (st.samples(d).group for d in (a_, b_))) >= 2:
                    v = small_batch(a_, b_)
                    if v:
                        N3.append(v[:2])
                        N3g.append(ctl)
    N3, N3g = np.array(N3), np.array(N3g)
    S["small_study_null"] = dict(pairs=len(N3), studies=int(len(set(N3g))), median_opposing=round(float(np.median(N3[:, 0])), 3),
                                 median_concordant=round(float(np.median(N3[:, 1])), 3))

    # empirical nulls: ordinary same-batch pairs; pairs from different cell lines
    allp = [(a, b) for ds in peers.values() if len(ds) >= 5 for a, b in itertools.combinations(ds, 2) if st.pb[a] != st.pb[b]]
    pick = np.random.default_rng(5).choice(len(allp), min(2500, len(allp)), replace=False)
    N1 = np.array([r[:2] for r in (same_batch(*allp[i]) for i in pick) if r])
    a, b = np.triu_indices(n, 1)
    q = (line[a] != line[b]) & (tf[a] != tf[b])
    N2 = np.c_[opp[a[q], b[q]], con[a[q], b[q]]]
    crispri = ((K.method == "CRISPRi") & (K.line == "K-562")).values
    E = []
    for i, j in zip(a, b):
        if line[i] != line[j]:
            continue
        batch = cg[i] == cg[j]
        r = same_batch(K.Dataset[i], K.Dataset[j]) if batch else (float(opp[i, j]), float(con[i, j]), int(UD[i, j]), int(UD[j, i]),
                                                                int((D[i] * D[j]).sum()), int((U[i] * U[j]).sum()))
        mode = "corrected batch" if batch else "no shared controls"
        if r is None and batch and K.correction[i] == K.correction[j] == "none":
            r, mode = small_batch(K.Dataset[i], K.Dataset[j]), "small batch"
        if r is None:
            continue
        N = {"corrected batch": N1, "no shared controls": N2, "small batch": N3[N3g != cg[i]]}[mode]
        E.append((i, j, tf[i], tf[j], line[i], batch and mode != "small batch", mode, *r[:6], *((1 + (N[:, c] >= r[c]).sum()) / (1 + len(N)) for c in (0, 1)), bool(crispri[i] and crispri[j])))
    E = pd.DataFrame(E, columns=["i", "j", "A", "B", "line", "same_batch", "mode", "opp", "conc", "UD", "DU", "DD", "UU", "p_opp", "p_conc", "block"])
    S["pairs_tested_same_line"] = len(E)
    E["q_opp"], E["q_conc"] = bh(E.p_opp.values), bh(E.p_conc.values)
    x = E[(E.q_opp < .1) | (E.q_conc < .1)]
    S["pairs_FDR10"] = [[a_, b_, c_, "opposing" if q_ < .1 else "same direction", bool(z_)] for a_, b_, c_, q_, z_ in zip(x.A, x.B, x.line, x.q_opp, x.block)]
    E["known"] = [known_relation(a_, b_) for a_, b_ in zip(E.A, E.B)]
    # K-562 CRISPRi pairs within one batch show hidden block structure, so they are left out
    E = E[~E.block].drop(columns="block").reset_index(drop=True)
    S["pairs_by_design"] = {k_: int(v_) for k_, v_ in E["mode"].value_counts().items()}
    S["null_sizes"] = {"corrected batch": len(N1), "small batch": len(N3), "no shared controls": len(N2)}
    x = E[(E.A == "TAL1") & (E.B == "TCF3") & (E.line == "JURKAT")]
    if len(x):                                         # the worked example on the methods page
        x = x.iloc[0]
        u, v = same_batch(K.Dataset[x.i], K.Dataset[x.j])[6][:2]
        u, v = u[u != 9], v[v != 9]
        S["pair_example"] = dict(genes=len(u), A_up=int((u == 1).sum()), A_down=int((u == -1).sum()), B_up=int((v == 1).sum()), B_down=int((v == -1).sum()),
                                 UD=int(x.UD), DU=int(x.DU), DD=int(x.DD), UU=int(x.UU), opposing=float(x.opp), same=float(x.conc), p_opposing=float(x.p_opp))
    x = E[E["mode"] == "small batch"]
    S["small_batch_scan"] = dict(pairs=len(x), FDR10_opposing=int((bh(x.p_opp.values) < .1).sum()) if len(x) else 0,
                                 top=x.sort_values("p_opp").head(12)[["A", "B", "line", "opp", "conc", "p_opp"]].round(3).values.tolist())
    for c in ("opp", "conc"):                          # specificity against both partners' usual value in that line
        z = np.full(len(E), np.nan)
        for _, x in E.groupby("line"):
            if len(x) >= 6:
                md = pd.concat([x[["i", c]].set_axis(["n", c], axis=1), x[["j", c]].set_axis(["n", c], axis=1)]).groupby("n")[c].median()
                sd = max(1.4826 * (x[c] - x[c].median()).abs().median(), .03)
                z[x.index] = (x[c] - np.maximum(md[x.i].values, md[x.j].values)).values / sd
        E["z_" + c] = z
    # Display rule. The same-batch cut-offs were set by eye with TAL1 in view: treat edges as candidates, not discoveries.
    def rule(c, other, cnt, lo):
        s = E[["z_" + c]].fillna(3).values[:, 0]
        win = E[c] > E[other] if c == "opp" else E[c] >= E[other]
        return win & (cnt >= 20) & np.select([E.same_batch, E["mode"] == "small batch"], [(E[c] >= lo) & (s > .7), E["p_" + c] < .05],
                                             (E["p_" + c] < .01) & (s > 2))
    E["strong"] = np.select([rule("opp", "conc", E.UD + E.DU, .08), rule("conc", "opp", E.DD + E.UU, .25)], ["opposing", "concordant"], "")
    save(K.drop(columns=["i", "tt", "cg"]), f / "nodes.csv", index=False)
    exact = ["p_opp", "p_conc", "q_opp", "q_conc"]     # keep small p-values unrounded
    save(E.drop(columns=["i", "j"]).round({c: 4 for c in E.select_dtypes("float") if c not in exact}), f / "same_line_edges.csv", index=False)
    x = E[E.known != ""].sort_values(["known", "A", "B", "line"])
    save(x[["known", "A", "B", "line", "mode", "opp", "conc", "UD", "DU", "DD", "UU", "p_opp", "p_conc"]].round(4), f / "known_complexes.csv", index=False)
    da, dp = (x.opp - x.conc)[x.known == "antagonists"], (x.opp - x.conc)[x.known == "partners"]
    if len(da) and len(dp):
        u_, p_ = stats.mannwhitneyu(da, dp, alternative="greater")
        S["known_complexes"] = dict(antagonists=len(da), partners=len(dp), auc=round(float(u_ / len(da) / len(dp)), 3), p=float(p_),
                                    antagonists_leaning_opposing=int((da > 0).sum()), partners_leaning_same=int((dp < 0).sum()))
    # pairs tested in several lines: do they oppose in every one of them more often than chance?
    y = E.assign(key=["|".join(sorted(v)) for v in zip(E.A, E.B)], d=E.opp - E.conc)
    y = y[y.groupby("key").line.transform("nunique") >= 2]
    t = y.groupby("key").agg(lines_tested=("line", "nunique"), lines=("line", "; ".join), weakest=("d", "min"), median=("d", "median"))
    save(t.sort_values(["weakest"], ascending=False).round(3), f / "pairs_in_several_lines.csv")
    rg, nul = np.random.default_rng(0), []
    for _ in range(500):
        z = y.d.groupby(y.line).transform(lambda v: rg.permutation(v.values))
        nul.append(int((z.groupby(y.key).min() > .03).sum()))
    ob = int((t.weakest > .03).sum())
    S["opposing_in_every_line"] = dict(pairs_tested=len(t), observed=ob, chance=round(float(np.mean(nul)), 1), p=(1 + sum(v >= ob for v in nul)) / 501)
    pv = E.assign(key=["|".join(sorted(x)) for x in zip(E.A, E.B)], d=E.opp - E.conc).pivot_table(index="key", columns="line", values="d")
    ok = pv["Hep G2"].notna() & pv["K-562"].notna()
    r_, p_ = stats.spearmanr(pv["Hep G2"][ok], pv["K-562"][ok])
    S["repeat_HepG2_vs_K562"] = dict(pairs=int(ok.sum()), spearman=round(float(r_), 3), p=round(float(p_), 3))
    # antagonist against a cooperating pair
    st_ = E[E.strong != ""]
    val = {(r.i, r.j): r for r in st_.itertuples()}
    get = lambda x, y: val.get((x, y)) or val.get((y, x))
    adj = {}
    for r in st_[st_.strong == "opposing"].itertuples():
        adj.setdefault(r.i, []).append(r.j)
        adj.setdefault(r.j, []).append(r.i)
    T = []
    for x, bs in adj.items():
        for u, v in itertools.combinations(sorted(bs), 2):
            c = get(u, v)
            if c and c.strong == "concordant":
                T.append(dict(antagonist=tf[x], partner_1=tf[u], partner_2=tf[v], line=line[x], score=min(get(x, u).opp, get(x, v).opp, c.conc),
                              all_curated_TFs=bool(K.curated_TF[[x, u, v]].all()), up_down_down=int(((X[x] == 1) & (X[u] == -1) & (X[v] == -1)).sum()),
                              down_up_up=int(((X[x] == -1) & (X[u] == 1) & (X[v] == 1)).sum())))
    T = pd.DataFrame(T).sort_values(["all_curated_TFs", "score"], ascending=False)
    save(T.round(3), f / "antagonist_vs_pair_triads.csv", index=False)
    S["triads"] = dict(all=len(T), curated_only=T[T.all_curated_TFs][["antagonist", "partner_1", "partner_2", "line"]].values.tolist())
    fam = []
    for name, gs in FAMILIES.items():
        have, x = K[K.TF.isin(gs)], E[E.A.isin(gs) & E.B.isin(gs)]
        fam.append(dict(family=name, members_in_network="; ".join(have.TF + " (" + have.line + ")"), pairs_testable=len(x)))
        save(x.drop(columns=["i", "j"]).round(4), f / f"family_{re.sub('[^A-Za-z0-9]+', '_', name)}.csv", index=False)
        # every member that shares controls with another, even where the target's RNA did not fall (common for CRISPR knockouts)
        ds, rows = [d for d in grp.index if st.pb[d] in gs and d not in EXCLUDE], []
        for a_, b_ in itertools.combinations(ds, 2):
            v = small_batch(a_, b_) if grp[a_] == grp[b_] and size[a_] < 5 and st.pb[a_] != st.pb[b_] else None
            if v:
                N, tl = N3[N3g != grp[a_]], [st.de(d)[0][st.target(d)] for d in (a_, b_)]
                rows.append(dict(A=st.pb[a_], B=st.pb[b_], dataset_A=a_, dataset_B=b_, line=st.meta.set_index("Dataset").CellLineName[a_], opposing=v[0], concordant=v[1],
                                 UD=v[2], DU=v[3], DD=v[4], UU=v[5], p_opposing=(1 + (N[:, 0] >= v[0]).sum()) / (1 + len(N)),
                                 p_concordant=(1 + (N[:, 1] >= v[1]).sum()) / (1 + len(N)), target_log2FC_A=tl[0], target_log2FC_B=tl[1]))
        if rows:
            x = pd.DataFrame(rows)
            save(x.round(4), f / f"family_{re.sub('[^A-Za-z0-9]+', '_', name)}_small_batches.csv", index=False)
            fam[-1]["small_batches"] = x[["A", "B", "line", "opposing", "concordant", "p_opposing", "p_concordant"]].round(3).values.tolist()
    S["families"] = fam
    # gene lists behind each link: strongest first, by the weaker of the two effects
    order = [("UD", 1, -1), ("DU", -1, 1), ("DD", -1, -1), ("UU", 1, 1)]
    def genes(r):
        if r.same_batch:
            x, y, fx, fy = same_batch(K.Dataset[r.i], K.Dataset[r.j])[6]
        elif r.mode == "small batch":
            (x, y), fx, fy = small_batch(K.Dataset[r.i], K.Dataset[r.j])[6], st.de(K.Dataset[r.i])[0], st.de(K.Dataset[r.j])[0]
        else:
            x, y, fx, fy = XF[r.i], XF[r.j], F[r.i], F[r.j]
            both = (x != 9) & (y != 9)
            x, y = np.where(both, x, 9), np.where(both, y, 9)
        weak = np.minimum(np.abs(fx), np.abs(fy))
        sets = {}
        for lev, p, q in order:
            k = np.where((x == p) & (y == q))[0]
            sets[lev] = k[np.argsort(-weak[k], kind="stable")]
        return sets, np.where(x != 9)[0], fx, fy
    word = {1: "up", -1: "down"}
    sets, backs, long, sizes, links = [], [], [], [], []
    keep = E[(E.strong != "") | (E.known != "") | (E[["opp", "conc"]].max(axis=1) >= .1)]
    for r in keep.itertuples():
        gl, bg, fx, fy = genes(r)
        main_pair = r.known != "" or (r.strong != "" and K.curated_TF[r.i] and K.curated_TF[r.j])
        if main_pair:
            tag = f"{r.A}_vs_{r.B}__{r.line.replace(' ', '_')}"
            for lev, p, q in order:
                sets.append((r.strong, r.opp, f"{tag}__{lev}", f"{word[p]} on {r.A} loss, {word[q]} on {r.B} loss", st.sym[gl[lev]].tolist(), r.known))
                long += [dict(pair=f"{r.A} vs {r.B}", cell_line=r.line, link=r.strong, level=lev, gene=st.sym[k], ensembl=st.G[k],
                              log2FC_A=round(float(fx[k]), 3), log2FC_B=round(float(fy[k]), 3)) for k in gl[lev]]
            sets.append((r.strong, r.opp, f"{tag}__OPPOSING", "UD and DU together", st.sym[np.r_[gl["UD"], gl["DU"]]].tolist(), r.known))
            backs.append((f"{tag}__background", "genes testable in both knockdowns", sorted(set(st.sym[bg]))))
            sizes.append(dict(pair=f"{r.A} vs {r.B}", cell_line=r.line, link=r.strong, opposing_score=round(r.opp, 3), **{l: len(gl[l]) for l in LEVELS},
                              opposing_total=len(gl["UD"]) + len(gl["DU"]), background=len(bg)))
        d = dict(s=int(r.i), t=int(r.j), o=round(r.opp, 3), c=round(r.conc, 3), n=[len(gl[l]) for l, *_ in order], b=int(r.same_batch), k=int(r.strong != ""),
                 g=[st.sym[gl[l]][:None if main_pair else 8].tolist() for l, *_ in order])
        if main_pair:
            d["f"] = 1
        if r.known:
            d["q"] = r.known
        links.append(d)
    gs = out / "gene_sets"
    for kind in ("opposing", "concordant"):
        x = sorted((v for v in sets if v[0] == kind), key=lambda v: -v[1])
        write_gmt(gs / f"{kind}_pairs.gmt", [v[2:5] for v in x if len(v[4]) >= 5 and (kind == "opposing" or not v[2].endswith("OPPOSING"))])
    write_gmt(gs / "known_complexes.gmt", [v[2:5] for v in sets if v[5] and len(v[4]) >= 5])
    write_gmt(gs / "pair_backgrounds.gmt", backs)
    save(pd.DataFrame(long), gs / "pair_genes_long.csv", index=False)
    sizes = pd.DataFrame(sizes).sort_values(["link", "opposing_score"], ascending=[False, False])
    save(sizes, gs / "pair_set_sizes.csv", index=False)
    S["opposing_pair_set_sizes"] = sizes[sizes.link == "opposing"].drop(columns="link").to_dict("records")
    chk = [(l["n"], [r.UD, r.DU, r.DD, r.UU]) for l, r in zip(links, keep.itertuples())]
    assert all(a == b for a, b in chk), "gene lists disagree with the link counts"
    # page data
    used = sorted({x for l in links for x in (l["s"], l["t"])})
    new = {o: i for i, o in enumerate(used)}
    for l in links:
        l["s"], l["t"] = new[l["s"]], new[l["t"]]
    data = dict(nodes=[dict(f=tf[i], l=line[i], m=K.method[i], d=K.Dataset[i], u=int(K.nU[i]), w=int(K.nD[i]), c=int(K.curated_TF[i])) for i in used], links=links,
                summary=dict(S["network"], tested=S["pairs_tested_same_line"], passed=S["pairs_FDR10"], repeat=S["opposing_in_every_line"]))
    js = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    tpl = (Path(__file__).parent / "network_template.html").read_text()
    (f / "tf_network.html").write_text(tpl.replace("/*DATA*/null", js))
    S["page"] = dict(nodes=len(used), links=len(links), strong=int((E.strong != "").sum()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--download", action="store_true", help="fetch missing input archives from Zenodo")
    ap.add_argument("--archives", choices=["core", "all"], default="all")
    ap.add_argument("--out", default=str(ROOT / "results/reproduced"))
    a = ap.parse_args()
    t0 = time.time()
    st, out, S = Store(a.archives, a.download), Path(a.out), {}
    for n in ("hs_hgnc_tfs.txt", "hs_hgnc_curated_tfs.txt"):
        fetch(n, REF, TFURL)
    S["archives"] = st.archives
    for name, step in (("K-562 and Hep G2 matrices", step_encode), ("TAL1 and E-proteins", step_tal1), ("TF network", step_network)):
        step(st, out, S)
        print(f"{name}: done at {time.time() - t0:.0f} s", flush=True)
    (out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
    print(json.dumps(S, indent=1, default=float))


if __name__ == "__main__":
    main()
