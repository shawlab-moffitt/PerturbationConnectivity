#!/usr/bin/env python3
# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026, Moffitt Cancer Center
"""Turn results/reproduced into a folder that can be uploaded to GitHub and served by GitHub Pages.

    python scripts/build_site.py                # writes github_upload/
    python scripts/build_site.py --out .        # inside a clone of the repository: refresh it in place
"""
import argparse, html, json, shutil, zipfile
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--results", default=str(ROOT / "results/reproduced"))
ap.add_argument("--out", default=str(ROOT / "github_upload"))
a = ap.parse_args()
R, OUT = Path(a.results), Path(a.out).resolve()
DL = OUT / "downloads"

# group, source, name in downloads/, what it holds
FILES = [
    ("Gene sets for pathway analysis", "gene_sets/opposing_pairs.gmt", "UD, DU, DD, UU and combined sets for each opposing TF pair"),
    ("Gene sets for pathway analysis", "gene_sets/concordant_pairs.gmt", "The same levels for TF pairs that act in the same direction"),
    ("Gene sets for pathway analysis", "gene_sets/known_complexes.gmt", "Sets for textbook antagonists and partners, such as RB1 and E2F1"),
    ("Gene sets for pathway analysis", "gene_sets/tal1_eprotein_levels.gmt", "Strict TAL1 and E-protein sets that agree with and without control correction"),
    ("Gene sets for pathway analysis", "gene_sets/pair_backgrounds.gmt", "Background genes for each pair. Use these instead of the whole genome."),
    ("Gene sets for pathway analysis", "gene_sets/tal1_eprotein_background.gmt", "Background genes for the TAL1 and E-protein sets"),
    ("Gene sets for pathway analysis", "gene_sets/pair_genes_long.csv", "One row per gene, pair and level, with both fold changes"),
    ("Gene sets for pathway analysis", "gene_sets/pair_set_sizes.csv", "Size of every set"),
    ("TF network", "TF_network/nodes.csv", "Every knockdown or knockout in the network"),
    ("TF network", "TF_network/same_line_edges.csv", "Scores, counts and p-values for every pair tested in the same cell line"),
    ("TF network", "TF_network/known_complexes.csv", "Benchmark: every testable textbook pair"),
    ("TF network", "TF_network/edge_evidence.csv", "ChIP-seq coverage and protein-interaction support for every pair that has any"),
    ("TF network", "TF_network/pairs_in_several_lines.csv", "Pairs tested in two or more cell lines"),
    ("TF network", "TF_network/antagonist_vs_pair_triads.csv", "One regulator opposing two that act together"),
    ("TF network", "TF_network/family_NF_kB_small_batches.csv", "NF-kB members compared within the same study"),
    ("Distance matrices", "TF_network/UD_directional_distance_row_up_column_down.csv", "UD distance: up on loss of the row, down on loss of the column. Transpose it for DU."),
    ("Distance matrices", "TF_network/opposing_UD_plus_DU_distance.csv", "Opposing distance (UD and DU together)"),
    ("Distance matrices", "TF_network/concordant_DD_plus_UU_distance.csv", "Same-direction distance (DD and UU together)"),
    ("Distance matrices", "TF_network/UD_shared_gene_count_row_up_column_down.csv", "Number of UD genes for each pair"),
    ("TAL1 and E-proteins in Jurkat", "TAL1_Eprotein_Jurkat/tal1_eprotein_genes.csv", "Level of each gene, with fold changes and the TAL1 add-back result"),
    ("TAL1 and E-proteins in Jurkat", "TAL1_Eprotein_Jurkat/tal1_gene_antagonism_scores.csv", "Antagonism score for each E-protein-activated gene"),
    ("TAL1 and E-proteins in Jurkat", "TAL1_Eprotein_Jurkat/jurkat_antagonism_scores.csv", "Antagonism score for each pair of knockdowns"),
    ("K-562 and Hep G2 pilot", "encode_pilot/pilot_edges.csv", "Candidate links in the first pilot"),
    ("K-562 and Hep G2 pilot", "encode_pilot/pilot_datasets_used.csv", "Datasets used in the pilot"),
]
IMAGES = ["TAL1_Eprotein_Jurkat/tal1_eprotein_levels.png", "TAL1_Eprotein_Jurkat/tal1_ud_clustering.png"]
ZIPS = [("Distance matrices", "distance_matrices_K562_HepG2.zip", "distance_matrices_corrected",
         "48 CSV files: DD, UU, DU and UD for K-562 and Hep G2, as distance, shared genes and excess over chance"),
        ("Distance matrices", "distance_matrices_Jurkat_TAL1.zip", "TAL1_Eprotein_Jurkat", "6 CSV files: DD, UU, DU, UD, opposing and same-direction distances for eight Jurkat knockdowns")]


def size(p):
    n = p.stat().st_size
    return f"{n / 1e6:.1f} MB" if n >= 1e6 else f"{max(n / 1e3, .1):.0f} KB" if n >= 1e3 else f"{n} bytes"


def two(x):
    return f"{x:.2f}".replace("-0.00", "0.00")


def table(df, num=()):
    e = html.escape
    head = "".join(f'<th{" class=n" if c in num else ""}>{e(str(c))}</th>' for c in df.columns)
    body = "".join("<tr>" + "".join(f'<td{" class=n" if c in num else ""}>{e(str(v))}</td>' for c, v in zip(df.columns, r)) + "</tr>" for r in df.values)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


S = json.loads((R / "summary.json").read_text())
DL.mkdir(parents=True, exist_ok=True)
(OUT / "images").mkdir(exist_ok=True)
rows = []
for group, src, what in FILES:
    p = DL / Path(src).name
    shutil.copyfile(R / src, p)
    rows.append((group, p, what))
for group, name, folder, what in ZIPS:
    p = DL / name
    with zipfile.ZipFile(p, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted((R / folder).glob("*distance*.csv" if "TAL1" in folder else "*.csv")):
            z.writestr(zipfile.ZipInfo(f.name, (2026, 1, 1, 0, 0, 0)), f.read_bytes(), zipfile.ZIP_DEFLATED)
    rows.append((group, p, what))
shutil.copyfile(R / "summary.json", DL / "summary.json")
rows.append(("TF network", DL / "summary.json", "Headline numbers from every step"))
for i in IMAGES:
    shutil.copyfile(R / i, OUT / "images" / Path(i).name)
net = (R / "TF_network/tf_network.html").read_text()
back = '<main>\n<p class="back"><a href="index.html" style="color:inherit">All results and downloads</a></p>'
ev = R / "TF_network/edge_evidence.json"
evidence = "<script>const EVIDENCE=" + ev.read_text().replace("</", "<\\/") + ";</script>" if ev.exists() else ""
embed = evidence + "<script>if(self!==top)document.documentElement.classList.add('in')</script><style>.in h1,.in #sub,.in .back{display:none}.in main{padding-top:6px}</style></head>"
(OUT / "network.html").write_text(net.replace("<main>", back, 1).replace("</head>", embed, 1))

order = list(dict.fromkeys(g for g, *_ in FILES))
dl = "".join(f"<h3>{html.escape(g)}</h3><ul class=files>" + "".join(
    f'<li><a href="downloads/{p.name}" download>{p.name}</a> <span class=mut>{size(p)}</span><br>{html.escape(w)}</li>' for g2, p, w in rows if g2 == g) + "</ul>" for g in order)

# gene sets for the browser on the page (a script file, so that it also works when the page is opened from disk)
sets = []
for coll, f in (("TAL1 and E-proteins, strict", "tal1_eprotein_levels"), ("Known complexes", "known_complexes"), ("Opposing pairs", "opposing_pairs"),
                ("Same-direction pairs", "concordant_pairs")):
    for line in (R / f"gene_sets/{f}.gmt").read_text().splitlines():
        n, d, *g = line.split("\t")
        sets.append([coll, n, d, " ".join(g)])
known = pd.read_csv(R / "TF_network/known_complexes.csv")
(OUT / "site_data.js").write_text("const SETS=" + json.dumps(sets, separators=(",", ":")) + ";\nconst KNOWN=" + json.dumps(
    known[["known", "A", "B", "line", "opp", "conc"]].values.tolist(), separators=(",", ":")) + ";\n")

lv, mean = S["tal1_levels_vs_addback"], {"UD": "E-protein dimer activates, TAL1 blocks", "DD": "TAL1 and E-protein activate together",
                                         "UU": "TAL1 and E-protein repress together", "DU": "E-protein dimer represses, TAL1 opposes"}
tal = table(pd.DataFrame([[k, mean[k], lv[k]["genes"], f'{lv[k]["as_predicted"]} of {lv[k]["measured"]}'] for k in ("UD", "DD", "UU", "DU")],
                         columns=["Level", "Expected meaning", "Genes", "Moved as predicted"]), ("Genes", "Moved as predicted"))
g = pd.read_csv(R / "TAL1_Eprotein_Jurkat/tal1_gene_antagonism_scores.csv").head(12)
gen = table(pd.DataFrame({"Gene": g.gene, "Score": g.antagonism_z.round(1), "TAL1 loss": g.TAL1_log2FC.round(1), "TCF3 loss": g.TCF3_log2FC.round(1)}), ("Score", "TAL1 loss", "TCF3 loss"))
nf = pd.read_csv(R / "TF_network/family_NF_kB_small_batches.csv")
nfk = table(pd.DataFrame({"Pair": nf.A + " and " + nf.B, "Cell line": nf.line, "Opposing": nf.opposing.map(two), "Same": nf.concordant.map(two),
                          "p, opposing": nf.p_opposing.map(two)}), ("Opposing", "Same", "p, opposing"))
K, N, T, B = S["known_complexes"], S["network"], S["top_antagonist_pair"], S["opposing_in_every_line"]
n_opp = sum(1 for s in S["pairs_FDR10"] if s[3] == "opposing")
ctl = S["shared_control_excess"].values()
val = dict(TFS=N["curated_TFs"], OTHER=N["genes"] - N["curated_TFs"], LINES=N["cell_lines"], NODES=f'{N["nodes"]:,}', TESTED=f'{S["pairs_tested_same_line"]:,}',
           PASSED=len(S["pairs_FDR10"]), PASSOPP=n_opp, AUC=f'{K["auc"]:.2f}', NANT=K["antagonists"], NPAR=K["partners"], ANTOK=K["antagonists_leaning_opposing"],
           PAROK=K["partners_leaning_same"], ARCH=len(S["archives"]), SCORE=f"{T[2]:.1f}", LO=f"{T[3]:.1f}", HI=f"{T[4]:.1f}", HIGH=f'{100 * S["fall_on_addback"]["score>2"]:.0f}',
           LOW=f'{100 * S["fall_on_addback"]["score<-2"]:.0f}', TOP2=f'{100 * S["TCF3_TCF12_are_TAL1_top_two"]["batch_corrected"]:.0f}', REP=B["observed"], REPN=B["pairs_tested"],
           REPC=round(B["chance"]), RAWLO=f'{min(v["uncorrected"] for v in ctl):.1f}', RAWHI=f'{max(v["uncorrected"] for v in ctl):.1f}', NSETS=f"{len({s[1] for s in sets}):,}",
           TAL1TABLE=tal, GENETABLE=gen, NFKBTABLE=nfk, DOWNLOADS=dl)
# methods page: stages, worked examples and comparison sets, all from summary.json
F, X, A = S["funnel"], S["pair_example"], S["antagonism_example"]
stages = [("Datasets in GPSAdb", F["all_datasets"]), ("Knockouts and knockdowns", F["loss_of_function"]), ("Target is a listed regulator", F["regulators"]),
          ("Target's own RNA fell", F["target_fell"]), ("In the network, one per regulator and cell line", F["nodes"])]
val["FUNNEL"] = "".join(f'<div><span>{t}</span><b><i style="width:calc((100% - 60px) * {n / stages[0][1]:.3f})"></i>{n:,}</b></div>' for t, n in stages)
d, z = S["pairs_by_design"], S["null_sizes"]
val["NULLS"] = "".join(f"<tr><td>{t}</td><td class=n>{d.get(k, 0):,}</td><td>{w}</td><td class=n>{z[k]:,}</td></tr>" for k, t, w in (
    ("no shared controls", "No shared controls", "Pairs from different cell lines"), ("corrected batch", "Corrected batch", "Random pairs from any corrected batch, for any genes"),
    ("small batch", "Small study, uncorrected", "Pairs from other small studies, for any genes")))
au, ad, bu, bd, n = X["A_up"], X["A_down"], X["B_up"], X["B_down"], X["genes"]
o, sm = X["UD"] + X["DU"], X["DD"] + X["UU"]
oe, se, om, ss = (au * bd + ad * bu) / n, (au * bu + ad * bd) / n, min(au, bd) + min(ad, bu), min(au, bu) + min(ad, bd)
assert abs((o - oe) / (om - oe) - X["opposing"]) < 1e-3 and abs((sm - se) / (ss - se) - X["same"]) < 1e-3, "worked example does not add up"
val.update(EXN=f"{n:,}", EXAU=au, EXAD=ad, EXBU=bu, EXBD=bd, EXUD=X["UD"], EXDU=X["DU"], EXDD=X["DD"], EXUU=X["UU"], EXO=o, EXS=sm, EXOE=f"{oe:.1f}", EXSE=f"{se:.1f}",
           EXOM=om, EXSM=ss, EXOS=two(X["opposing"]), EXSS=two(X["same"]), EXP=two(X["p_opposing"]), AN=f'{A["genes"]:,}', AUD=A["UD"], ADD=A["DD"],
           AU0=A["up_elsewhere"], AD0=A["down_elsewhere"], APU=round(100 * A["UD"] / (A["UD"] + A["DD"])), AP0=round(100 * A["up_elsewhere"] / (A["up_elsewhere"] + A["down_elsewhere"])),
           ASC=f'{A["score"]:.1f}', ALO=f'{A["low"]:.1f}', AHI=f'{A["high"]:.1f}', REGS=N["genes"], UDN=S["tal1_levels_vs_addback"]["UD"]["genes"], LEFTOUT=S["pairs_tested_same_line"] - sum(d.values()), PILOTN=S["encode_datasets"], PILOTG=S["encode_genes"], NCORR=F["nodes_corrected"], GENES=f'{F["protein_coding_genes"]:,}',
           SELF=round(100 * S["same_gene_top5pct"]["corrected"][1]), SOFT="Python with " + ", ".join((HERE / "requirements.txt").read_text().replace("==", " ").split("\n")[:-1]))
for template, name in (("site_template.html", "index.html"), ("methods_template.html", "methods.html"), ("related_template.html", "related.html")):
    page = (HERE / template).read_text()
    for k, v in val.items():
        page = page.replace("{{" + k + "}}", str(v))
    assert "{{" not in page, "unfilled value in " + name
    (OUT / name).write_text(page)

(OUT / "scripts").mkdir(exist_ok=True)
for f in ("perturbation_connectivity.py", "build_site.py", "fetch_interactions.py", "fetch_chipseq.py", "fetch_motifs.py", "evidence_layer.py", "network_template.html", "site_template.html", "methods_template.html", "related_template.html", "requirements.txt"):
    if (OUT / "scripts" / f).resolve() != (HERE / f).resolve():
        shutil.copyfile(HERE / f, OUT / "scripts" / f)
if OUT != ROOT:
    shutil.copyfile(ROOT / "README.md", OUT / "README.md")
(OUT / ".nojekyll").write_text("")
(OUT / ".gitignore").write_text("data/\nresults/\ngithub_upload/\n__pycache__/\n.DS_Store\n")
(OUT / "NOTICE.md").write_text("""# Data sources

The files in `downloads/` and the figures are derived from GPSAdb 3.0 (release 2026.10.22), licensed under CC BY 4.0.
Counts were re-analysed: differential expression, control correction, pair scores and gene sets are new.

- Data: https://doi.org/10.5281/zenodo.23585244
- GPSAdb 2.0: Guo S, et al. Nucleic Acids Research 2026. https://doi.org/10.1093/nar/gkaf1077
- GPSAdb: Guo S, et al. Nucleic Acids Research 2022. https://doi.org/10.1093/nar/gkac1066

Transcription factor lists come from https://github.com/aertslab/pySCENIC and are downloaded by the script, not copied here.

The BSD 3-Clause licence in `LICENSE` covers the code. The derived data keep the CC BY 4.0 terms of GPSAdb.
""")
(OUT / "LICENSE").write_text("""BSD 3-Clause License

Copyright (c) 2026, Moffitt Cancer Center

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
""")
fs = [p for p in OUT.rglob("*") if p.is_file()] if OUT != ROOT else []
if fs:
    print(f"{OUT}: {len(fs)} files, {sum(p.stat().st_size for p in fs) / 1e6:.0f} MB, largest {max(p.stat().st_size for p in fs) / 1e6:.1f} MB")
