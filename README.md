# Perturbation connectivity

Which regulators oppose each other? This project compares gene knockdowns and knockouts from GPSAdb and sorts shared genes into four levels: DD, UU, DU and UD.

Open `index.html` for the results, gene sets and downloads. Two scripts rebuild everything from raw read counts. `methods.html` explains the analysis step by step, and `related.html` compares it with published studies.

## Run it

```bash
pip install -r scripts/requirements.txt
python scripts/perturbation_connectivity.py --download
python scripts/build_site.py
```

The first script fetches any missing input archives (about 2.4 GB in all) from Zenodo and writes `results/reproduced/`. Leave out `--download` if they are already in `data/gpsadb/`. The full run takes about 7 minutes and 2 GB of memory. The second script turns the results into the website. In a clone of the repository, use `--out .` to refresh it in place.

The script uses every `GPSAdb-2026.10.22-counts-*.zip` file in `data/gpsadb/`, so adding archives widens the TF network. `summary.json` records which ones were used. To repeat the first analysis with its five archives only, add `--archives core`.

## Gene lists for pathway analysis

These are in `downloads/` in the repository, and in `gene_sets/` inside the results folder.

| File | Use |
|---|---|
| `opposing_pairs.gmt` | UD, DU, DD, UU and combined OPPOSING sets for each opposing TF pair |
| `concordant_pairs.gmt` | The same levels for TF pairs that act in the same direction |
| `known_complexes.gmt` | Sets for textbook antagonists and partners, such as RB1 and E2F1 |
| `tal1_eprotein_levels.gmt` | Stricter TAL1 and E-protein sets that agree with and without control correction |
| `pair_backgrounds.gmt`, `tal1_eprotein_background.gmt` | Background genes for each pair. Use these, not the whole genome. |
| `pair_genes_long.csv` | One row per gene, pair and level, with both fold changes |
| `pair_set_sizes.csv` | Set sizes. Sets under 5 genes are left out of the GMT files. |

## Inputs

| Input | Source |
|---|---|
| `data/gpsadb/` | GPSAdb 2026.10.22, https://doi.org/10.5281/zenodo.23585244, CC BY 4.0. Checksums are verified on every run. |
| `data/reference/hs_hgnc_tfs.txt`, `hs_hgnc_curated_tfs.txt` | TF lists from the aertslab/pySCENIC repository. Local copies are used when present. |
| `data/interactions/` | Protein interactions and complexes, fetched by `scripts/fetch_interactions.py`. Not needed for the results above. |
| `data/chipseq/` | ChIP-Atlas gene-level binding, fetched by `scripts/fetch_chipseq.py`. Not needed for the results above. |
| `data/motifs/` | JASPAR binding profiles and pairwise motif similarity, fetched by `scripts/fetch_motifs.py`. Not needed for the results above. |

### Protein interactions

`python scripts/fetch_interactions.py` downloads BioGRID, IntAct, UniProt, STRING,
CORUM, Lit-BM and HuRI, and writes two tables to `data/interactions/`:

- `human_pairs.csv` — one row per gene pair, one column per source, with experiment
  counts where the source gives them and the names of any complex holding both.

Only experimentally measured physical interactions are kept. BioGRID is filtered to
`Experimental System Type = physical`, which drops its genetic interactions. IntAct is
filtered to the physical PSI-MI evidence classes — direct interaction (MI:0407),
physical association (MI:0915) and association (MI:0914) — and rows whose detection
method is prediction, interolog mapping or inference by author or curator are dropped.
Colocalization and genetic interactions are not interactions and are left out. STRING
contributes its experimental channel alone, from the detailed physical-subnetwork file;
the combined score is never used, because it folds in text-mining and curated-database
transfer. The column is named `string_experimental` to say so, and the parser raises if
the file turns out to carry no per-channel scores. Lit-BM and HuRI would also qualify as
experimental binary evidence, but interactome-atlas.org serves a certificate for another
host, so their columns stay empty unless the run is given `--allow-bad-cert`.
Complex Portal and CORUM are manually curated from experiments but record co-complex
membership rather than a measured binary contact, so they stay in their own columns and
the site counts them separately.
- `human_self.csv` — genes that bind themselves, and the UniProt subunit text, which
  is where homodimers are stated.

`sources.json` records each file's size, SHA-256 and the day it was fetched. A source
that fails to download is recorded there and the rest still run. Each site sets its own
licence; check them before redistributing anything derived from these files.

### ChIP-seq binding

Expression alone cannot say whether a pair opposes because both regulators sit on the
same genes or because one holds the other away from them. Binding can. ChIP-Atlas
publishes, for each antigen, the genes bound within a set distance of the TSS, one
column per experiment, so this needs no peak files.

```
python scripts/fetch_chipseq.py --tfs TAL1,TCF3,TCF12,GATA3,LMO1,RUNX1,MYB,ARID5B
python scripts/fetch_chipseq.py                 # every regulator in the network
```

The regulators and cell lines come from `results/reproduced/TF_network/nodes.csv`, so
the selection follows the run rather than a list kept by hand. Outputs in `data/chipseq/`:

- `chip_binding.csv.gz` — one row per gene, regulator, experiment and cell type, with
  the binding score and the matching network cell line where there is one.
- `chip_coverage.csv` — experiments per regulator and cell line, which is what decides
  whether a given pair can be asked about at all.

Coverage is the limit, not the download size. Of 1,254 regulator-by-cell-line nodes,
212 have ChIP-seq for that regulator in that same cell line, and only 892 of 7,860 pair
results have both partners covered; 363 of the 443 cell lines have none. K-562, Hep G2,
MCF7, HeLa, Jurkat, T-47D and GM12878 carry nearly all of it. Those counts come from the
GTRD catalogue; ChIP-Atlas is larger and more recent, so `chip_coverage.csv` supersedes
them once it has been built.

`--distance` sets the TSS window in kb (1, 5 or 10; default 5). `--peaks` fetches the
peak BED for named experiments when the gene-level call is not enough. Parsing always
uses every table in `data/chipseq/target/`, whatever `--tfs` limited the downloading to.

### Outside support on the network

`python scripts/evidence_layer.py` joins every scored pair to ChIP-seq coverage and
to protein-interaction evidence, writing `results/reproduced/TF_network/edge_evidence.csv`
and a compact `edge_evidence.json` that `build_site.py` bakes into `network.html`.
Visitors therefore need neither database: the published page carries the answer, about
44 KB gzipped. If the file is absent the build simply omits the layer and the page
works as before, so the pipeline stays runnable without the 1.7 GB of downloads.

ChIP-seq support is recorded at two scopes, because they are different claims:
both partners assayed in the pair's own cell line, which is the one worth acting on,
and both assayed in some human cell type, which only says the reagents exist. Protein
evidence is split three ways: experiments that tested a binary interaction, membership
of a curated complex, and STRING's physical score, which includes predictions and is
never counted as an experiment. The network offers each as a filter and draws a halo
on links that have binding in the same line or a real interaction.

### Motif similarity

`python scripts/fetch_motifs.py` downloads the JASPAR 2026 CORE vertebrate profiles
(336 KB) and scores every pair of regulators, writing `data/motifs/motif_similarity.csv`.
Two factors that recognise the same sequence can compete for the same sites; two that
oppose each other without a shared motif must be doing it some other way, through
sequestration or a shared cofactor. Binding data cannot separate those, and neither can
expression. This can.

The score is the mean per-column Pearson correlation between the two position frequency
matrices, over the best gapless alignment — every offset with at least four overlapping
columns, on both strands — divided by the length of the longer matrix, so a short match
inside a long motif cannot reach 1.

The 0.55 cut-off was set against pairs whose answer is known, not chosen for roundness.
Above it: TCF3/TCF12 1.00, NFKB1/NFKB2 0.84, E2F1/E2F2 0.84, MAX/MYC 0.78, MLX/MLXIP
0.60, NFKB1/RELA 0.59, RELA/RELB 0.57. Below it: GATA3/TCF3 0.36, TAL1/GATA3 0.34,
TP53/TCF3 0.21, RELA/GATA3 0.13. That is the 96th percentile of the 36,856 pairs scored.

Two limits. JASPAR covers sequence-specific TFs, so 272 of our 475 regulators have a
profile and the rest show a dash rather than a no — BCLAF1, SSRP1 and the other
machinery that tops the Hep G2 and K-562 rows have none. And the correlation has a
blind spot: a factor whose profile is a composite of two half-sites scores low against
either partner alone, so TAL1/TCF3 reaches only 0.44 and GATA1/TAL1 only 0.29 despite
both being real E-box partnerships, because TAL1's profiles carry a GATA half-site.
JASPAR's own dimer profiles catch these — 24 pairs here, TAL1::TCF3 among them — and
that rule overrides the correlation rather than adding to it.

Of 7,860 pairs, 4,997 have some support: 892 bound in their own cell line, 4,468 bound
somewhere, 1,467 with interaction experiments, 44 sharing a curated complex, and 232
resting on STRING alone. Those counts come from the GTRD catalogue and will change once
`fetch_chipseq.py` has run, since `evidence_layer.py` prefers `chip_coverage.csv`.

**A correction.** Until 2026-12-29 `parse_string` selected the symbol alias with a
substring test, `"Ensembl_HGNC" in source`, and kept the first match. The alias file
carries 21 sources beginning that way, among them `entrez_id`, `omim_id`, `ccds_id`
and `enzyme_id`, so every STRING protein was keyed to a number or an enzyme name and
`string_physical` was 0 for every real gene pair. Any analysis run against the earlier
`human_pairs.csv` used BioGRID, IntAct, UniProt and Complex Portal only, whatever its
source counts reported. The parser now matches `Ensembl_HGNC_symbol` exactly, with
ranked fallbacks, and raises if the resulting symbols still look like identifiers.

## Method

1. **Differential expression:** moderated t-test on log counts, 5% FDR and at least 1.5-fold, protein-coding genes.
2. **Control correction:** the control samples as a group differ from every knockdown in a batch, which makes unrelated knockdowns look alike. In batches of five or more, each knockdown is compared with the median of the others. Smaller batches can't be corrected this way, so their pairs are ranked against ordinary pairs from other small studies.
3. **Levels:** DD, UU, DU and UD are counted for each pair. The target genes themselves are left out.
4. **Chance level:** expected overlap from list sizes. For pairs with no shared controls, it also keeps each gene's response frequency.
5. **Steps:** K-562 and Hep G2 matrices, then TAL1 and E-proteins in Jurkat, then the TF network.

## Reproducibility

The script is the reference version of the results. The TAL1 and network outputs match the exploratory run exactly. In the K-562 and Hep G2 matrices, up to 3% of cells differ from the exploratory run, by at most 6 shared genes.

## Datasets excluded by hand

- `D21948`: labelled TAL1 knockdown, but TAL1 RNA is not reduced.
- `D25064`: labelled TAL1 knockdown, but the treated arm restores TAL1. Used only as an independent check.

## Checks

- `known_complexes.csv` scores every testable textbook antagonist and partner pair. The list is `KNOWN` in the script.
- `pairs_in_several_lines.csv` shows pairs tested in two or more cell lines.
- `summary.json` holds the headline numbers for every step.

## Limits

- The network's links are candidates. Very few pairs pass 10% FDR, and most pairs do not repeat across cell lines more than chance predicts.
- "No shared controls" means that two datasets use different control samples. They can still come from one study.
- The display cut-offs for pairs from one batch were set with TAL1 in view, so finding TAL1 there is not an independent discovery.
- K-562 CRISPRi pairs from one batch are left out of the network because of hidden block effects.

## Licence

Code is BSD 3-Clause, copyright 2026 Moffitt Cancer Center. Data derived from GPSAdb keep its CC BY 4.0 terms. See `NOTICE.md` in the repository.
