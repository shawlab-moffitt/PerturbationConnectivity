# Perturbation connectivity

Which regulators oppose each other? This project compares gene knockdowns and knockouts from GPSAdb and sorts shared genes into four levels: DD, UU, DU and UD.

Open `index.html` for the results, gene sets and downloads. Two scripts rebuild everything from raw read counts.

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

## Method

1. **Differential expression:** moderated t-test on log counts, 5% FDR and at least 1.5-fold, protein-coding genes.
2. **Control correction:** the control samples as a group differ from every knockdown in a batch, which makes unrelated knockdowns look alike. In batches of five or more, each knockdown is compared with the median of the others. Smaller batches can't be corrected this way, so their pairs are ranked against ordinary pairs from other small studies.
3. **Levels:** DD, UU, DU and UD are counted for each pair. The target genes themselves are left out.
4. **Chance level:** a null that keeps each list size and each gene's response frequency.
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
