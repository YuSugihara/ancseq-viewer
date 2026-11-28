# ancseq-viewer

**Live Viewer:** https://yusugihara.github.io/ancseq-viewer/

A 100% client-side, static GitHub Pages web application for interactively visualizing and analyzing ancestral sequence reconstruction outputs from **[ancseq](https://github.com/YuSugihara/ancseq)**.

[![ancseq-viewer interactive demo](assets/demo.gif)](https://yusugihara.github.io/ancseq-viewer/)

## Features

- **Zero Server Uploads (100% Local Processing):** Drag and drop an `ancseq` output directory, a Google Colab `ancseq_results.zip`, or individual result files. All parsing and calculations run in your browser using JavaScript and [`fflate`](https://github.com/101arrowz/fflate).
- **Interactive Phylogenetic Tree:** Phylogram / cladogram layouts, ladderization (`Up` / `Down` / `Original`), automatic mapping of `00_tree/*.treefile` bootstrap/SH-aLRT support values onto `30_result/ancestral_state_result.treefile` internal nodes, and node coloring by mean posterior probability (PP).
- **Site-wise Posterior Probabilities & Dynamic Thresholds:** Adjust `--min-prob` and `--min-gap-prob` sliders live without re-running `ancseq`, inspect per-site probability distributions across all candidate states, and filter/export ambiguous sites.
- **On-the-fly Codon & Amino Acid Views (DNA Mode):** Automatically computes codon probabilities (`P(xyz) = p1[x] * p2[y] * p3[z]`) and translated amino acid probabilities directly from DNA-mode outputs, matching `ancseq`.
- **Branch & Node Comparison:** Compare any ancestral node against another internal node or extant tip sequence to list substitutions, synonymous vs. nonsynonymous codon changes, and insertions/deletions.
- **ML & AltAll Sequence Design:** Dynamically generate maximum-likelihood (ML) and AltAll (alternative states above a tunable 2nd-state threshold) sequences and copy or download FASTA files.
- **Canvas MSA Viewer:** Scrollable multiple sequence alignment ordered by the phylogenetic tree (with side-by-side aligned Tree + MSA view and pinned selected node reference).
- **3D Structure Mapping (`3Dmol.js`):** Drop any `.pdb`/`.cif` structure (or load the bundled AVR-Mgk1 AlphaFold2 structure from [YuSugihara/Sugihara_et_al_2022](https://github.com/YuSugihara/Sugihara_et_al_2022)) to project posterior probabilities, branch mutations, or AltAll swaps directly onto 3D coordinates.
- **Reference Residue Numbering:** Align positions across tables, plots, and 3D views to any chosen extant sequence.
- **Publication & Offline Exports:** Export SVG/PNG figures, TSV tables, FASTA sequences, or a **single self-contained offline HTML file** with the current dataset embedded.

## Supported Input Files

Drop any of the following:
- Full `ancseq` output folder (`OUT_DIR/`)
- Google Colab archive (`ancseq_results.zip`)
- Individual files (`30_result/ancestral_state_result.treefile` + `ancestral_state_result.tsv.gz` / `.codon_prob.tsv.gz` / `.sort.tsv`; optionally `00_tree/*.fasta`, `00_tree/*.treefile`, `00_tree/*.log`, and `run_info.txt`)

## Deploying on GitHub Pages

1. Push this repository to GitHub (e.g. `YuSugihara/ancseq-viewer`).
2. In **Settings → Pages**, select **Deploy from a branch** (`main` / `(root)`).
3. `.nojekyll` is included so all `js/`, `css/`, `vendor/`, and `data/` assets are served directly with no build step required.

## Citation

If you use `ancseq` or `ancseq-viewer`, please cite:

> Sugihara Y, Kourelis J, Contreras MP, Pai H, Harant A, Selvaraj M, Toghani A, Martínez-Anaya C\*, Kamoun S\* (2025) Helper NLR immune protein NRC3 evolved to evade inhibition by a cyst nematode virulence effector. *PLOS Genetics*, 21(4): e1011653. https://doi.org/10.1371/journal.pgen.1011653
