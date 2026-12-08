# Evolutionary Arms Races Across Unalignable Mammalian Host–Virus Interfaces

Sergei L. Kosakovsky Pond, Steven Weaver, Anton Nekrutenko, and Darren P. Martin

Comparative structural and evolutionary study integrating statistical sequence homology, local tree-discordance routing, reading-frame repair, and regularized biophysical selection (`WALRUS` and `S-PRIME` in [HyPhy 3](https://github.com/veg/hyphy-3)) across **80 mammalian host–virus gene families** (`5,526` orthologous coding sequences, `56,020` aligned codon columns) and **74 three-dimensional human–viral PDB complexes** (`23,943` resolved human residues, `2,111` direct $\le 4.5$\,\AA\ heavy-atom viral contacts).

## Repository Structure

- [`manuscript/`](manuscript/) — *PLOS Biology*-format manuscript ([`main.tex`](manuscript/main.tex), [`main.pdf`](manuscript/main.pdf)), Supporting Information ([`supplement.tex`](manuscript/supplement.tex), [`supplement.pdf`](manuscript/supplement.pdf)), merged [`science_combined.pdf`](manuscript/science_combined.pdf), BibTeX bibliography ([`references.bib`](manuscript/references.bib)), vector figures ([`manuscript/figures/`](manuscript/figures/)), and generated LaTeX tables ([`table1_summary.tex`](manuscript/table1_summary.tex), [`tables_supplement_generated.tex`](manuscript/tables_supplement_generated.tex)).
- [`scripts/`](scripts/) — End-to-end screening, curation, execution, synthesis, figure/table generation, and archival scripts:
  - [`screen_expanded_arms_race_pdb.py`](scripts/screen_expanded_arms_race_pdb.py) — Pre-inference UniProt (`KW-0051`, `KW-1183`, `KW-0945`) $\times$ RCSB PDB (`14,191` entries, $\le 3.5$\,\AA, heavy-atom $d_{\min} \le 4.5$\,\AA) structural screen.
  - [`curate_option_a_panel.py`](scripts/curate_option_a_panel.py) — Curates taxonomically stratified mammalian RefSeq orthologous CDS (`>= 25` species), exact heavy-atom PDB contact distances, and unbound monomer + homooligomer Shrake–Rupley `RSA` across all 80 host–virus loci.
  - [`synthesize_option_a.py`](scripts/synthesize_option_a.py) — Aggregates `WALRUS`, `S-PRIME`, 74-PDB atomic interface, viral-family mirror, simulation, and leave-one-locus-out statistics into [`results/option_a_80gene_master_synthesis.json`](results/option_a_80gene_master_synthesis.json).
  - [`generate_science_figures.py`](scripts/generate_science_figures.py) — Generates all 6 Type-42 vector PDF and 280-dpi PNG figures (`fig1`–`fig4`, `fig_s1`–`fig_s2`).
  - [`generate_science_tables.py`](scripts/generate_science_tables.py) — Generates `Table 1` and `S1`–`S4 Tables` directly from the verified JSON synthesis.
- [`data/`](data/) — Curated unaligned mammalian CDS FASTA inputs (`raw_cds/*_unaligned.fa`, `*_manifest.json`), pre-registered PDB heavy-atom structural distance maps (`ground_truth/option_a_ground_truth.json`), unbound Shrake–Rupley `RSA` maps (`ground_truth/option_a_rsa.json`), and cached RCSB mmCIF coordinate files (`ground_truth/pdb_cache/`).
- [`results/`](results/) — Executed `WALRUS` outputs (`walrus/*.walrus.json`, `.walrus.msa.fa`), `S-PRIME` JSON outputs (`prime/*.prime.json`), neutral/purifying/planted-selection indel simulation suites, MAFFT and `--no-spr` benchmarks, and master JSON synthesis (`option_a_80gene_master_synthesis.json`).
- [`figures/`](figures/) — High-resolution PNG renders of `Fig 1`–`Fig 4` and `S1`–`S2 Fig`.

## Reproducing Figures, Tables, and Manuscript PDFs

From the repository root:

```bash
python3 scripts/synthesize_option_a.py
python3 scripts/generate_science_tables.py
python3 scripts/generate_science_figures.py

cd manuscript
latexmk -pdf -interaction=nonstopmode main.tex
latexmk -pdf -interaction=nonstopmode supplement.tex
```

## Syncing Between Overleaf and GitHub

`manuscript/` has its own dual-remote repository (`origin` = [veg/unalignable-arms-race-paper](https://github.com/veg/unalignable-arms-race-paper), `overleaf` = Overleaf) while all files inside `manuscript/` are also mirrored directly in `veg/unalignable-arms-race`:

```bash
# Pull updates from Overleaf + veg/unalignable-arms-race-paper and mirror into root index
./scripts/sync_overleaf.sh

# Commit & push manuscript changes to Overleaf, veg/unalignable-arms-race-paper, and veg/unalignable-arms-race
./scripts/sync_overleaf.sh --push
```

> **Note for contributors:** Do not run `git add .` or `git add manuscript` from the repository root while `manuscript/.git` exists; use `./scripts/sync_overleaf.sh` (or stage explicit paths inside `manuscript/`) so Git tracks files rather than creating a nested submodule gitlink.
