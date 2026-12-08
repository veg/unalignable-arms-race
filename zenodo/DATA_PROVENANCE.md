# Data Provenance, Primary Accessions, and Derived File Ledger

Every empirical sequence, three-dimensional structural coordinate file, and simulation benchmark in this study derives from publicly archived repositories via deterministic scripts included in `scripts/`. Zero biological specimens or clinical samples were handled.

---

## 1. Pre-Inference Human Swiss-Prot $\times$ RCSB Protein Data Bank Structural Screen

1. **UniProtKB / Swiss-Prot Human Reference Proteome (`Homo sapiens`, NCBI TaxID `9606`, reviewed `true`):**
   - Queried programmatically (`80 <= L <= 1,400` aa, excluding somatic adaptive-immunity antigen-presentation and receptor chains `HLA-*`, `IGH/K/L*`, `TR*`, `B2M`, `CD3*`, `CD8*`, `TAP*`, `FCGR*`) in `scripts/screen_expanded_arms_race_pdb.py`.
   - Returned **596** reviewed human Swiss-Prot proteins carrying `KW-0051` (*Antiviral defense*), `KW-1183` (*Host cell receptor for virus entry*), or `KW-0945` (*Host–virus interaction*), cross-referenced to **14,191** unique RCSB PDB structures.
2. **Pre-Inference RCSB PDB Heavy-Atom Verification (`data/ground_truth/option_a_pdb_screen.json`):**
   - Verified experimental X-ray, cryo-EM, and NMR structures (`<= 3.5 Å`) containing a non-chimeric human polypeptide chain (`>= 30` aligned residues at `>= 75%` identity, free of T4L/BRIL/cytochrome fusions) forming `>= 5` direct heavy-atom contacts (`d_min <= 4.5 Å`) to an authentic mammalian/vertebrate viral polypeptide (excluding bacteriophages, insect baculoviruses, plant/fish viruses, and synthetic host–viral chimeras) or foreign viral dsRNA/dsDNA duplex in dedicated `KW-0051` PAMP sensors (excluding endogenous human microRNAs and 2'-5'A).
   - Combined with `6` pre-specified disordered loop/protease-tripwire antiviral effectors (*TRIM5*, *MX1*, *NLRP1*, *MAVS*, *EIF2AK2*, *BST2*), requiring `>= 25` mammalian orthologous coding sequences in NCBI RefSeq admitted **80 mammalian host–virus gene families** (excluding only primate-restricted *APOBEC3B*, $n = 21 < 25$; `data/ground_truth/option_a_cohort_manifest.json`):
     - **Antiviral Effectors & Innate Sensors (`24` genes):** `18` PDB complexes (`10` bound to viral protein antagonists + `8` bound to viral dsRNA/dsDNA) + `6` disordered loop/tripwire effectors.
     - **Viral Entry Receptors (`24` genes):** `24` solved virion envelope-glycoprotein or capsid attachment complexes.
     - **Hijacked Intracellular Hubs (`32` genes):** `32` solved viral replication, nuclear-transport, transcription/translation, or host-shutoff complexes (`KW-0945` excluding `KW-0051`, viral entry receptors, and secreted extracellular cytokine decoys).

---

## 2. Unaligned Mammalian Coding DNA Sequences (`data/raw_cds/`)

- **Files:** `data/raw_cds/{GENE}_unaligned.fa` (`5,526` raw unaligned homologous mammalian coding DNA sequences across 80 genes; median `72` mammals per gene) and `data/raw_cds/{GENE}_manifest.json` (per-taxon provenance, species binomial, mammalian order, RefSeq/assembly accession, nucleotide length, and canonical human Swiss-Prot identity verification).
- **Verbatim Frame-Disrupted Mammalian Pseudogenes Retained (`5` total, all in disposable antiviral effectors):**
  1. *TRIM5*: `Felis_catus` (feline retroviral restriction loss via premature truncation/frameshift)
  2. *MX1*: `Delphinus_delphis`, `Globicephala_melas`, `Orcinus_orca`, `Pseudorca_crassidens` (odontocete cetacean *MX1* erosion)

---

## 3. Experimental 3D Co-Structures (`74` Loci / `76` Primary PDBs), Atomic Distances, and Unbound RSA

- **Complete Accession Ledger:** Every gene's UniProt accession, primary PDB accession(s), bound viral family and partner chain, species count, codon count, and resolved contact count are tabulated in `S1 Table` (`manuscript/tables_supplement_generated.tex`) and stored in `data/ground_truth/option_a_ground_truth.json` (`23,943` resolved human residues, `2,111` direct $\le 4.5$\,\AA\ heavy-atom viral contacts).
- **Unbound Monomer and Homooligomer Shrake–Rupley RSA (`data/ground_truth/option_a_rsa.json`):** Computed via a 92-point golden-spiral Shrake–Rupley sphere (`1.40 Å` water probe) normalized by Gly-X-Gly maximum ASA across both isolated human monomer chains and full multi-chain human biological homooligomers, partitioning $> 8.0$\,\AA\ residues into solvent-accessible non-contact surfaces ($\mathrm{RSA} \ge 20\%$) and buried structural cores ($\mathrm{RSA} < 20\%$).

---

## 4. Neutral, Grantham-Purifying, and Planted-Selection Indel Simulation Suites (`75` Alignments)

1. **25 Neutral ($\omega = 1.0$) Indel-Rich Simulations (`results/neutral_indel_sims/`):** Strictly neutral MG94 ($\omega = 1.0, \kappa = 2.4$) with three surface-loop whole-codon indel hotspots along empirical mammalian trees (`6,249` WALRUS columns, `6,253` MAFFT columns).
2. **25 Grantham-Purifying ($\omega \le 0.49$) Indel Simulations (`results/purifying_indel_sims/`):** Biochemically conservative purifying selection ($\omega_{\mathrm{cons}} = 0.35$ for Grantham $D \le 50$, $\omega_{\mathrm{mod}} = 0.12$ for $50 < D \le 100$, $\omega_{\mathrm{rad}} = 0.02$ for $D > 100$; `6,324` WALRUS columns, `6,298` MAFFT columns).
3. **25 Planted Positive-Selection ($\omega > 1$) & Two-State Toggling Indel Simulations (`results/power_indel_sims/`):** Tracks exact ancestral codon homology across `600` rate-diversifying ($\omega = 3.5$ or $\omega^+ = 8.0$) and `300` closed-alphabet two-state toggling ($\omega_{\mathrm{pair}} = 5.5, \omega_{\mathrm{out}} = 0.03$) codons (`900` planted adaptive codons total).
