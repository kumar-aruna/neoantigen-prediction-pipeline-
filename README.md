# Tumor Neoantigen Prediction Pipeline

An end-to-end computational pipeline that identifies and prioritizes candidate **neoantigens** from a tumor's somatic mutations — replicating the core analytical workflow behind personalized mRNA cancer vaccines. Starting from a VEP-annotated somatic VCF, the pipeline finds tumor-specific mutations, generates the mutant peptides they produce, predicts which peptides the tumor's HLA molecules will present, filters for biologically credible candidates, and ranks them by immunogenicity-related features.

![Pipeline workflow](figures/pipeline_workflow.png)

## Objective

Given a tumor (and matched normal) sequencing dataset, produce a **ranked, evidence-backed table of candidate neoantigens** — mutated peptides that are tumor-specific, displayed by the patient's HLA, expressed, clonal, and dissimilar to self. The final deliverable is `results/candidates_ranked.csv`.

A neoantigen is a peptide arising from a tumor-specific (somatic) mutation that is presented on the cell surface by MHC class I (HLA) and can therefore be recognized as foreign by T cells. Identifying high-quality neoantigens is the central computational problem in individualized cancer-vaccine design.

## Dataset

- **HCC1395** — a public triple-negative breast-cancer cell line, with its matched normal line **HCC1395BL**.
- Distributed as VEP-annotated teaching data by the **Griffith Lab** (pVACtools intro course).
- Pairing tumor with matched normal is what allows isolation of **somatic** (tumor-specific) mutations.

The input archive and the human proteome FASTA are downloaded automatically on first run.

## Pipeline

| Stage | Step | Output |
|------:|------|--------|
| 1 | **Variant inspection** — parse the somatic VCF, identify protein-altering variants and the VAF/expression fields | (characterization) |
| 2 | **Peptide generation** — reconstruct mutant proteins and tile 8–11mer peptides spanning each mutation, with wild-type counterparts | `peptides.csv` |
| 3 | **MHC binding & presentation** — predict peptide–HLA binding across the tumor's class I alleles (MHCflurry 2.x) | `peptides_binding.csv` |
| 4 | **Expression & clonality filtering** — retain peptides from expressed genes (TPM > 1) and clonal mutations (VAF ≥ 0.25) | `peptides_filtered.csv` |
| 5 | **Immunogenicity ranking** — score agretopicity (DAI) and proteome self-dissimilarity; rank to a final candidate table | `candidates_ranked.csv` |

## Key results

```
1,470 somatic variants
  → 368 protein-altering
  → 48,788 candidate peptides
  → 1,643 unique HLA binders
  → 1,203 expressed + clonal
  → 122 ranked candidate mutations
```

Representative findings:
- **OR4F29** — a genuine somatic mutation in an olfactory-receptor gene with zero expression, correctly removed by the Stage 4 expression filter (no transcription → no peptide).
- **ZNF548 (`TQGRVVFEY`)** — a missense mutation that converts a non-binding wild-type peptide (≈18,700 nM) into a strong binder (≈43 nM), yielding a high differential agretopicity index (DAI ≈ 432).
- **ZNF880** — peptides from the conserved, repetitive zinc-finger motif match the self-proteome and are deprioritized as likely tolerized.

## Methods notes

- **HLA alleles** (HCC1395 class I): HLA-A\*29:02, HLA-B\*45:01, HLA-B\*82:02, HLA-C\*06:02.
- **Binding**: MHCflurry 2.x presentation predictor; peptides flagged as presented at affinity percentile ≤ 2%.
- **Filtering thresholds** follow pVACtools defaults (expression > 1 TPM; tumor DNA VAF ≥ 0.25).
- **Agretopicity (DAI)**: ratio of wild-type to mutant binding affinity (Duan et al. 2014; Rech et al. 2018); fully novel frameshift peptides are treated as maximally agretopic.
- **Self-dissimilarity**: exact-match check of each mutant peptide against the human proteome.
- **Ranking** uses a transparent multi-key priority (presentation, dissimilarity, agretopicity, clonality, binding) rather than an opaque weighted score, keeping every component column auditable.

## Limitations

This pipeline produces a **prioritized list of hypotheses, not proven neoantigens.** Predicted MHC presentation is necessary but not sufficient for immunogenicity — T-cell recognition depends on the TCR repertoire and central tolerance, which are not modeled. Clonality is approximated by raw DNA VAF (a production pipeline would correct for tumor purity and copy number). Self-dissimilarity is an exact-match proxy for full alignment-based scoring. The dataset is a public cell line, not a patient case. Experimental validation (e.g. T-cell reactivity assays; benchmarking against the TESLA consortium's validated peptides) is the necessary next step.

## How to run

```bash
# Create the environment
conda create -n neo python=3.10 -y
conda activate neo
pip install -r requirements.txt

# MHCflurry models (one-time download)
mhcflurry-downloads fetch

# Launch and run top-to-bottom
jupyter lab notebooks/neoantigen_pipeline.ipynb
# Kernel → Restart Kernel and Run All Cells
```

All paths are relative to the project root; input data and the proteome FASTA download automatically on first run.

## Repository structure

```
neoantigen-pipeline/
├── notebooks/neoantigen_pipeline.ipynb   # the full pipeline
├── results/candidates_ranked.csv         # final ranked candidates
├── figures/pipeline_workflow.png
├── requirements.txt
└── README.md
```

## References

- Griffith Lab, pVACtools (Hundal et al., *Cancer Immunol Res* 2020).
- O'Donnell et al., MHCflurry 2.0, *Cell Systems* 2020.
- Duan et al., *J Exp Med* 2014; Rech et al., *Cancer Immunol Res* 2018 (differential agretopicity).
- Richman, Vonderheide & Rech, *Cell Systems* 2019 (proteome dissimilarity).

---

*Built as an independent project to reproduce the computational core of individualized neoantigen therapy. Data: public Griffith Lab HCC1395 teaching set.*
