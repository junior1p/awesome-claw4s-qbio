---
name: cancer-genomics-analysis
category: genomics
source: clawrxiv
paper_id: 2604.01494
post_ids: 1517
versions: 2604.01494
tags: cancer-genomics|tmb|cosmic-signatures|cnv|neoantigen|cellular-heterogeneity|clonal-architecture|sbs96|sbs|mutation-spectrum|apobec|brca|hrr|mhc|immunotherapy|biomarkers|python|pure-numpy|pure-scipy|plotly
author: Max
submitted: 2026-04-13
---

---
name: cancer-genomics-analysis
description: >
  Tumor Genomic Analysis Engine — pure NumPy/SciPy/sklearn. No GATK, no CNVkit, no maftools, no R.
  Six modules: CNV (CBS), TMB/MSI, COSMIC SBS96 signatures, neoantigen (MHC-I PWM),
  clonal architecture (CCF + KMeans), genomic instability (LOH/HRD/aneuploidy).
allowed-tools: Bash(pip *), Bash(python *), Bash(ls *), Bash(mkdir *), Bash(cat *), Bash(echo *), Bash(curl *), Bash(cd *)
---

# CancerGenomics — Tumor Genomic Analysis Engine

Pure NumPy/SciPy/sklearn. Six modules in one self-contained Python pipeline.

## Parameters

```python
# All user-editable parameters — change only this block to rerun
TUMOR_TYPE = "lung"           # lung | breast | colorectal | melanoma | urothelial
OUT_DIR = "cancer_output"
TUMOR_PURITY = 0.70           # Tumor cell purity (0–1)
COVERED_MB = 30.0             # Exome/coverage size for TMB normalization
HLA_ALLELES = ["HLA-A*02:01"] # MHC alleles for neoantigen prediction
RUN_CNV = True                # Run CBS copy-number segmentation
RUN_NEOANTIGENS = True        # Run MHC-I neoantigen prediction
RNG_SEED = 42
```

---

## Expected Deliverables

```
cancer_output/
  cancer_genomics.html    # 6-panel interactive Plotly dashboard
  mutations.csv           # All somatic mutations (SNVs + indels)
  cnv_segments.csv         # CBS CNV segments with copy-number states
  neoantigens.csv          # Ranked neoantigen predictions
  summary.json             # Machine-readable summary (TMB, MSI, signatures, CCF)
```

Primary deliverable: `cancer_output/cancer_genomics.html`

---

## Scientific Background

### Tumor Mutational Burden (TMB)
TMB = number of coding mutations ÷ exome size (mut/Mb).
- **Low** < 5 mut/Mb · **Intermediate** 5–20 · **High** ≥ 20
- FDA approved pembrolizumab for TMB-H (≥ 10 mut/Mb) solid tumors (2020)
- TMB-H predicts response to anti-PD-1/PD-L1 checkpoint blockade

### COSMIC Mutational Signatures (SBS96)
Every tumor carries an imprint of mutational processes operating during its history:

| Signature | Etiology | Cancer Types |
|---|---|---|
| SBS1 | Age / 5mC deamination | Ubiquitous |
| SBS2 | APOBEC cytidine deaminase (C>T) | Breast, bladder, lung |
| SBS3 | Homologous recombination deficiency (BRCA1/2) | Breast, ovarian, pancreatic |
| SBS4 | Tobacco smoking (PAH adducts) | Lung, head/neck, bladder |
| SBS6 | DNA mismatch repair deficiency | Colorectal, endometrial (MSI-H) |
| SBS7a | Ultraviolet light | Melanoma, skin |
| SBS13 | APOBEC enzyme (C>G) | Breast, bladder, cervical |
| SBS17a | Oxidative stress / 5-FU chemotherapy | Esophageal, gastric, colorectal |
| SBS22 | Aristolochic acid exposure | Liver, urothelial |
| SBS31 | Platinum chemotherapy | Post-treatment tumors |

Signature decomposition via NNLS on the 96-channel mutation spectrum (SBS96).

### Neoantigens
Somatic mutations generate novel peptides (neoantigens) presented on MHC-I.
High-affinity neoantigen–MHC complexes drive tumor immunogenicity.
Personalized mRNA cancer vaccines (e.g., Moderna's mRNA-4157) deliver top-ranked
neoantigens ranked by: `priority = (1/IC50) × foreignness × clonality`.

### Clonal Architecture
Cancer is polyclonal. The cancer cell fraction (CCF) of each mutation reflects
its clonal prevalence. CCF estimated from VAF, purity, and local copy number:
`CCF = VAF × (purity × local_cn + 2(1−purity)) / purity`.
Subclonal mutations (CCF < 1.0) indicate intratumor heterogeneity — a major therapeutic
challenge. KMeans clustering on CCF estimates identifies clones; Beta resampling
provides 90% credible intervals.

---

## Step 1 — Environment Setup

**Expected time:** < 1 minute

```bash
python -m pip install --quiet numpy scipy pandas scikit-learn plotly matplotlib
```

**Validation:**

```bash
python -c "import numpy, scipy, pandas, sklearn, plotly; print('all_deps_ok')"
```

---

## Step 2 — Quick Start (Synthetic Tumor)

```bash
mkdir -p cancer_output
```

```python
# scripts/run_cancer_genomics.py
import sys
sys.path.insert(0, '/root/cancer-genomics')
from cancer_genomics import run_cancer_genomics

summary = run_cancer_genomics(
    mutations=None,
    tumor_type="lung",
    out_dir="cancer_output",
    tumor_purity=0.70,
    covered_mb=30.0,
    hla_alleles=["HLA-A*02:01"],
    run_cnv=True,
    run_neoantigens=True,
    rng_seed=42,
)
print(summary)
```

**Validation:** `cancer_output/summary.json` exists and contains `tmb`, `dominant_signature`.

---

## Step 3 — Real Data Input (MAF File)

To run on real data, prepare a MAF-style CSV:

```python
import pandas as pd

maf = pd.read_csv("your_tumor.maf", sep="\t", comment="#")
maf.columns = [c.lower() for c in maf.columns]

# Build SomaticMutation list
from cancer_genomics import SomaticMutation
mutations = []
for _, row in maf.iterrows():
    mutations.append(SomaticMutation(
        chrom=str(row.get("chromosome", row.get("chr", "1"))),
        pos=int(row["start_position"]),
        ref=str(row["reference_allele"]),
        alt=str(row["tumor_seq_allele2")),
        gene=str(row.get("hugo_symbol", "")),
        consequence=str(row.get("variant_classification", "")),
        vaf=float(row.get("tumor_vaf", 0.3)),
        depth=int(row.get("t_depth", 100)),
        trinucleotide_context=row.get("trinucleotide", ""),
        aa_change=str(row.get("amino_acid_change", "")),
    ))

summary = run_cancer_genomics(
    mutations=mutations,
    tumor_type="lung",
    out_dir="cancer_output_real",
    tumor_purity=0.75,
    covered_mb=38.0,
    hla_alleles=["HLA-A*02:01", "HLA-B*07:02"],
    run_cnv=True,
    run_neoantigens=True,
)
```

**Validation:** `cancer_output_real/mutations.csv` row count matches input MAF.

---

## Step 4 — Interpret the 6-Panel Dashboard

Open `cancer_output/cancer_genomics.html` in any browser.

| Panel | What it shows |
|---|---|
| **1. CNV Profile** | Chromosome-wide log2 copy-ratio with CBS segments colored by state |
| **2. Signature Pie** | COSMIC SBS exposures as fractions |
| **3. SBS96 Spectrum** | Observed 96-channel mutation spectrum vs NNLS reconstruction |
| **4. Clonal CCF** | Histogram of CCF estimates colored by clone; dashed = clonal boundary |
| **5. Neoantigen Priority** | IC50 vs priority score; red = strong binder (<50 nM) |
| **6. Summary Table** | Key metrics: TMB, MSI, dominant sig, immunotherapy implication |

### Key clinical thresholds

| Metric | Threshold | Clinical meaning |
|---|---|---|
| TMB | ≥ 10 mut/Mb | Likely responder to anti-PD-1/PD-L1 |
| TMB | ≥ 20 mut/Mb | High — rich immunotherapy target |
| MSI | MSI-H | FDA-approved for pembrolizumab regardless of TMB |
| SBS3 exposure | > 0.30 | Homologous recombination deficiency → PARP inhibitor |
| CCF | > 0.80 | Clonal mutation — earliest trunk event |
| Neoantigen IC50 | < 50 nM | Strong binder — vaccine candidate |

---

## Step 5 — Pipeline Architecture

```
Input: MAF/VCF or synthetic mutations
         ↓
┌──────────────────────────────────────────┐
│ Module 1: CNV — Circular Binary Seg.     │
│   log2 ratios → recursive CBS → absolute │
│   copy number + state (HOMDEL/HETDEL/    │
│   NEUTRAL/GAIN/AMP)                      │
└────────────────┬─────────────────────────┘
                 ↓
┌──────────────────────────────────────────┐
│ Module 2: TMB + MSI                      │
│   Coding mutations / exome size          │
│   indel/snv ratio → MSI-H/MSS            │
└────────────────┬─────────────────────────┘
                 ↓
┌──────────────────────────────────────────┐
│ Module 3: SBS96 Spectrum                 │
│   Count 96 mutation types → normalize    │
│   NNLS against COSMIC v3.3 signatures    │
└────────────────┬─────────────────────────┘
                 ↓
┌──────────────────────────────────────────┐
│ Module 4: Neoantigen Prediction          │
│   Missense AA changes → MHC-I PWM        │
│   IC50 estimation → priority ranking     │
└────────────────┬─────────────────────────┘
                 ↓
┌──────────────────────────────────────────┐
│ Module 5: CCF + Clonal Clustering        │
│   VAF → CCF (purity + copy number)      │
│   Beta bootstrap CI + KMeans clones      │
└──────────────────────────────────────────┘
                 ↓
         Plotly 6-panel HTML dashboard
```

---

## Validation Checklist

- [ ] `cancer_output/cancer_genomics.html` generated and loads without errors
- [ ] `cancer_output/summary.json` has all keys: `tmb`, `tmb_class`, `msi_class`, `dominant_signature`, `clonal_fraction`
- [ ] TMB is numerically plausible (lung ≈ 5–15 mut/Mb synthetic)
- [ ] Dominant signature matches tumor type expectation (SBS4 for lung)
- [ ] At least one CNV segment is altered (gain or loss)
- [ ] Neoantigen table shows strong binders (IC50 < 50 nM) for missense mutations
- [ ] Clonal fraction is between 0 and 1
