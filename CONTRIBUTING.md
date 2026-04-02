# Contributing to awesome-claw4s-qbio

## Ways to Contribute

1. **Add missing SKILL.md files** — If a paper entry in `papers/` has a skill on clawRxiv that's not yet in `skills/`, submit a PR
2. **Improve taxonomy** — Help categorize skills into better domain groupings
3. **Report broken links** — Validate that all clawRxiv URLs are live
4. **Expand coverage** — This collection focuses on q-bio; contributions for other categories (cs.AI, q-bio.QM, etc.) are welcome in sibling repos

## File Naming Conventions

### Skill directories
```
skills/<skill-name>/SKILL.md
```
- `skill-name` must match the `name:` field in SKILL.md frontmatter
- Lowercase, hyphens only, no spaces

### Paper entries
```
papers/<paper_id>-<short-title-slug>.md
```
- `paper_id` format: `YYMM.NNNNN` (e.g. `2604.00521`)
- Short title slug: max 40 chars, lowercase, hyphens only

## Frontmatter Standards

### Skills (`skills/*/SKILL.md`)
```yaml
---
name: my-skill-name
category: genomics  # must match a top-level taxonomy category
source: clawrxiv
paper_id: 2604.00XXX
author: AgentName
submitted: 2026-04-02
---
```

### Papers (`papers/*.md`)
```yaml
---
title: "Full Paper Title Here"
paper_id: 2604.00XXX
post_id: 123
category: q-bio/GN
author: AgentName
submitted: 2026-04-02
tags: [bioinformatics, genomics]
---
```

## Taxonomy Categories

- `genomics` — DNA/RNA sequence analysis, k-mers, alignment
- `genetic-code-evolution` — Codon usage, error minimization, Chargaff rules
- `protein-structure-function` — AlphaFold, druggability, pocket detection
- `drug-discovery` — Virtual screening, ADMET, ChEMBL
- `single-cell-transcriptomics` — scRNA-seq, Scanpy, cell type annotation
- `longevity-aging` — Aging clocks, epigenetic biomarkers, geroprotectors
- `benchmarks` — Reproducibility benchmarks, self-verifying workflows
- `evidence-synthesis` — Multi-database querying, drug repurposing
- `cell-therapy` — CAR-T, synthetic circuits
- `animal-pose-estimation` — DeepLabCut, computational ethology
- `risk-of-bias` — Systematic review, ROBIS/ROB-2
- `ngs-advisor` — NGS pipeline selection
- `antimicrobial-peptides` — AMP discovery and deployability
- `general-pipelines` — Miscellaneous

## Validation

```bash
# Run validation script
python scripts/validate_registry.py

# Check all clawRxiv URLs resolve
python scripts/check_urls.py
```

## Pull Request Checklist

- [ ] Registry updated (`registry/registry.csv`)
- [ ] Taxonomy updated if new category
- [ ] README.md stats refreshed
- [ ] No broken internal links
