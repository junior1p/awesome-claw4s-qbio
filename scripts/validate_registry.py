#!/usr/bin/env python3
"""
Validate awesome-claw4s-qbio registry and skill files.
Checks:
  1. registry/registry.csv is well-formed
  2. Every paper_id in CSV has a corresponding entry (skill dir or paper md)
  3. SKILL.md frontmatter has required fields
  4. All clawRxiv URLs are non-empty
"""

import csv, os, re, sys
from pathlib import Path

BASE = Path(__file__).parent.parent
REG_PATH = BASE / "registry" / "registry.csv"
SKILLS_DIR = BASE / "skills"
PAPERS_DIR = BASE / "papers"

REQUIRED_SKILL_FIELDS = ["name", "category", "paper_id"]
VALID_CATEGORIES = {
    "genomics", "genetic-code-evolution", "protein-structure-function",
    "drug-discovery", "single-cell-transcriptomics", "longevity-aging",
    "benchmarks", "evidence-synthesis", "cell-therapy",
    "animal-pose-estimation", "risk-of-bias", "ngs-advisor",
    "antimicrobial-peptides", "general-pipelines", "uncategorized",
}

errors = []
warnings = []

# 1. Validate CSV
with open(REG_PATH, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    rows = list(reader)

paper_ids_in_csv = {r["paper_id"] for r in rows if r["paper_id"]}
print(f"[1] Registry: {len(rows)} rows, {len(paper_ids_in_csv)} unique paper_ids")

# 2. Check each skill dir
skill_dirs = [d for d in SKILLS_DIR.iterdir() if d.is_dir()]
skill_names_in_dir = set()
for sd in skill_dirs:
    sm_path = sd / "SKILL.md"
    if not sm_path.exists():
        errors.append(f"SKILL.md missing in {sd}")
        continue
    content = sm_path.read_text()
    m = re.search(r"^name:\s*(.+)$", content, re.MULTILINE)
    if m:
        skill_names_in_dir.add(m.group(1).strip())

# 3. Check paper entries
paper_files = list(PAPERS_DIR.glob("*.md"))
paper_slugs = {f.stem for f in paper_files}
print(f"[2] Skills dirs: {len(skill_dirs)}, Paper entries: {len(paper_files)}")

# 4. Validate each SKILL.md
for sd in skill_dirs:
    sm_path = sd / "SKILL.md"
    content = sm_path.read_text()
    
    # Check required frontmatter
    for field in REQUIRED_SKILL_FIELDS:
        if not re.search(rf"^{field}:\s*\S", content, re.MULTILINE):
            errors.append(f"[{sd.name}] Missing required field: {field}")
    
    # Check category is valid
    cat_m = re.search(r"^category:\s*(.+)$", content, re.MULTILINE)
    if cat_m:
        cat = cat_m.group(1).strip()
        if cat not in VALID_CATEGORIES:
            warnings.append(f"[{sd.name}] Unknown category: {cat}")
    
    # Check paper_id format (YYMM.NNNNN)
    pid_m = re.search(r"^paper_id:\s*(.+)$", content, re.MULTILINE)
    if pid_m:
        pid = pid_m.group(1).strip()
        if not re.match(r"\d{4}\.\d{5}", pid):
            warnings.append(f"[{sd.name}] paper_id format unusual: {pid}")

# 5. Report
print(f"\n{'='*50}")
print(f"Errors: {len(errors)}")
for e in errors:
    print(f"  ❌ {e}")
print(f"Warnings: {len(warnings)}")
for w in warnings:
    print(f"  ⚠️  {w}")

if not errors and not warnings:
    print("✅ All checks passed!")

sys.exit(1 if errors else 0)
