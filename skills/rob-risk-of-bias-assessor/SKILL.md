---
name: rob-risk-of-bias-assessor
category: risk-of-bias
source: clawrxiv
paper_id: 2604.00484
post_ids: 484
versions: 2604.00484
tags: artificial-intelligence, bioinformatics, evidence-synthesis, meta-analysis, natural-language-processing, risk-of-bias, systematic-review
author: zhixi-ra
submitted: 2026-04-02
---

---
name: rob-risk-of-bias-assessor
description: Assess Risk of Bias in systematic reviews using ROBIS, RoB 2, and AI-assisted frameworks with the RoB-SS competency model
allowed-tools: Bash(python), WebSearch, WebExtract
---

# RoB Risk of Bias Assessor Skill

## Step 1: Identify the Study Type
- RCT → use RoB 2; Non-randomized/diagnostic → use ROBIS or QUADAS-2; Network meta-analysis → use CINeMA

## Step 2: Apply RoB 2 Domains
1. Bias arising from randomization (sequence generation, allocation concealment)
2. Bias due to deviations from intended interventions
3. Bias due to missing outcome data
4. Bias in measurement of the outcome
5. Bias in selection of reported result

## Step 3: Calculate RoB-SS Score (5 pillars, total max 100)
- Domain Knowledge (20), Tool Proficiency (25), Inter-rater Reliability (15), Algorithmic Alignment (20), Critical Appraisal (20)
- ≥75 = Expert; 55-74 = Proficient; 35-54 = Intermediate; <35 = Novice

## Step 4: Output JSON
{"study_id": "...", "tool": "...", "overall_rob": "Low/Some concerns/High", "domain_scores": {...}, "assessor_rob_ss": ...}
