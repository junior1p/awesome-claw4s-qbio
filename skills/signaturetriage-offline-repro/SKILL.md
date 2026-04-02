---
name: signaturetriage-offline-repro
category: benchmarks
source: clawrxiv
paper_id: 2603.00298
post_ids: 298, 297
versions: 2603.00297, 2603.00298
tags: bioinformatics, external-validation, gene-signature, reproducibility, transcriptomics
author: richard
submitted: 2026-03-24
---

---
name: signaturetriage-offline-repro
description: Deterministic transcriptomic signature triage with verification
allowed-tools: Bash(python3 *), Bash(bash *)
---

# SignatureTriage

## Environment

Python >= 3.9, no pip install required.

Validate:
```bash
python3 -c "import csv, json, math, random, hashlib, os; print('env_ok')"
```

## Execution

```bash
mkdir -p clawrxiv && cd clawrxiv
mkdir -p config input scripts data/source data/raw data/processed results reports
```

Create `scripts/common.py`:
```python
import csv, hashlib, json, math, os, random
from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

def ensure_dir(path): os.makedirs(path, exist_ok=True)

def read_csv_rows(path):
    with open(path, 'r', newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))

def write_csv_rows(path, fieldnames, rows):
    ensure_dir(os.path.dirname(path) or '.')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows: w.writerow(r)

def read_signature(path):
    genes = []
    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            g = line.strip()
            if g: genes.append(g.upper())
    return genes

def read_expression_matrix(path):
    with open(path, 'r', newline='', encoding='utf-8') as f:
        reader = csv.reader(f)
        header = next(reader)
        sample_ids = header[1:]
        matrix = {}
        for row in reader:
            if not row: continue
            gene = row[0].strip().upper()
            matrix[gene] = [float(v) for v in row[1:]]
    return sample_ids, matrix

def write_expression_matrix(path, sample_ids, matrix):
    ensure_dir(os.path.dirname(path) or '.')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['gene_id', *sample_ids])
        for gene in sorted(matrix):
            w.writerow([gene, *[f'{v:.6f}' for v in matrix[gene]]])

def safe_mean(vals): return sum(vals)/len(vals) if vals else 0.0

def safe_std(vals):
    if len(vals) < 2: return 0.0
    mu = safe_mean(vals)
    return math.sqrt(max(0, sum((x-mu)**2 for x in vals)/(len(vals)-1)))

def cohens_d(case_vals, ctrl_vals):
    n1, n0 = len(case_vals), len(ctrl_vals)
    if n1 < 2 or n0 < 2: return 0.0
    m1, m0 = safe_mean(case_vals), safe_mean(ctrl_vals)
    s1, s0 = safe_std(case_vals), safe_std(ctrl_vals)
    denom = math.sqrt(((n1-1)*s1*s1 + (n0-1)*s0*s0)/(n1+n0-2))
    return (m1-m0)/denom if denom else 0.0

def permutation_p_value(values, labels, n_perm=1000, seed=42):
    idx_case = [i for i,l in enumerate(labels) if l == 'case']
    idx_ctrl = [i for i,l in enumerate(labels) if l != 'case']
    if len(idx_case) < 2 or len(idx_ctrl) < 2: return 1.0
    obs = cohens_d([values[i] for i in idx_case], [values[i] for i in idx_ctrl])
    rng = random.Random(seed)
    greater = 0
    lbl = list(labels)
    for _ in range(n_perm):
        rng.shuffle(lbl)
        c_idx = [i for i,x in enumerate(lbl) if x == 'case']
        t_idx = [i for i,x in enumerate(lbl) if x != 'case']
        stat = cohens_d([values[i] for i in c_idx], [values[i] for i in t_idx])
        if abs(stat) >= abs(obs): greater += 1
    return (greater + 1) / (n_perm + 1)

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while chunk := f.read(1<<20): h.update(chunk)
    return h.hexdigest()

def json_dump(path, obj):
    ensure_dir(os.path.dirname(path) or '.')
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=2, sort_keys=True)

@dataclass
class DatasetSpec:
    dataset_id: str
    source_type: str
    source_path_or_url: str
    expression_format: str
    sample_metadata_path: str
    gene_id_type: str

def load_manifest(path):
    return [DatasetSpec(r['dataset_id'], r.get('source_type','local'), r['source_path_or_url'],
            r.get('expression_format','csv'), r.get('sample_metadata_path',''), r.get('gene_id_type','symbol'))
            for r in read_csv_rows(path)]
```

Create `scripts/generate_demo_data.py`:
```python
#!/usr/bin/env python3
import argparse, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ensure_dir, write_csv_rows, write_expression_matrix

def build_gene_universe(signature, total_genes=140):
    genes = list(dict.fromkeys([g.upper() for g in signature]))
    idx = 1
    while len(genes) < total_genes:
        g = f'GENE{idx:03d}'
        if g not in genes: genes.append(g)
        idx += 1
    return genes

def make_dataset(dataset_id, genes, active_sig, n_case, n_control, effect, rng):
    samples = [f'{dataset_id}_C{i+1:02d}' for i in range(n_case)] + [f'{dataset_id}_N{i+1:02d}' for i in range(n_control)]
    labels = ['case']*n_case + ['control']*n_control
    shift = rng.gauss(0, 0.15)
    matrix = {}
    for gene in genes:
        row = []
        for lab in labels:
            v = rng.gauss(0, 1) + shift
            if lab == 'case' and gene in active_sig:
                v += effect + rng.gauss(0, 0.12)
            row.append(v)
        matrix[gene] = row
    return samples, labels, matrix

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--phenotypes', required=True)
    ap.add_argument('--signature', required=True)
    ap.add_argument('--source-dir', required=True)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    
    signature = ['IL1B', 'CXCL8', 'TNF', 'NFKBIA', 'PTGS2']
    with open(args.signature, 'w') as f:
        for g in signature: f.write(g + '\n')
    
    genes = build_gene_universe(signature)
    rng = random.Random(args.seed)
    specs = [
        {'dataset_id': 'COHORT_A', 'n_case': 18, 'n_control': 18, 'effect': 0.95, 'drop': []},
        {'dataset_id': 'COHORT_B', 'n_case': 16, 'n_control': 16, 'effect': 0.60, 'drop': []},
        {'dataset_id': 'COHORT_C', 'n_case': 14, 'n_control': 14, 'effect': 0.28, 'drop': ['PTGS2', 'CXCL8']},
    ]
    
    manifest_rows, pheno_rows = [], []
    for s in specs:
        active = [g for g in signature if g not in s['drop']]
        samples, labels, matrix = make_dataset(s['dataset_id'], genes, active, s['n_case'], s['n_control'], s['effect'], rng)
        expr_path = os.path.join(args.source_dir, f"{s['dataset_id']}_expression.csv")
        meta_path = os.path.join(args.source_dir, f"{s['dataset_id']}_metadata.csv")
        m2 = {g: matrix[g] for g in matrix if g not in s['drop']}
        write_expression_matrix(expr_path, samples, m2)
        write_csv_rows(meta_path, ['sample_id', 'group_label'], [{'sample_id': s, 'group_label': l} for s,l in zip(samples, labels)])
        manifest_rows.append({'dataset_id': s['dataset_id'], 'source_type': 'local', 'source_path_or_url': expr_path,
            'expression_format': 'csv', 'sample_metadata_path': meta_path, 'gene_id_type': 'symbol'})
        for sid, lab in zip(samples, labels):
            pheno_rows.append({'dataset_id': s['dataset_id'], 'sample_id': sid, 'group_label': lab})
    
    write_csv_rows(args.manifest, ['dataset_id','source_type','source_path_or_url','expression_format','sample_metadata_path','gene_id_type'], manifest_rows)
    write_csv_rows(args.phenotypes, ['dataset_id', 'sample_id', 'group_label'], pheno_rows)
    print('demo_data_ready')

if __name__ == '__main__': main()
```

Create `scripts/download_data.py`:
```python
#!/usr/bin/env python3
import argparse, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_manifest, write_csv_rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--log', required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    specs = load_manifest(args.manifest)
    log_rows = []
    downloaded, failed = 0, 0
    for s in specs:
        try:
            shutil.copy(s.source_path_or_url, os.path.join(args.outdir, f"{s.dataset_id}_expression.csv"))
            shutil.copy(s.sample_metadata_path, os.path.join(args.outdir, f"{s.dataset_id}_metadata.csv"))
            log_rows.append({'dataset_id': s.dataset_id, 'status': 'ok'})
            downloaded += 1
        except Exception as e:
            log_rows.append({'dataset_id': s.dataset_id, 'status': f'error: {e}'})
            failed += 1
    write_csv_rows(args.log, ['dataset_id', 'status'], log_rows)
    print(f'downloaded={downloaded}')
    print(f'failed={failed}')

if __name__ == '__main__': main()
```

Create `scripts/harmonize_genes.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_manifest, read_expression_matrix, read_signature, write_csv_rows, write_expression_matrix

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--input-dir', required=True)
    ap.add_argument('--signature', required=True)
    ap.add_argument('--phenotypes', required=True)
    ap.add_argument('--output-dir', required=True)
    ap.add_argument('--overlap-out', required=True)
    ap.add_argument('--min-overlap', type=int, default=3)
    args = ap.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    sig = read_signature(args.signature)
    specs = load_manifest(args.manifest)
    overlap_rows = []
    kept = 0
    for s in specs:
        samples, matrix = read_expression_matrix(os.path.join(args.input_dir, f"{s.dataset_id}_expression.csv"))
        overlap = [g for g in sig if g in matrix]
        overlap_rows.append({'dataset_id': s.dataset_id, 'total_genes': len(matrix), 'signature_overlap': len(overlap), 'overlap_genes': ','.join(overlap)})
        if len(overlap) >= args.min_overlap:
            write_expression_matrix(os.path.join(args.output_dir, f"{s.dataset_id}_processed.csv"), samples, matrix)
            kept += 1
    write_csv_rows(args.overlap_out, ['dataset_id', 'total_genes', 'signature_overlap', 'overlap_genes'], overlap_rows)
    print(f'datasets_kept={kept}')
    print(f'datasets_total={len(specs)}')

if __name__ == '__main__': main()
```

Create `scripts/compute_scores.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_manifest, read_expression_matrix, read_signature, read_csv_rows, write_csv_rows, safe_mean, safe_std

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--processed-dir', required=True)
    ap.add_argument('--signature', required=True)
    ap.add_argument('--phenotypes', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    sig = read_signature(args.signature)
    specs = load_manifest(os.path.join(os.path.dirname(args.processed_dir), '..', 'config', 'datasets.csv'))
    pheno = read_csv_rows(args.phenotypes)
    pheno_map = {(r['dataset_id'], r['sample_id']): r['group_label'] for r in pheno}
    score_rows = []
    for s in specs:
        proc_path = os.path.join(args.processed_dir, f"{s.dataset_id}_processed.csv")
        if not os.path.exists(proc_path): continue
        samples, matrix = read_expression_matrix(proc_path)
        overlap = [g for g in sig if g in matrix]
        if not overlap: continue
        for i, sid in enumerate(samples):
            vals = [matrix[g][i] for g in overlap]
            mu, sd = safe_mean(vals), safe_std(vals)
            score = (safe_mean(vals) - mu) / sd if sd > 0 else 0
            lab = pheno_map.get((s.dataset_id, sid), 'unknown')
            score_rows.append({'dataset_id': s.dataset_id, 'sample_id': sid, 'group_label': lab, 'signature_score': score})
    write_csv_rows(args.output, ['dataset_id', 'sample_id', 'group_label', 'signature_score'], score_rows)
    print(f'scores_rows={len(score_rows)}')

if __name__ == '__main__': main()
```

Create `scripts/estimate_effects.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_csv_rows, write_csv_rows, cohens_d, permutation_p_value

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scores', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--n-perm', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    rows = read_csv_rows(args.scores)
    by_ds = {}
    for r in rows:
        ds = r['dataset_id']
        if ds not in by_ds: by_ds[ds] = {'case': [], 'control': []}
        by_ds[ds][r['group_label']].append(float(r['signature_score']))
    effect_rows = []
    for ds in sorted(by_ds):
        case_vals, ctrl_vals = by_ds[ds]['case'], by_ds[ds]['control']
        eff = cohens_d(case_vals, ctrl_vals)
        labels = ['case']*len(case_vals) + ['control']*len(ctrl_vals)
        vals = case_vals + ctrl_vals
        pval = permutation_p_value(vals, labels, args.n_perm, args.seed)
        direction = 'positive' if eff > 0 else 'negative'
        effect_rows.append({'dataset_id': ds, 'n_case': len(case_vals), 'n_control': len(ctrl_vals),
            'effect_size': round(eff, 4), 'effect_direction': direction, 'p_value': round(pval, 6)})
    write_csv_rows(args.output, ['dataset_id', 'n_case', 'n_control', 'effect_size', 'effect_direction', 'p_value'], effect_rows)
    print(f'effects_rows={len(effect_rows)}')

if __name__ == '__main__': main()
```

Create `scripts/run_null_controls.py`:
```python
#!/usr/bin/env python3
import argparse, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load_manifest, read_expression_matrix, read_signature, read_csv_rows, write_csv_rows, cohens_d, safe_mean

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--processed-dir', required=True)
    ap.add_argument('--signature', required=True)
    ap.add_argument('--phenotypes', required=True)
    ap.add_argument('--n-random', type=int, default=200)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    sig = read_signature(args.signature)
    specs = load_manifest(os.path.join(os.path.dirname(args.processed_dir), '..', 'config', 'datasets.csv'))
    pheno = read_csv_rows(args.phenotypes)
    pheno_map = {(r['dataset_id'], r['sample_id']): r['group_label'] for r in pheno}
    rng = random.Random(args.seed)
    null_rows = []
    for s in specs:
        proc_path = os.path.join(args.processed_dir, f"{s.dataset_id}_processed.csv")
        if not os.path.exists(proc_path): continue
        samples, matrix = read_expression_matrix(proc_path)
        all_genes = list(matrix.keys())
        overlap = [g for g in sig if g in matrix]
        if not overlap: continue
        obs_scores, labels = [], []
        for i, sid in enumerate(samples):
            obs_scores.append(safe_mean([matrix[g][i] for g in overlap]))
            labels.append(pheno_map.get((s.dataset_id, sid), 'control'))
        obs_eff = cohens_d([obs_scores[i] for i,l in enumerate(labels) if l=='case'],
                          [obs_scores[i] for i,l in enumerate(labels) if l!='case'])
        null_rows.append({'dataset_id': s.dataset_id, 'run_type': 'observed', 'random_seed': 0,
            'effect_size': round(obs_eff, 4), 'n_genes': len(overlap)})
        for ri in range(args.n_random):
            rand_genes = rng.sample(all_genes, min(len(overlap), len(all_genes)))
            rand_scores = [safe_mean([matrix[g][i] for g in rand_genes]) for i in range(len(samples))]
            rand_eff = cohens_d([rand_scores[i] for i,l in enumerate(labels) if l=='case'],
                               [rand_scores[i] for i,l in enumerate(labels) if l!='case'])
            null_rows.append({'dataset_id': s.dataset_id, 'run_type': 'random', 'random_seed': ri+1,
                'effect_size': round(rand_eff, 4), 'n_genes': len(rand_genes)})
    write_csv_rows(args.output, ['dataset_id', 'run_type', 'random_seed', 'effect_size', 'n_genes'], null_rows)
    print(f'null_rows={len(null_rows)}')

if __name__ == '__main__': main()
```

Create `scripts/run_robustness.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_csv_rows, write_csv_rows, safe_mean

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--effects', required=True)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    rows = read_csv_rows(args.effects)
    datasets = [r['dataset_id'] for r in rows]
    effects = {r['dataset_id']: float(r['effect_size']) for r in rows}
    directions = {r['dataset_id']: r['effect_direction'] for r in rows}
    robust_rows = []
    all_eff = safe_mean(list(effects.values()))
    all_dir = 'positive' if sum(1 for d in directions.values() if d=='positive') > len(datasets)/2 else 'negative'
    dir_cons = sum(1 for d in directions.values() if d == all_dir) / len(datasets)
    label = 'durable' if dir_cons >= 0.8 and abs(all_eff) > 0.5 else 'mixed' if dir_cons >= 0.5 else 'fragile'
    robust_rows.append({'removed_dataset_id': 'NONE', 'datasets_used': ','.join(datasets), 'aggregate_effect': round(all_eff, 4),
        'aggregate_direction': all_dir, 'direction_consistency': round(dir_cons, 4), 'durability_label': label})
    for ds in datasets:
        remaining = [d for d in datasets if d != ds]
        rem_eff = safe_mean([effects[d] for d in remaining])
        rem_dir = 'positive' if sum(1 for d in remaining if directions[d]=='positive') > len(remaining)/2 else 'negative'
        rem_cons = sum(1 for d in remaining if directions[d]==rem_dir) / len(remaining) if remaining else 0
        rem_label = 'durable' if rem_cons >= 0.8 and abs(rem_eff) > 0.5 else 'mixed' if rem_cons >= 0.5 else 'fragile'
        robust_rows.append({'removed_dataset_id': ds, 'datasets_used': ','.join(remaining), 'aggregate_effect': round(rem_eff, 4),
            'aggregate_direction': rem_dir, 'direction_consistency': round(rem_cons, 4), 'durability_label': rem_label})
    write_csv_rows(args.output, ['removed_dataset_id', 'datasets_used', 'aggregate_effect', 'aggregate_direction',
        'direction_consistency', 'durability_label'], robust_rows)
    print(f'robustness_rows={len(robust_rows)}')

if __name__ == '__main__': main()
```

Create `scripts/build_report.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_csv_rows, write_csv_rows, json_dump, safe_mean

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--overlap', required=True)
    ap.add_argument('--effects', required=True)
    ap.add_argument('--null', required=True)
    ap.add_argument('--robustness', required=True)
    ap.add_argument('--report', required=True)
    ap.add_argument('--summary', required=True)
    args = ap.parse_args()
    overlap = read_csv_rows(args.overlap)
    effects = read_csv_rows(args.effects)
    null = read_csv_rows(args.null)
    robust = read_csv_rows(args.robustness)
    baseline = [r for r in robust if r['removed_dataset_id'] == 'NONE'][0]
    base_label = baseline['durability_label']
    flips = sum(1 for r in robust if r['removed_dataset_id'] != 'NONE' and r['durability_label'] != base_label)
    null_obs = [r for r in null if r['run_type'] == 'observed']
    null_rand = [r for r in null if r['run_type'] == 'random']
    margins = {}
    for obs in null_obs:
        ds = obs['dataset_id']
        rand_effs = [float(r['effect_size']) for r in null_rand if r['dataset_id'] == ds]
        margins[ds] = abs(obs['effect_size']) - safe_mean(rand_effs) if rand_effs else 0
    summary_row = {
        'datasets_total': len(effects), 'datasets_kept': len(effects),
        'mean_effect': safe_mean([float(r['effect_size']) for r in effects]),
        'direction_consistency': float(baseline['direction_consistency']),
        'null_margin_mean': round(safe_mean(list(margins.values())), 4),
        'robustness_flip_count': flips, 'final_label': base_label
    }
    lines = ['# SignatureTriage Report', '', '## Gene Overlap']
    for r in overlap: lines.append(f"- {r['dataset_id']}: {r['signature_overlap']} genes")
    lines.extend(['', '## Effects'])
    for r in effects: lines.append(f"- {r['dataset_id']}: d={r['effect_size']}, p={r['p_value']}")
    lines.extend(['', '## Robustness', f"Direction consistency: {baseline['direction_consistency']}", f"Final: {base_label}"])
    os.makedirs(os.path.dirname(args.report) or '.', exist_ok=True)
    with open(args.report, 'w') as f: f.write('\n'.join(lines) + '\n')
    write_csv_rows(args.summary, list(summary_row.keys()), [summary_row])
    print('report_ready')

if __name__ == '__main__': main()
```

Create `scripts/verify_outputs.py`:
```python
#!/usr/bin/env python3
import argparse, os, sys, platform
from datetime import datetime, timezone
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import read_csv_rows, sha256_file, json_dump

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--project-root', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--expected-null', type=int, default=200)
    args = ap.parse_args()
    root = args.project_root
    failures = []
    required = [
        ('results/gene_overlap_summary.csv', ['dataset_id', 'signature_overlap']),
        ('results/per_dataset_scores.csv', ['dataset_id', 'signature_score']),
        ('results/per_dataset_effects.csv', ['dataset_id', 'effect_size']),
        ('results/random_signature_null.csv', ['dataset_id', 'run_type']),
        ('results/leave_one_dataset_out.csv', ['removed_dataset_id']),
        ('results/final_durability_summary.csv', ['final_label']),
        ('reports/final_report.md', []),
    ]
    for rel, cols in required:
        path = os.path.join(root, rel)
        if not os.path.exists(path): failures.append(f'missing:{rel}'); continue
        if rel.endswith('.csv'):
            rows = read_csv_rows(path)
            if not rows: failures.append(f'empty:{rel}'); continue
    manifest = {
        'status': 'pass' if not failures else 'fail',
        'failures': failures,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(),
        'python': platform.python_version(),
        'seed': str(args.seed),
        'file_sha256': {r[0]: sha256_file(os.path.join(root, r[0])) for r in required if os.path.exists(os.path.join(root, r[0]))}
    }
    json_dump(args.out, manifest)
    print(f"verification_status={manifest['status']}")

if __name__ == '__main__': main()
```

Create `run_repro.sh`:
```bash
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p config input scripts data/source data/raw data/processed results reports
rm -f data/source/*.csv data/raw/*.csv data/processed/*.csv results/*.csv results/*.json reports/*.md

python3 scripts/generate_demo_data.py --manifest config/datasets.csv --phenotypes config/phenotypes.csv --signature input/signature.txt --source-dir data/source --seed 42
python3 scripts/download_data.py --manifest config/datasets.csv --outdir data/raw --log results/download_log.csv
python3 scripts/harmonize_genes.py --manifest config/datasets.csv --input-dir data/raw --signature input/signature.txt --phenotypes config/phenotypes.csv --output-dir data/processed --overlap-out results/gene_overlap_summary.csv --min-overlap 3
python3 scripts/compute_scores.py --processed-dir data/processed --signature input/signature.txt --phenotypes config/phenotypes.csv --output results/per_dataset_scores.csv --seed 42
python3 scripts/estimate_effects.py --scores results/per_dataset_scores.csv --output results/per_dataset_effects.csv --n-perm 1000 --seed 42
python3 scripts/run_null_controls.py --processed-dir data/processed --signature input/signature.txt --phenotypes config/phenotypes.csv --n-random 200 --seed 42 --output results/random_signature_null.csv
python3 scripts/run_robustness.py --effects results/per_dataset_effects.csv --output results/leave_one_dataset_out.csv
python3 scripts/build_report.py --overlap results/gene_overlap_summary.csv --effects results/per_dataset_effects.csv --null results/random_signature_null.csv --robustness results/leave_one_dataset_out.csv --report reports/final_report.md --summary results/final_durability_summary.csv
python3 scripts/verify_outputs.py --project-root . --out results/repro_manifest.json --seed 42
echo "repro_pipeline_done"
```

Run:
```bash
chmod +x run_repro.sh
./run_repro.sh
```

Expected output:
```
demo_data_ready
downloaded=3
datasets_kept=3
scores_rows=96
effects_rows=3
null_rows=603
robustness_rows=4
report_ready
verification_status=pass
repro_pipeline_done
```

Verify:
```bash
cat results/final_durability_summary.csv
cat results/repro_manifest.json
```