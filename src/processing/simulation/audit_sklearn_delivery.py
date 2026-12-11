"""Integrity audit of the two simulation deliveries (non-sklearn and sklearn Nextflow runs); no model fitting.

Run: python src/processing/simulation/audit_sklearn_delivery.py   (from any working directory)
Reads data/raw/simulation/dec2026/{no_sklearn,sklearn_only} (December run folders) and
data/processed/simulation_multiseed_no_sklearn/{tables/dataset_inventory.csv,input_provenance.json}
(metrics_non_sklearn.py). Writes sim_*.csv/json to data/processed/delivery_audit/; recorded source paths
are repository-relative. The sklearn runs must use the same labels and CV partitions as the non-sklearn runs.
"""
import csv
import hashlib
import json
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(__file__).resolve().parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
sys.path.insert(0, str(ROOT / 'src' / 'common'))
from paths import SIM_NO_SKLEARN, SIM_SKLEARN  # noqa: E402
OUT = ROOT / 'data/processed/delivery_audit'


def longpath(p):
    # extended-length path: run-folder files exceed the Windows path limit. absolute(), not resolve(),
    # because the recorded paths are relative to the repository
    return Path('\\\\?\\' + os.path.abspath(p)) if os.name == 'nt' else Path(os.path.abspath(p))


def rel(p):
    """Repository-relative POSIX path, for provenance records."""
    return Path(os.path.abspath(str(p).removeprefix('\\\\?\\'))).relative_to(ROOT).as_posix()


def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def write_csv(name, rows):
    if not rows:
        return
    with (OUT / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def partitions(samples):
    groups = defaultdict(list)
    for sample, (y, fold) in samples.items():
        groups[fold].append(sample)
    return sorted(tuple(sorted(v)) for v in groups.values())


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    expected_rows = list(csv.DictReader((ROOT / 'data/processed/simulation_multiseed_no_sklearn/tables/dataset_inventory.csv').open()))
    parents = {r['dataset'] for r in expected_rows}
    old_prov = json.loads((ROOT / 'data/processed/simulation_multiseed_no_sklearn/input_provenance.json').read_text())
    old_refs = {}
    provenance = []
    for run in sorted(p for p in longpath(SIM_NO_SKLEARN).iterdir() if p.is_dir()):
        for kind, filename in [('prediction', 'all_langs-result.csv'), ('feature', 'all_feature_selection_results.csv')]:
            p, = list(run.rglob(filename))
            sha = digest(p)
            prev, = [r for r in old_prov if r['run'] == run.name and r['kind'] == kind]
            provenance.append(dict(run=run.name, kind=kind, source=rel(p), sha256=sha, unchanged_since_20261206=sha == prev['sha256']))
            if kind == 'prediction':
                for r in csv.DictReader(p.open()):
                    if r['method_name'] == 'cooperative_learning':
                        old_refs.setdefault(r['dataset'], {})[r['sample_name']] = (r['y'], r['fold'])
    assert set(old_refs) == parents
    pred_checks, feature_checks, runs, issues = [], [], [], []
    all_parents = set()
    for run in sorted(p for p in longpath(SIM_SKLEARN).iterdir() if p.is_dir()):
        p, = list(run.rglob('Python-result.csv'))
        mirror, = list(run.rglob('sklearn-result.csv'))
        sha = digest(p)
        copies_equal = sha == digest(mirror)
        provenance.append(dict(run=run.name, kind='sklearn_prediction', source=rel(p), sha256=sha, unchanged_since_20261206=None))
        samples = defaultdict(dict); counts = Counter(); invalid = Counter(); outside = Counter()
        for r in csv.DictReader(p.open()):
            key = (r['dataset'], r['method_name'])
            counts[key] += 1
            if r['sample_name'] in samples[key]:
                issues.append(dict(run=run.name, problem='duplicate prediction', dataset=key[0], method=key[1]))
            samples[key][r['sample_name']] = (r['y'], r['fold'])
            score = float(r['phat'])
            invalid[key] += not math.isfinite(score)
            outside[key] += not (0 <= score <= 1)
        run_parents = {d for d, m in samples if d in parents}
        all_parents.update(run_parents)
        for (d, m), v in sorted(samples.items()):
            parent = re.sub(r'-omic[123]$', '', d)
            ref = old_refs.get(parent)
            is_parent = d in parents
            part_match = ref is not None and partitions(v) == partitions(ref)
            labels_match = ref is not None and {s: y for s, (y, _) in v.items()} == {s: y for s, (y, _) in ref.items()}
            rec = dict(run=run.name, dataset=d, method=m, is_parent=is_parent, rows=counts[d,m], unique_samples=len(v), n_folds=len(set(f for _, f in v.values())), fold_sizes=';'.join(map(str, sorted(Counter(f for _, f in v.values()).values()))), positives=sum(float(y)==1 for y, f in v.values()), nonfinite_scores=invalid[d,m], outside_unit_interval=outside[d,m], matches_non_sklearn_labels=labels_match, matches_non_sklearn_partition=part_match)
            pred_checks.append(rec)
            if not (counts[d,m] == len(v) == 500 and rec['n_folds'] == 5 and labels_match and part_match and invalid[d,m] == 0):
                issues.append(dict(run=run.name, problem='OOF coverage/alignment', dataset=d, method=m))
        expected_parent_keys = {(d, m) for d in run_parents for m in ['sklearn-Logit-empty','sklearn-MLP-empty','sklearn-Random_Forest-empty','sklearn-XGBoost-empty']}
        actual_parent_keys = {(d,m) for d,m in samples if d in parents}
        if expected_parent_keys != actual_parent_keys:
            issues.append(dict(run=run.name, problem='unexpected/missing parent model coverage', dataset='', method=''))
        feature_file, = list(run.rglob('all_feature_selection_results.csv'))
        provenance.append(dict(run=run.name, kind='sklearn_feature', source=rel(feature_file), sha256=digest(feature_file), unchanged_since_20261206=None))
        features = defaultdict(set); fcounts = Counter(); real = Counter(); fbad = Counter(); truth_bad = Counter()
        for r in csv.DictReader(feature_file.open()):
            key = (r['dataset_name'],r['method'],r['view'])
            features[key].add(r['feature']); fcounts[key] += 1
            real[key] += r['feature_type'] == 'real'
            fbad[key] += not math.isfinite(float(r['coef']))
            truth_bad[key] += (('_true_' in r['feature']) != (r['feature_type']=='real')) or r['feature_type'] not in {'real','noise'}
        for (d,m,v), feats in sorted(features.items()):
            key=(d,m,v)
            dt = int(re.search(r'_dt-(\d+)',d)[1])
            rec=dict(run=run.name,dataset=d,method=m,view=v,rows=fcounts[key],unique_features=len(feats),n_real=real[key],nonfinite=fbad[key],truth_name_mismatch=truth_bad[key])
            feature_checks.append(rec)
            if not (fcounts[key] == len(feats) == 3000 and real[key] == (300 if dt else 0) and fbad[key] == truth_bad[key] == 0):
                issues.append(dict(run=run.name,problem='feature coverage/truth',dataset=d,method=m))
        actual_fkeys=set(features)
        expected_fkeys={(d,m,v) for d in run_parents for m in ['sklearn-logit','sklearn-random_forest','sklearn-xgboost'] for v in ['omic1','omic2','omic3']}
        if actual_fkeys != expected_fkeys:
            issues.append(dict(run=run.name,problem='unexpected/missing feature groups',dataset='',method=''))
        hpfile,=list(run.rglob('selected_hyperparameters.json'))
        hp=json.loads(hpfile.read_text())
        runs.append(dict(run=run.name,parents=len(run_parents),child_datasets=len({d for d,m in samples if d not in parents}),prediction_groups=len(samples),prediction_rows=sum(counts.values()),methods=';'.join(sorted({m for d,m in samples})),duplicate_prediction_exports_identical=copies_equal,feature_datasets=len({d for d,m,v in features}),feature_methods=';'.join(sorted({m for d,m,v in features})),feature_rows=sum(fcounts.values()),model_selection_records=hp['n_runs']))
        print(run.name, 'audited', flush=True)
    missing = sorted(parents-all_parents)
    write_csv('sim_prediction_checks.csv',pred_checks)
    write_csv('sim_feature_checks.csv',feature_checks)
    write_csv('sim_run_inventory.csv',runs)
    (OUT/'sim_input_provenance.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
    summary=dict(expected_parents=len(parents),received_parents=len(all_parents),missing_parent_datasets=missing,unchanged_non_sklearn_exports=all(r['unchanged_since_20261206'] for r in provenance if r['kind'] in {'feature','prediction'}),prediction_groups=len(pred_checks),parent_prediction_groups=sum(r['is_parent'] for r in pred_checks),child_prediction_groups=sum(not r['is_parent'] for r in pred_checks),feature_groups=len(feature_checks),issues=issues)
    (OUT/'sim_audit_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
