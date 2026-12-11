"""Per-dataset cost table: sklearn costs from the real-data sklearn run's Nextflow trace, all other
methods from the original runs (data/processed/cost/tables/cost_by_dataset.csv).

Run after extract_trace_records.R and process_cost.R:
    python src/processing/cost/sklearn_trace_cost.py

Output: data/processed/computational_cost/tables/cost_by_dataset.csv (26 datasets x 11 methods x 2 stages).
Training = median over the five CV-fold tasks; Model selection = the one full-data feature-selection task.
"""
from pathlib import Path

import pandas as pd


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(__file__).resolve().parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
OUT = ROOT / 'data/processed/computational_cost'
(OUT / 'tables').mkdir(parents=True, exist_ok=True)
d = pd.read_csv(ROOT / 'data/processed/delivery_audit/trace_task_records.csv')
bulk = pd.read_csv(ROOT / 'data/processed/benchmark_stats/tables/dataset_landscape.csv').dataset.tolist()
d = d[(d.group == 'real') & d.process.str.contains('SKLEARN_TRAIN$|SKLEARN_SELECT_FEATURE$')].copy()
d['stage'] = d.process.str.endswith('SKLEARN_TRAIN').map({True: 'Training', False: 'Model selection'})
train = d.stage.eq('Training')
d['dataset'] = d.tag.str.extract(r'^(.*)-fold_\d+-')[0].where(
    train, d.tag.str.extract(r'^(?:Logit|MLP|Random_Forest|XGBoost)-(.*)$')[0])
d['classifier'] = d.tag.str.extract(r'-fold_\d+-(Logit|MLP|Random_Forest|XGBoost)-empty$')[0].where(
    train, d.tag.str.extract(r'^(Logit|MLP|Random_Forest|XGBoost)-')[0])
d = d[d.dataset.isin(bulk)].copy()
assert d.classifier.notna().all()
d['method_raw'] = 'sklearn-' + d.classifier + '-empty'
# The trace has no status/attempt columns; a retried task would appear twice under the same key.
dup = d[d.duplicated(['run', 'process', 'tag'], keep=False)]
assert dup.empty, f'duplicated (retried) trace tasks, cannot pick the final attempt:\n{dup}'
assert d[['time_s', 'mem_gib']].notna().all().all()
assert (d[['time_s', 'mem_gib']] > 0).all().all()
cost = d.groupby(['method_raw', 'dataset', 'stage'], as_index=False).agg(
    time_s=('time_s', 'median'), mem_gib=('mem_gib', 'median'), n_tasks=('tag', 'size'))
assert len(cost) == 26 * 4 * 2
assert cost.loc[cost.stage == 'Training', 'n_tasks'].eq(5).all()
assert cost.loc[cost.stage == 'Model selection', 'n_tasks'].eq(1).all()
old = pd.read_csv(ROOT / 'data/processed/cost/tables/cost_by_dataset.csv')
meta = old[['dataset', 'n_sub', 'p_total', 'positive_prop']].drop_duplicates()
cost = cost.merge(meta, on='dataset', validate='many_to_one')
labels = {'Logit': 'Logistic', 'Random_Forest': 'Random Forest', 'XGBoost': 'XGBoost', 'MLP': 'MLP'}
cost['main_text'] = True
cost['method'] = cost.method_raw.str.removeprefix('sklearn-').str.removesuffix('-empty').map(labels)
cost['method_class'] = 'Early'
cost['source'] = 'updated_sklearn_trace'
retained = old[~old.method_raw.str.startswith('sklearn-')].copy()
retained['source'] = 'submitted_non_sklearn_cost_table'
combined = pd.concat([retained, cost], ignore_index=True)
assert len(combined) == 26 * 11 * 2
assert not combined.duplicated(['method_raw', 'dataset', 'stage']).any()
combined.to_csv(OUT / 'tables/cost_by_dataset.csv', index=False)
print(f'{len(d)} sklearn trace tasks -> {OUT / "tables/cost_by_dataset.csv"} ({len(combined)} rows)')
