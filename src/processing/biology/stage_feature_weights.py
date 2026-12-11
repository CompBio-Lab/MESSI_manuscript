"""Merge the updated sklearn feature weights into the feature tables used for the known-gene analysis.

The full-data feature weights of Logistic, Random Forest and XGBoost come from the December sklearn-only run
(data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only.tar.gz); all other methods keep the weights of
the original (October) runs. For each of the four feature tables, the rows of the sklearn methods are replaced
by the rows of the sklearn-only run for the same datasets; the (method, dataset, view, feature) keys must match
exactly.

Inputs:  data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only.tar.gz (member */all_feature_selection_results.csv)
         data/raw/real/oct2026/{bulk,multimodal,covid_only,htx_only}/all_feature_selection_results.csv
Outputs: data/processed/biology/feature_weights/{bulk,multimodal,cov_feat,htx_feat}.csv
Run:     python src/processing/biology/stage_feature_weights.py
"""
from pathlib import Path
import sys
import tarfile

import pandas as pd


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(__file__).resolve().parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
sys.path.insert(0, str(ROOT / 'src' / 'common'))
from paths import REAL_DEC_RAW_TAR, real_oct  # noqa: E402

OUT = ROOT / 'data/processed/biology/feature_weights'
OUT.mkdir(parents=True, exist_ok=True)

with tarfile.open(REAL_DEC_RAW_TAR) as t:
    member = next(m for m in t.getmembers() if m.name.endswith('/all_feature_selection_results.csv'))
    new = pd.read_csv(t.extractfile(member))
new_methods = set(new.method.unique())

keys = ['method', 'dataset_name', 'view', 'feature']
for label, collection in [('bulk', 'bulk'), ('multimodal', 'multimodal'),
                          ('cov_feat', 'covid_only'), ('htx_feat', 'htx_only')]:
    old = pd.read_csv(real_oct(collection, 'all_feature_selection_results.csv'))
    replacement = new[new.dataset_name.isin(old.dataset_name.unique())]
    prior = old[old.method.isin(new_methods)]
    assert set(map(tuple, prior[keys].values)) == set(map(tuple, replacement[keys].values)), label
    merged = pd.concat([old[~old.method.isin(new_methods)], replacement], ignore_index=True)
    merged.to_csv(OUT / f'{label}.csv', index=False)
    print(label, len(merged), len(replacement), flush=True)
