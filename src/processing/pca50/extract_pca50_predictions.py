"""PCA50 out-of-fold predictions of the four scikit-learn methods (December re-run; Supplementary Fig. S3).

Reads data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only_pca.tar.gz (PCA50 run) and
real_data_all_sklearn_only.tar.gz (raw-feature run, used to check samples, labels and folds), and
data/processed/delivery_audit/real_oof_coverage.csv (written by real_audit.py) for the 29 expected datasets.

Checks: 29 datasets x 4 methods, five folds, unique sample keys, probabilities in [0, 1], the same samples,
labels and folds as the raw-feature run, and ROC-AUC equal to the pipeline metrics.csv up to rounding.

Writes data/processed/pca50/pca50_oof_predictions.csv and pca50_oof_checks.csv.

Run: python src/processing/pca50/extract_pca50_predictions.py
"""
import io
import sys
import tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'MESSI_figures.Rproj').is_file())
sys.path.insert(0, str(ROOT / 'src' / 'common'))
from paths import REAL_DEC_RAW_TAR, REAL_DEC_PCA_TAR  # noqa: E402
OUT = ROOT / 'data/processed/pca50'
OUT.mkdir(parents=True, exist_ok=True)


def read_member(tar, suffix):
    found = [m for m in tar.getmembers() if m.name.endswith(suffix)]
    assert len(found) == 1, (suffix, len(found))
    return pd.read_csv(io.BytesIO(tar.extractfile(found[0]).read()))


with tarfile.open(REAL_DEC_PCA_TAR) as t:
    pred = read_member(t, '/sklearn-result.csv')
    metrics = read_member(t, '/metrics.csv')
with tarfile.open(REAL_DEC_RAW_TAR) as t:
    raw = read_member(t, '/sklearn-result.csv')

cov = pd.read_csv(ROOT / 'data/processed/delivery_audit/real_oof_coverage.csv')
expected = set(cov.loc[cov.scope == 'parent', 'dataset'])
models = ['sklearn-Logit-pca50', 'sklearn-MLP-pca50', 'sklearn-Random_Forest-pca50', 'sklearn-XGBoost-pca50']
assert len(expected) == 29 and set(pred.dataset) == expected and set(pred.method_name) == set(models)
assert len(metrics) == 116
assert not pred.duplicated(['dataset', 'method_name', 'sample_name']).any()
assert np.isfinite(pred.phat).all() and pred.phat.between(0, 1).all()


def partition(g):
    return frozenset(frozenset(h.sample_name) for _, h in g.groupby('fold'))


checks = []
for (ds, method), g in pred.groupby(['dataset', 'method_name']):
    other = raw[(raw.dataset == ds) & (raw.method_name == method.replace('-pca50', '-empty'))]
    base = pred[(pred.dataset == ds) & (pred.method_name == models[0])]
    labels, rawlabels = dict(zip(g.sample_name, g.y)), dict(zip(other.sample_name, other.y))
    met = metrics[(metrics.dataset == ds) & (metrics.method_name == method)]
    assert len(met) == 1
    auc = roc_auc_score(g.y, g.phat)
    checks.append(dict(dataset=ds, method=method, n_samples=len(g), n_folds=g.fold.nunique(),
                       same_raw_samples=set(labels) == set(rawlabels), same_raw_labels=labels == rawlabels,
                       same_raw_partitions=partition(g) == partition(other),
                       same_other_pca_methods=partition(g) == partition(base) and labels == dict(zip(base.sample_name, base.y)),
                       recomputed_auc=auc, reported_auc=float(met.roc_auc.iloc[0]),
                       auc_rounding_error=abs(auc - float(met.roc_auc.iloc[0]))))
assert len(checks) == 116
for r in checks:
    assert r['n_folds'] == 5 and all(r[k] for k in ['same_raw_samples', 'same_raw_labels',
                                                    'same_raw_partitions', 'same_other_pca_methods'])
    assert r['auc_rounding_error'] <= .000501
pd.DataFrame(checks).to_csv(OUT / 'pca50_oof_checks.csv', index=False)
pred.to_csv(OUT / 'pca50_oof_predictions.csv', index=False)
print(f'PCA50: {len(pred)} OOF rows, {len(checks)} dataset x method groups checked')