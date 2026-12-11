"""Merge the audited sklearn re-run into the original out-of-fold predictions.

Every method x dataset group present in the re-run archive (Logistic, MLP, Random Forest, XGBoost)
replaces the original group with the same key; all other groups are kept. Samples, labels and fold
IDs of each replaced group must match the original.


Run: python src/processing/benchmark/prepare_real_predictions.py   (from any working directory)

Writes data/processed/real_prediction/inputs/{submitted,merged}_predictions.csv and
data/processed/real_prediction/input_provenance.json.
"""
import hashlib
import io
import json
import os
import tarfile
from pathlib import Path
import pandas as pd


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(os.path.abspath(__file__)).parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
OUT = ROOT / 'data/processed/real_prediction'
OUT.mkdir(parents=True, exist_ok=True)
(OUT / 'inputs').mkdir(exist_ok=True)
audit = json.loads((ROOT / 'data/processed/delivery_audit/real_summary.json').read_text())
def longpath(p):
    return '\\\\?\\' + os.path.abspath(p)
def inside(p):
    """Repository-relative path from the audit JSON; refuse paths outside the repository (links such as
    data/raw are not resolved)."""
    q = Path(os.path.abspath(ROOT / p))
    q.relative_to(ROOT)
    return q
def sha(p):
    h = hashlib.sha256()
    with open(longpath(p), 'rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()
old_parts = [pd.read_csv(longpath(inside(p))) for p in audit['old_sources']]
old = pd.concat(old_parts, ignore_index=True)
with tarfile.open(inside(audit['archive']), 'r:gz') as tf:
    content = tf.extractfile(audit['prediction_member']).read()
assert hashlib.sha256(content).hexdigest() == audit['prediction_sha256']
new = pd.read_csv(io.BytesIO(content))
key = ['method_name', 'dataset']
samplekey = key + ['sample_name']
assert not old.duplicated(samplekey).any()
assert not new.duplicated(samplekey).any()
replace = pd.MultiIndex.from_frame(new[key].drop_duplicates())
take_old = pd.MultiIndex.from_frame(old[key]).isin(replace)
matched = old.loc[take_old].merge(new, on=samplekey, suffixes=('_old', '_new'), validate='one_to_one')
assert len(matched) == len(new) == int(take_old.sum())
assert (matched.y_old == matched.y_new).all()
assert (matched.fold_old == matched.fold_new).all()
merged = pd.concat([old.loc[~take_old], new], ignore_index=True)
assert len(merged) == len(old) and not merged.duplicated(samplekey).any()
for name, df in [('submitted_predictions', old), ('merged_predictions', merged)]:
    df.to_csv(OUT / 'inputs' / f'{name}.csv', index=False)
parents = sorted(new.dataset.unique().tolist(), key=len)
parents = sorted(d for d in parents if not any(d.startswith(p + '-') for p in parents if len(p)<len(d)))
assert len(parents) == 29
meta = dict(archive=audit['archive'], archive_sha256=audit['archive_sha256'],
    new_member=audit['prediction_member'], new_prediction_sha256=audit['prediction_sha256'],
    old_sources=[dict(path=p, sha256=sha(inside(p)), rows=len(df)) for p,df in zip(audit['old_sources'],old_parts)],
    new_rows=len(new), replaced_rows=int(take_old.sum()), retained_rows=int((~take_old).sum()),
    merged_rows=len(merged), replaced_groups=len(replace), parent_datasets=parents,
    replacement_rule='Exact method_name x dataset key replacement, never append duplicate sklearn groups',
    validation='Unique method/dataset/sample keys; identical replacement samples, y and fold IDs; source new CSV SHA256 verified',
    methods=sorted(new.method_name.unique().tolist()))
(OUT / 'input_provenance.json').write_text(json.dumps(meta, indent=2), encoding='utf-8')
print(json.dumps({k:meta[k] for k in ['new_rows','retained_rows','merged_rows','replaced_groups']}))
