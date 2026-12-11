"""Receipt of the raw deliveries (file inventory, SHA256, archive members, duplicates) and the PCA50 OOF export.

Run: python src/processing/simulation/raw_data_receipt.py   (from any working directory; needs Python >= 3.11,
pandas and scikit-learn). Reads every file under data/raw/ (locations in src/common/paths.py; the PCA50 archive is
data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only_pca.tar.gz) and
data/processed/delivery_audit/{sim_input_provenance.json (audit_sklearn_delivery.py), real_oof_coverage.csv
(real-data delivery audit)}. Writes inventories, receipt_summary.json and pca50_oof_predictions.csv (input of the
raw versus PCA50 comparison) to data/processed/data_receipt/. raw_top_level_inventory.csv has one row per raw
location of paths.py. Source files are only read.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import os
import re
import sys
import tarfile
import zipfile
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(__file__).resolve().parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')
ROOT=repo_root()
sys.path.insert(0,str(ROOT/'src'/'common'))
from paths import (RAW_DIR as RAW, REAL_OCT, REAL_OCT_COLLECTIONS, REAL_DEC_RAW_TAR, REAL_DEC_PCA_TAR,  # noqa: E402
                   SIM_NO_SKLEARN, SIM_SKLEARN, SURVIVAL, KNOWN_GENE_SETS)
def raw_rel(p):return p.relative_to(RAW).as_posix()  # path relative to data/raw
def repo_rel(p):return 'data/raw/'+raw_rel(p)
# raw location (relative to data/raw) -> category; files outside these locations are 'administrative'
LOCATIONS={raw_rel(REAL_OCT):'submitted_baseline',raw_rel(SURVIVAL):'submitted_baseline',
    raw_rel(REAL_DEC_RAW_TAR):'current_real_raw_sklearn',raw_rel(REAL_DEC_PCA_TAR):'current_real_pca50_sklearn',
    raw_rel(SIM_NO_SKLEARN):'current_simulation_144',raw_rel(SIM_SKLEARN):'current_simulation_144',
    raw_rel(KNOWN_GENE_SETS):'reference_data'}
OUT=ROOT/'data/processed/data_receipt'
OUT.mkdir(parents=True,exist_ok=True)
def disk(p):
    if str(p).startswith('\\\\?\\'):return p
    return Path('\\\\?\\'+str(p.resolve())) if os.name=='nt' else p
def sha(p):
    h=hashlib.sha256()
    with disk(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def csvout(name,rows):
    pd.DataFrame(rows).to_csv(OUT/name,index=False)
def location(rel):
    """Raw location (key of LOCATIONS) holding rel (relative to data/raw), else its first path component."""
    for loc in LOCATIONS:
        if rel==loc or rel.startswith(loc+'/'):return loc
    return rel.split('/')[0]
def classification(rel):
    return LOCATIONS.get(location(rel),'administrative')

# All existing payloads are read and hashed. Generated README/index artifacts and .gitkeep are excluded.
files=[]
longraw=disk(RAW)
for directory,dirs,names in os.walk(longraw):
    dirs[:]=[d for d in dirs if d!='_inventory']
    for name in names:
        p=Path(directory)/name; rel=p.relative_to(longraw).as_posix()
        if rel in ('README.md','.gitkeep'):continue
        files.append(dict(path='data/raw/'+rel,category=classification(rel),bytes=p.stat().st_size,sha256=sha(p)))
files.sort(key=lambda r:r['path'])
csvout('raw_file_inventory.csv',files)
byhash=defaultdict(list)
for r in files:
    if r['bytes']>0:byhash[r['sha256']].append(r)
duplicates=[]
for digest,rows in byhash.items():
    if len(rows)>1:
        for r in rows:duplicates.append(dict(sha256=digest,bytes=r['bytes'],copies=len(rows),path=r['path']))
csvout('exact_duplicate_files.csv',duplicates)
top=defaultdict(lambda:dict(files=0,bytes=0))
for r in files:
    a=top[location(r['path'].removeprefix('data/raw/'))];a['files']+=1;a['bytes']+=r['bytes']
csvout('raw_top_level_inventory.csv',[dict(path=k,category=classification(k),**v) for k,v in sorted(top.items())])

# Archive member inventories prevent a compressed delivery being confused with a dataset.
archives=[]
for r in files:
    p=ROOT/r['path']
    if p.name.endswith('.tar.gz'):
        with tarfile.open(disk(p)) as t:
            for m in t:
                if m.isfile():archives.append(dict(archive=r['path'],member=m.name,bytes=m.size))
    elif p.suffix=='.zip':
        with zipfile.ZipFile(disk(p)) as z:
            for m in z.infolist():
                if not m.is_dir():archives.append(dict(archive=r['path'],member=m.filename,bytes=m.file_size))
csvout('archive_members.csv',archives)
inventory_lookup={r['path']:r for r in files}
sources=[]
for archive in [repo_rel(REAL_DEC_RAW_TAR),repo_rel(REAL_DEC_PCA_TAR)]:
    for row in archives:
        if row['archive']==archive and row['member'].endswith(('/sklearn-result.csv','/all_feature_selection_results.csv')):
            sources.append(dict(role=classification(archive.removeprefix('data/raw/')),kind='prediction' if row['member'].endswith('result.csv') else 'feature',
                archive=archive,member=row['member'],archive_sha256=inventory_lookup[archive]['sha256']))
prior=json.loads((ROOT/'data/processed/delivery_audit/sim_input_provenance.json').read_text(encoding='utf-8'))
for row in prior:
    rel=Path(row['source']).as_posix()  # repository-relative, written by audit_sklearn_delivery.py
    assert inventory_lookup[rel]['sha256']==row['sha256']
    sources.append(dict(role='current_simulation_144',kind=row['kind'],path=rel,sha256=row['sha256']))
oct_prefix=repo_rel(REAL_OCT)+'/'
for row in files:
    # data/raw/real/oct2026/<collection>/<file>
    parts=row['path'].removeprefix(oct_prefix).split('/') if row['path'].startswith(oct_prefix) else []
    if len(parts)==2 and parts[0] in REAL_OCT_COLLECTIONS and parts[-1] in ['all_langs-result.csv','all_feature_selection_results.csv']:
        sources.append(dict(role='submitted_real_baseline_replace_sklearn',kind='prediction' if parts[-1]=='all_langs-result.csv' else 'feature',path=row['path'],sha256=row['sha256']))
(OUT/'analysis_sources.json').write_text(json.dumps({'rule':'Use each listed source once. Replace submitted sklearn keys with current real raw keys; keep PCA50 as a separate input variant. Do not append duplicate archive/extracted exports.','sources':sources},indent=2),encoding='utf-8')

def read_tar(p):
    t=tarfile.open(disk(p)); members=t.getmembers()
    def bytes_for(suffix):
        found=[m for m in members if m.name.endswith(suffix)]
        assert len(found)==1,(suffix,len(found))
        return t.extractfile(found[0]).read()
    return t,members,bytes_for
t,members,get=read_tar(REAL_DEC_PCA_TAR)
pred=pd.read_csv(io.BytesIO(get('/sklearn-result.csv')))
metrics=pd.read_csv(io.BytesIO(get('/metrics.csv')))
rt,_,getraw=read_tar(REAL_DEC_RAW_TAR)
raw=pd.read_csv(io.BytesIO(getraw('/sklearn-result.csv')))
oldcov=pd.read_csv(ROOT/'data/processed/delivery_audit/real_oof_coverage.csv')
expected=set(oldcov.loc[oldcov.scope=='parent','dataset'])
assert len(expected)==29
models=['sklearn-Logit-pca50','sklearn-MLP-pca50','sklearn-Random_Forest-pca50','sklearn-XGBoost-pca50']
assert set(pred.dataset)==expected
assert set(pred.method_name)==set(models)
assert len(metrics)==116
assert not pred.duplicated(['dataset','method_name','sample_name']).any()
assert np.isfinite(pred.phat).all() and pred.phat.between(0,1).all()
def partition(g):
    return frozenset(frozenset(h.sample_name) for _,h in g.groupby('fold'))
checks=[]
for (ds,method),g in pred.groupby(['dataset','method_name']):
    other=raw[(raw.dataset==ds)&(raw.method_name==method.replace('-pca50','-empty'))]
    base=pred[(pred.dataset==ds)&(pred.method_name==models[0])]
    labels=dict(zip(g.sample_name,g.y)); rawlabels=dict(zip(other.sample_name,other.y))
    auc=roc_auc_score(g.y,g.phat)
    met=metrics[(metrics.dataset==ds)&(metrics.method_name==method)]
    assert len(met)==1
    checks.append(dict(dataset=ds,method=method,n_samples=len(g),n_folds=g.fold.nunique(),
        fold_sizes=json.dumps(g.groupby('fold').size().to_dict()),same_raw_samples=set(labels)==set(rawlabels),
        same_raw_labels=labels==rawlabels,same_raw_partitions=partition(g)==partition(other),
        same_other_pca_methods=partition(g)==partition(base) and labels==dict(zip(base.sample_name,base.y)),
        recomputed_auc=auc,reported_auc=float(met.roc_auc.iloc[0]),auc_rounding_error=abs(auc-float(met.roc_auc.iloc[0]))))
assert len(checks)==116
for r in checks:
    assert r['n_folds']==5 and all(r[k] for k in ['same_raw_samples','same_raw_labels','same_raw_partitions','same_other_pca_methods'])
    assert r['auc_rounding_error']<=.000501
csvout('pca50_oof_checks.csv',checks)
pred.to_csv(OUT/'pca50_oof_predictions.csv',index=False)
metrics.to_csv(OUT/'pca50_pipeline_metrics.csv',index=False)

report=get(next(m.name for m in members if '/execution_report_' in m.name))
html=report.decode('utf-8')
start=re.search(r'window\.data\s*=\s*',html).end()
# Nextflow also escapes apostrophes for JavaScript; JSON does not accept \\' escapes.
payload=html[start:].replace("\\'", "'")
reportdata,_=json.JSONDecoder().raw_decode(payload)
tasks=reportdata['trace']
statuses=Counter(x.get('status','') for x in tasks)
processes=Counter(x['process'].split(':')[-1] for x in tasks)
train=[x for x in tasks if x['process'].endswith(':SKLEARN_TRAIN')]
assert len(train)==580
assert all('--reduction=pca50' in x.get('script','') for x in train)
inner=[x for x in train if re.search(r'--(?:inner_cv|hyperparameter_tuning|tune)\b',x.get('script',''))]
commands=sorted(set(x.get('script','') for x in train))
(OUT/'pca50_train_command_examples.json').write_text(json.dumps(commands[:4],indent=2),encoding='utf-8')
failed=[dict(process=x['process'],tag=x.get('tag'),status=x.get('status'),exit=x.get('exit')) for x in tasks if x.get('status') not in ['COMPLETED','CACHED']]
retry_checks=[]
for x in tasks:
    if x.get('status') not in ['COMPLETED','CACHED']:
        later=[y for y in tasks if y['process']==x['process'] and y.get('tag')==x.get('tag') and int(y.get('attempt',1))>int(x.get('attempt',1)) and y.get('status') in ['COMPLETED','CACHED'] and str(y.get('exit'))=='0']
        retry_checks.append(dict(process=x['process'],tag=x.get('tag'),failed_attempt=x.get('attempt'),recovered=bool(later),successful_attempts=[y.get('attempt') for y in later]))
assert all(x['recovered'] for x in retry_checks)
assert all(x.get('status') in ['COMPLETED','CACHED'] and str(x.get('exit'))=='0' for x in train)
summary=dict(archive=repo_rel(REAL_DEC_PCA_TAR),sha256=sha(REAL_DEC_PCA_TAR),
    archive_files=sum(m.isfile() for m in members),archive_uncompressed_bytes=sum(m.size for m in members if m.isfile()),
    datasets=29,models=models,dataset_method_groups=116,oof_rows=len(pred),all_five_folds=True,
    all_samples_labels_partitions_match_raw=True,duplicate_prediction_tables_identical=get('/sklearn-result.csv')==get('/Python-result.csv'),
    max_auc_rounding_error=max(r['auc_rounding_error'] for r in checks),task_statuses=dict(statuses),processes=dict(processes),
    non_success_records=failed,retry_checks=retry_checks,all_training_successful=True,training_tasks=len(train),training_commands_with_explicit_tuning_flag=len(inner),
    command_scope='All 580 commands use reduction=pca50; no explicit tuning switch found. Commands alone do not prove internal model defaults or fold-local PCA implementation.',
    has_feature_weights=any('all_feature_selection_results.csv' in m.name for m in members),
    manuscript_integration='not_yet_updated',raw_file_count=len(files),raw_total_bytes=sum(r['bytes'] for r in files),
    exact_duplicate_groups=sum(len(v)>1 for v in byhash.values()),source_files_moved=0,source_files_deleted=0)
(OUT/'receipt_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
t.close();rt.close()
print(json.dumps(summary,indent=2))
