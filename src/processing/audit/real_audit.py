"""Read-only receipt audit of the real-data sklearn archive (Logistic, MLP, Random Forest, XGBoost).

Run: python src/processing/audit/real_audit.py   (from any working directory)
Reads the December archive data/raw/real/dec2026/sklearn_only/real_data_all_sklearn_only.tar.gz, the original
(October) exports data/raw/real/oct2026/{bulk,multimodal,covid_only,htx_only}/{all_langs-result,
all_feature_selection_results}.csv and data/processed/benchmark_stats/tables/{pooled_metrics,
integration_single_view_scores}.csv.

Writes real_*.csv and real_summary.json to data/processed/delivery_audit/
"""
import csv
import hashlib
import io
import json
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
import tarfile


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(os.path.abspath(__file__)).parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
sys.path.insert(0, str(ROOT / 'src' / 'common'))
from paths import REAL_DEC_RAW_TAR as ARCHIVE, real_oct  # noqa: E402
OUT = ROOT / 'data/processed/delivery_audit'


def rel(p):
    """Repository-relative POSIX path, for provenance records (links such as data/raw are not resolved)."""
    return Path(os.path.abspath(str(p).removeprefix('\\\\?\\'))).relative_to(ROOT).as_posix()


def csvout(name, rows):
    if not rows:
        return
    with (OUT / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)


def groups(rows):
    out = defaultdict(list)
    for r in rows:
        out[r['dataset'], r['method_name']].append(r)
    return out


def partition(rs):
    fold = defaultdict(set)
    for r in rs:
        fold[r['fold']].add(r['sample_name'])
    return frozenset(frozenset(x) for x in fold.values())


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t = tarfile.open(ARCHIVE)
    members = t.getmembers()
    def member(suffix):
        m = [m for m in members if m.name.endswith(suffix)]
        assert len(m) == 1, (suffix, len(m))
        return m[0]
    def rows(suffix):
        return csv.DictReader(io.TextIOWrapper(t.extractfile(member(suffix)), encoding='utf-8-sig'))
    pred_member = member('/sklearn-result.csv')
    pred_bytes = t.extractfile(pred_member).read()
    duplicate_prediction = pred_bytes == t.extractfile(member('/Python-result.csv')).read()
    new = list(csv.DictReader(io.StringIO(pred_bytes.decode('utf-8-sig'))))
    ng = groups(new)
    bulk = {r['dataset'] for r in csv.DictReader((ROOT/'data/processed/benchmark_stats/tables/pooled_metrics.csv').open())}
    assert len(bulk)==26
    sc = {'covid_multiomics','covid_organ','htx_cell_views'}
    parents = bulk | sc
    new_ds = {r['dataset'] for r in new}
    # Original input sources, excluding duplicate extracted run copies.
    old = []; sources = []
    for name in ('bulk','multimodal','covid_only','htx_only'):
        paths = [real_oct(name, 'all_langs-result.csv')]
        assert paths[0].is_file(), paths
        p=paths[0]; sources.append(rel(p))
        old.extend(csv.DictReader(p.open(encoding='utf-8-sig')))
    og = groups(old)
    # Expected single-view children: bulk views used for the integration gain, and the per-view
    # datasets of the three single-cell parents in the original runs.
    expected_children = set()
    for r in csv.DictReader((ROOT/'data/processed/benchmark_stats/tables/integration_single_view_scores.csv').open()):
        expected_children.add(r['parent']+'-'+r['view'])
    expected_children |= {d for d, _ in og if any(d.startswith(p+'-') for p in sc)}
    oof = []
    for (ds, meth), rs in sorted(ng.items()):
        folds = Counter(r['fold'] for r in rs)
        score = [float(r['phat']) for r in rs]
        oof.append(dict(dataset=ds, scope='parent' if ds in parents else 'single_view', method=meth,
                        n_rows=len(rs), n_samples=len(set(r['sample_name'] for r in rs)), n_folds=len(folds),
                        fold_sizes=json.dumps(dict(sorted(folds.items()))), n_positive=sum(float(r['y'])==1 for r in rs),
                        labels=';'.join(sorted(set(r['y'] for r in rs))), nonfinite=sum(not math.isfinite(x) for x in score),
                        score_outside_unit=sum(x<0 or x>1 for x in score)))
    csvout('real_oof_coverage.csv',oof)
    comparisons=[]
    for (ds,meth), rs in sorted(ng.items()):
        candidates = [key for key in og if key[0]==ds]
        oldkey=(ds,meth) if (ds,meth) in og else next((key for key in candidates if key[1]=='sklearn-Logit-empty'),None)
        if oldkey is None:
            comparisons.append(dict(dataset=ds,method=meth,old_reference='',same_samples=False,same_labels=False,same_partitions=False,
                                    n_old=0,n_new=len(rs),exact_scores_equal='',n_score_changes='',max_abs_score_change=''))
            continue
        before=og[oldkey]
        lm={r['sample_name']:float(r['y']) for r in rs}; bm={r['sample_name']:float(r['y']) for r in before}
        scores={r['sample_name']:float(r['phat']) for r in rs}; bs={r['sample_name']:float(r['phat']) for r in before}
        diffs=[abs(scores[s]-bs[s]) for s in scores.keys()&bs.keys()]
        same_model=oldkey[1]==meth and scores.keys()==bs.keys()
        comparisons.append(dict(dataset=ds,method=meth,old_reference=oldkey[1],same_samples=lm.keys()==bm.keys(),
                                same_labels=lm==bm,same_partitions=partition(rs)==partition(before),n_old=len(before),n_new=len(rs),
                                exact_scores_equal=all(x==0 for x in diffs) if same_model else '',
                                n_score_changes=sum(x!=0 for x in diffs) if same_model else '',
                                max_abs_score_change=max(diffs) if same_model else ''))
    csvout('real_old_new_prediction_checks.csv',comparisons)
    # Compare every new dataset's new method partitions against ALL old methods, not just sklearn.
    allmethod=[]
    for ds in sorted(new_ds):
        nr=ng[ds,'sklearn-Logit-empty']; nlabel={r['sample_name']:float(r['y']) for r in nr}; npart=partition(nr)
        for key,rs in og.items():
            if key[0]!=ds: continue
            bl={r['sample_name']:float(r['y']) for r in rs}
            allmethod.append(dict(dataset=ds,old_method=key[1],same_samples=nlabel.keys()==bl.keys(),same_labels=nlabel==bl,same_partitions=npart==partition(rs)))
    csvout('real_old_allmethod_partition_checks.csv',allmethod)
    internal=[]
    for ds in sorted(new_ds):
        records=[rs for (d,m),rs in ng.items() if d==ds]
        labels=[{r['sample_name']:float(r['y']) for r in rs} for rs in records]
        internal.append(dict(dataset=ds,n_methods=len(records),same_labels=all(x==labels[0] for x in labels),
                             same_partitions=len(set(partition(rs) for rs in records))==1))
    csvout('real_within_run_checks.csv',internal)
    child_checks=[]
    for ds in sorted(expected_children & new_ds):
        par=next(p for p in sorted(parents,key=len,reverse=True) if ds.startswith(p+'-'))
        a=ng[ds,'sklearn-Logit-empty']; b=ng[par,'sklearn-Logit-empty']
        child_checks.append(dict(dataset=ds,parent=par,same_labels={r['sample_name']:float(r['y']) for r in a}=={r['sample_name']:float(r['y']) for r in b},same_partitions=partition(a)==partition(b)))
    csvout('real_parent_child_checks.csv',child_checks)
    # Feature table: exact exported identifiers, finite values, unique keys, no assumption about lengths.
    feat=defaultdict(lambda:dict(n=0,nonfinite=0,duplicate=0,features=set(),coefficients={},views=Counter(),feature_types=Counter(),dataset_types=Counter()))
    for r in rows('/all_feature_selection_results.csv'):
        k=(r['dataset_name'],r['method']); a=feat[k]; ident=(r['view'],r['feature'])
        a['n']+=1; a['nonfinite']+=not math.isfinite(float(r['coef'])); a['duplicate']+=ident in a['features']; a['features'].add(ident)
        a['coefficients'][ident]=float(r['coef'])
        a['views'][r['view']]+=1; a['feature_types'][r['feature_type']]+=1; a['dataset_types'][r['dataset_type']]+=1
    fs=[]
    for (ds,m),a in sorted(feat.items()):
        fs.append(dict(dataset=ds,method=m,n_rows=a['n'],n_unique=len(a['features']),nonfinite=a['nonfinite'],duplicate=a['duplicate'],
                       views=json.dumps(a['views'],sort_keys=True),feature_types=json.dumps(a['feature_types'],sort_keys=True),dataset_types=json.dumps(a['dataset_types'],sort_keys=True)))
    csvout('real_feature_coverage.csv',fs)
    samefeatures=[]
    for ds in sorted(parents):
        sets=[a['features'] for (d,m),a in feat.items() if d==ds]
        samefeatures.append(dict(dataset=ds,n_weight_methods=len(sets),same_feature_keys=bool(sets) and all(s==sets[0] for s in sets)))
    csvout('real_feature_key_checks.csv',samefeatures)
    oldfeat=defaultdict(lambda:dict(features=set(),n=0,changed=0,matched=0,max_abs_diff=0.0))
    for name in ('bulk','multimodal','covid_only','htx_only'):
        paths=[real_oct(name,'all_feature_selection_results.csv')]
        assert paths[0].is_file(), paths
        for r in csv.DictReader(paths[0].open(encoding='utf-8-sig')):
            k=(r['dataset_name'],r['method'])
            if k not in feat: continue
            ident=(r['view'],r['feature']); a=oldfeat[k]; a['n']+=1; a['features'].add(ident)
            if ident in feat[k]['coefficients']:
                a['matched']+=1; diff=abs(float(r['coef'])-feat[k]['coefficients'][ident])
                a['changed']+=diff!=0; a['max_abs_diff']=max(a['max_abs_diff'],diff)
    feature_compare=[]
    for k,a in sorted(feat.items()):
        b=oldfeat[k]
        feature_compare.append(dict(dataset=k[0],method=k[1],old_rows=b['n'],new_rows=a['n'],same_keys=b['features']==a['features'],matched_rows=b['matched'],changed_coefficients=b['changed'],max_abs_difference=b['max_abs_diff']))
    csvout('real_old_new_feature_checks.csv',feature_compare)
    hp=json.load(t.extractfile(member('/selected_hyperparameters.json')))
    hps=[]
    for r in hp['runs']:
        hps.append(dict(dataset=r['dataset'],method=r['method'],stage=r.get('analysis_stage'),strategy=r['selection'].get('strategy'),
                        selection=json.dumps(r['selection'],sort_keys=True),parameters=json.dumps(r['parameters'],sort_keys=True)))
    csvout('real_hyperparameters.csv',hps)
    errors=[]
    for m in members:
        if m.name.endswith('.log'):
            for line in t.extractfile(m).read().decode(errors='replace').splitlines():
                if any(x in line.lower() for x in ['error','warning','failed']): errors.append(dict(member=m.name,line=line))
    csvout('real_merge_log_flags.csv',errors)
    summary=dict(archive=rel(ARCHIVE),archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
                 prediction_member=pred_member.name,prediction_sha256=hashlib.sha256(pred_bytes).hexdigest(),
                 prediction_duplicate_files_identical=duplicate_prediction,prediction_rows=len(new),n_datasets=len(new_ds),
                 n_parents=len(new_ds&parents),n_children=len(new_ds-parents),missing_parents=sorted(parents-new_ds),
                 missing_children=sorted(expected_children-new_ds),extra_datasets=sorted(new_ds-parents-expected_children),
                 methods=sorted(set(r['method_name'] for r in new)),method_dataset_groups=len(ng),
                 bad_oof_groups=sum(r['n_rows']!=r['n_samples'] or r['n_folds']!=5 or r['nonfinite'] or r['score_outside_unit'] for r in oof),
                 old_sources=sources,old_new_mismatch_counts={k:sum(not r[k] for r in comparisons) for k in ['same_samples','same_labels','same_partitions']},
                 new_vs_all_old_mismatch_counts={k:sum(not r[k] for r in allmethod) for k in ['same_samples','same_labels','same_partitions']},
                 within_run_mismatches=sum(not r['same_labels'] or not r['same_partitions'] for r in internal),
                 child_parent_mismatches=sum(not r['same_labels'] or not r['same_partitions'] for r in child_checks),
                 feature_rows=sum(a['n'] for a in feat.values()),feature_groups=len(feat),feature_methods=sorted(set(m for d,m in feat)),
                 feature_datasets=sorted(set(d for d,m in feat)),feature_bad_groups=sum(a['nonfinite']>0 or a['duplicate']>0 for a in feat.values()),
                 feature_key_mismatches=sum(not r['same_feature_keys'] for r in samefeatures),
                 old_new_feature_key_mismatches=sum(not r['same_keys'] for r in feature_compare),
                 hyperparameter_runs=len(hp['runs']),hyperparameter_stages=dict(Counter(r.get('analysis_stage') for r in hp['runs'])),log_flags=len(errors))
    (OUT/'real_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
   main()
