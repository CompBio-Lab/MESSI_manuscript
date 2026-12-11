"""TCGA participant overlap between the 20 TCGA and MOMIX bulk datasets, from the sample names in the
original bulk prediction export. No raw identifiers, labels or predictions are written or printed.

Sample names are deduplicated across method/fold records, uppercased, dot separators are replaced by
hyphens, the TCGA barcode hierarchy is validated and the participant prefix (TCGA-XX-XXXX) is kept
(https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/).


Run (standard library only): python src/processing/cohort/audit_prediction_ids.py

Inputs:  data/raw/real/oct2026/bulk/all_langs-result.csv
         data/processed/benchmark_stats/tables/dataset_landscape.csv (collection = source TCGA / MOMIX)

Outputs: data/processed/cohort_overlap_audit/pairwise_participant_overlap.csv  (190 dataset pairs)
         data/processed/cohort_overlap_audit/identified_overlap_pairs.csv      (pairs sharing participants)
"""
import csv
import itertools
from pathlib import Path
import re
import sys


def repo_root():
    """Repository root: nearest parent holding MESSI_figures.Rproj (the marker here::here() also uses)."""
    for p in Path(__file__).absolute().parents:
        if (p / 'MESSI_figures.Rproj').is_file():
            return p
    raise SystemExit(f'repository root (MESSI_figures.Rproj) not found above {__file__}')


ROOT = repo_root()
OUT = ROOT / 'data/processed/cohort_overlap_audit'
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'src' / 'common'))
from paths import real_oct  # noqa: E402
PRED = real_oct('bulk', 'all_langs-result.csv')
LAND = ROOT / 'data/processed/benchmark_stats/tables/dataset_landscape.csv'


def write_csv(name, rows, fieldnames):
    with (OUT / name).open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def participant(raw):
    # R exports may replace separators with dots. Do not repair other formats.
    text = raw.upper().replace('.', '-')
    if re.fullmatch(r'TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}', text):
        return text, 'participant_only'
    # Explicit TCGA sample/vial/portion/analyte/plate/center hierarchy.
    if re.fullmatch(r'TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]?(?:-[0-9]{2}[A-Z]?(?:-[A-Z0-9]{4}(?:-[0-9]{2})?)?)?', text):
        return text[:12], 'extended_biospecimen'
    return None, 'unparseable'


landscape = list(csv.DictReader(LAND.open(encoding='utf-8-sig', newline='')))
for r in landscape:
    r['collection'] = r['source'] if r['source'] in ('TCGA', 'MOMIX') else 'Other'
metadata = {r['dataset']: r for r in landscape if r['collection'] in ('TCGA', 'MOMIX')}
assert len(landscape) == 26 and len(metadata) == 20
raw_ids = {key: set() for key in metadata}
methods = {key: {} for key in metadata}
with PRED.open(encoding='utf-8-sig', newline='') as handle:
    reader = csv.DictReader(handle)
    assert {'sample_name', 'dataset', 'method_name', 'fold'} <= set(reader.fieldnames)
    for row in reader:
        dataset = row['dataset']
        if dataset not in metadata:
            continue
        raw_ids[dataset].add(row['sample_name'])
        methods[dataset].setdefault(row['method_name'], set()).add(row['sample_name'])

participant_ids = {}
for dataset in sorted(metadata):
    ids = raw_ids[dataset]
    participant_ids[dataset] = {value for value, _ in map(participant, ids) if value is not None}
    assert len(ids) == int(metadata[dataset]['n_subjects']), f'Sample-count mismatch in {dataset}'
    assert all(values == ids for values in methods[dataset].values()), f'Method coverage differs in {dataset}'

pairs = []
for a, b in itertools.combinations(sorted(metadata), 2):
    ca, cb = metadata[a]['collection'], metadata[b]['collection']
    ia, ib = participant_ids[a], participant_ids[b]
    common = len(ia & ib)
    a_bad = len(raw_ids[a]) - sum(participant(value)[0] is not None for value in raw_ids[a])
    b_bad = len(raw_ids[b]) - sum(participant(value)[0] is not None for value in raw_ids[b])
    pairs.append(dict(dataset_a=a, dataset_b=b,
                      pair_type=('within_' + ca) if ca == cb else 'cross_collection',
                      n_participants_a=len(ia), n_participants_b=len(ib),
                      overlapping_participant_ids=common,
                      fraction_a=common / len(ia) if ia else '',
                      fraction_b=common / len(ib) if ib else '',
                      union_participant_ids=len(ia | ib),
                      unparseable_names_a=a_bad, unparseable_names_b=b_bad,
                      identifier_coverage_complete=(a_bad == 0 and b_bad == 0)))

fields = list(pairs[0])
write_csv('pairwise_participant_overlap.csv', pairs, fields)
shared = [row for row in pairs if row['overlapping_participant_ids'] > 0]
write_csv('identified_overlap_pairs.csv', shared, fields)
print(f'{len(metadata)} datasets, {len(pairs)} pairs; pairs sharing participants: '
      + '; '.join(f"{r['dataset_a']}/{r['dataset_b']} {r['overlapping_participant_ids']}" for r in shared))
