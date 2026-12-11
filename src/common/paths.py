r"""Every raw-data location, defined once (relative to the repository root). R twin: src/common/paths.R.

data/raw/
  real/oct2026/{bulk,multimodal,covid_only,htx_only}/   October 2026: the original pipeline runs (all methods).
      all_feature_selection_results.csv, all_langs-result.csv, execution_trace.txt, metrics.csv,
      parsed_metadata.csv (flattened from the old copied_results_* run folders)
  real/dec2026/sklearn_only/                            December 2026: scikit-learn re-run on the real data,
      real_data_all_sklearn_only.tar.gz                 RF/XGBoost re-run (500 trees/rounds), Logistic/MLP
                                                        full-data tasks (feature weights, cost)
      real_data_all_sklearn_only_pca.tar.gz             PCA50 variant of the four scikit-learn methods
  simulation/dec2026/{no_sklearn,sklearn_only}/<run>/   December 2026: 144 simulated datasets (48 settings x 3 replicates)
      (Nextflow run folders; non-scikit-learn methods and scikit-learn methods)
  survival/oct2026_momix/                               October 2026: survival run (MOMIX datasets)
  reference_known_gene_sets/                            known disease-gene sets (NCG, Open Targets, SFARI)

Use from a script under src/processing/<step>/:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'common'))
    from paths import REAL_OCT, real_oct
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / 'data' / 'raw'
PROCESSED_DIR = ROOT / 'data' / 'processed'
RESULTS_DIR = ROOT / 'results'

REAL_OCT = RAW_DIR / 'real' / 'oct2026'
REAL_OCT_COLLECTIONS = ('bulk', 'multimodal', 'covid_only', 'htx_only')


def real_oct(collection, file=None):
    """Folder of one October collection, or a file inside it, e.g. real_oct('bulk', 'metrics.csv')."""
    if collection not in REAL_OCT_COLLECTIONS:
        raise ValueError(f'unknown October collection: {collection}')
    d = REAL_OCT / collection
    return d if file is None else d / file


REAL_DEC = RAW_DIR / 'real' / 'dec2026' / 'sklearn_only'
REAL_DEC_RAW_TAR = REAL_DEC / 'real_data_all_sklearn_only.tar.gz'
REAL_DEC_PCA_TAR = REAL_DEC / 'real_data_all_sklearn_only_pca.tar.gz'

SIM_NO_SKLEARN = RAW_DIR / 'simulation' / 'dec2026' / 'no_sklearn'
SIM_SKLEARN = RAW_DIR / 'simulation' / 'dec2026' / 'sklearn_only'

SURVIVAL = RAW_DIR / 'survival' / 'oct2026_momix'
KNOWN_GENE_SETS = RAW_DIR / 'reference_known_gene_sets'
