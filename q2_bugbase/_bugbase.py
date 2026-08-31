import os
import numpy as np
import pandas as pd
import biom

# Path to compiled official Knights Lab BugBase database table
DATA_DIR = os.path.join(os.path.dirname(__file__), "data")
OFFICIAL_DB_PATH = os.path.join(DATA_DIR, "official_bugbase_taxonomy_phenotypes.tsv.gz")

from typing import Dict, Tuple

_OFFICIAL_DB_CACHE = None
_RANK_LOOKUP_CACHE = None

INVALID_TAXON_TERMS = {
    'uncultured', 'incertae_sedis', 'ambiguous_taxa', 'unknown',
    'metagenome', 'na', 'none', 'unassigned', 'environmental_samples'
}

def _load_official_bugbase_db() -> Tuple[pd.DataFrame, Dict[str, Dict[str, int]]]:
    global _OFFICIAL_DB_CACHE, _RANK_LOOKUP_CACHE
    if _OFFICIAL_DB_CACHE is None:
        if not os.path.exists(OFFICIAL_DB_PATH):
            raise FileNotFoundError(f"Missing official BugBase database table at: {OFFICIAL_DB_PATH}")
        _OFFICIAL_DB_CACHE = pd.read_csv(OFFICIAL_DB_PATH, sep='\t', index_col=0)
        
        # Pre-build O(1) rank-by-rank hash lookup tables (Genus, Family, Order, Class, Phylum)
        _RANK_LOOKUP_CACHE = {'g': {}, 'f': {}, 'o': {}, 'c': {}, 'p': {}}
        for idx, taxon_str in enumerate(_OFFICIAL_DB_CACHE.index):
            ranks = parse_taxonomy_levels(taxon_str)
            for r in ['g', 'f', 'o', 'c', 'p']:
                if r in ranks and ranks[r] not in _RANK_LOOKUP_CACHE[r]:
                    _RANK_LOOKUP_CACHE[r][ranks[r]] = idx
    return _OFFICIAL_DB_CACHE, _RANK_LOOKUP_CACHE

def parse_taxonomy_levels(taxon_str: str) -> Dict[str, str]:
    """Parses a QIIME 2 taxonomy string into rank dictionary, filtering uninformative placeholder ranks."""
    ranks: Dict[str, str] = {}
    if not isinstance(taxon_str, str) or taxon_str == 'Unassigned':
        return ranks
    parts = [p.strip() for p in taxon_str.split(';')]
    for p in parts:
        if '__' in p:
            rank, name = p.split('__', 1)
            name_clean = name.strip().lower()
            if name_clean and name_clean not in INVALID_TAXON_TERMS and not any(term in name_clean for term in ['uncultured', 'incertae_sedis']):
                ranks[rank.lower()] = name_clean
    return ranks


def predict_phenotypes(
    table: biom.Table,
    taxonomy: pd.DataFrame,
    normalize: bool = True,
    copy_number_normalize: bool = True,
    min_abundance: float = 0.0
) -> biom.Table:
    """
    QIIME 2 Method Action: Predicts microbial high-level phenotypes using 100% official BugBase database (Ward et al. 2017).

    Parameters
    ----------
    table : biom.Table
        ASV Feature Table (FeatureTable[Frequency]).
    taxonomy : pd.DataFrame
        FeatureData[Taxonomy] DataFrame (features x Taxon, Confidence).
    normalize : bool, optional
        Normalize phenotype abundances to relative percentages (0.0 to 100.0%) per sample (default: True).
    copy_number_normalize : bool, optional
        Normalize ASV read counts by estimated 16S rRNA gene copy numbers before phenotype mapping (default: True).
    min_abundance : float, optional
        Minimum total abundance threshold to retain a phenotype (default: 0.0).

    Returns
    -------
    biom.Table
        FeatureTable[Frequency] containing predicted BugBase microbial phenotype abundances across samples.
    """
    if table.is_empty():
        raise ValueError("Provided FeatureTable[Frequency] is empty.")

    bugbase_db, rank_lookups = _load_official_bugbase_db()
    phenotype_cols = [c for c in bugbase_db.columns if c != '16S_Copy_Number']

    # Convert biom.Table to pandas DataFrame (samples x features)
    table_df = pd.DataFrame(
        table.matrix_data.toarray().T,
        index=table.ids(axis='sample'),
        columns=table.ids(axis='observation')
    )

    tax_df = taxonomy.copy()
    if 'Feature ID' in tax_df.columns:
        tax_df = tax_df.set_index('Feature ID')

    common_ids = table_df.columns.intersection(tax_df.index)
    if len(common_ids) == 0:
        raise ValueError("No matching Feature IDs found between FeatureTable and Taxonomy.")

    filt_table = table_df[common_ids].copy()
    filt_tax = tax_df.loc[common_ids]

    db_pheno_values = bugbase_db[phenotype_cols].values
    db_copy_values = bugbase_db['16S_Copy_Number'].values if '16S_Copy_Number' in bugbase_db.columns else None

    # Vectorized fast mapping using NumPy arrays
    n_feats = len(common_ids)
    n_phenos = len(phenotype_cols)
    asv_pheno_arr = np.zeros((n_feats, n_phenos), dtype=np.float64)
    asv_copy_arr = np.ones(n_feats, dtype=np.float64)

    for i, feat in enumerate(common_ids):
        # Safely extract scalar taxonomy string (in case index is duplicated)
        raw_val = filt_tax.loc[feat, 'Taxon']
        if isinstance(raw_val, pd.Series):
            raw_val = raw_val.iloc[0]
        taxon_str = str(raw_val)

        matched_idx = None

        # 1. Exact taxonomy match in official BugBase DB (O(1))
        if taxon_str in bugbase_db.index:
            loc_val = bugbase_db.index.get_loc(taxon_str)
            matched_idx = loc_val.start if isinstance(loc_val, slice) else (loc_val[0] if hasattr(loc_val, '__iter__') else loc_val)
        else:
            # 2. Fast O(1) rank-by-rank hierarchical matching (Genus -> Family -> Order -> Class -> Phylum)
            user_levels = parse_taxonomy_levels(taxon_str)
            for r in ['g', 'f', 'o', 'c', 'p']:
                if r in user_levels:
                    target_name = user_levels[r]
                    if target_name in rank_lookups[r]:
                        matched_idx = rank_lookups[r][target_name]
                        break

        if matched_idx is not None:
            asv_pheno_arr[i] = db_pheno_values[matched_idx]
            if db_copy_values is not None:
                asv_copy_arr[i] = db_copy_values[matched_idx]

    asv_pheno_matrix = pd.DataFrame(asv_pheno_arr, index=common_ids, columns=phenotype_cols)
    asv_copy_numbers = pd.Series(asv_copy_arr, index=common_ids)


    # Optional 16S copy number normalization
    if copy_number_normalize:
        asv_copy_numbers[asv_copy_numbers <= 0] = 1.0
        filt_table = filt_table.div(asv_copy_numbers, axis=1)

    # Multiply user sample x feature table (samples x ASVs) by ASV phenotype matrix (ASVs x phenotypes)
    pheno_matrix = pd.DataFrame(
        filt_table.values @ asv_pheno_matrix.values,
        index=filt_table.index,
        columns=phenotype_cols
    )

    # Optional normalization to relative percentages per sample
    if normalize:
        sample_sums = filt_table.sum(axis=1)
        sample_sums[sample_sums == 0] = 1.0
        pheno_matrix = pheno_matrix.div(sample_sums, axis=0) * 100.0

    # Filter out phenotypes below threshold
    if min_abundance > 0.0:
        trait_totals = pheno_matrix.sum(axis=0)
        pheno_matrix = pheno_matrix.loc[:, trait_totals >= min_abundance]

    # Keep non-zero phenotypes
    nonzero_phenos = (pheno_matrix != 0).any(axis=0)
    pheno_matrix = pheno_matrix.loc[:, nonzero_phenos]

    if pheno_matrix.empty:
        raise ValueError("No BugBase phenotypes were predicted for this dataset.")

    # Convert pandas DataFrame (samples x phenotypes) back to biom.Table (phenotypes x samples)
    pheno_biom = biom.Table(
        pheno_matrix.values.T,
        observation_ids=list(pheno_matrix.columns),
        sample_ids=list(pheno_matrix.index)
    )
    return pheno_biom
