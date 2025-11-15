"""
miRNA Target Analysis Pipeline - Core Modules

This package provides utilities for:
- Entrez queries with robust error handling
- miRNA seed site detection
- Multiple sequence alignment with MAFFT
"""

__version__ = "2.0.0"
__author__ = "Enhanced Pipeline"

from .entrez_utils import (
    search_refseq_mrna_accessions,
    fetch_genbank_record,
    get_cds_bounds,
    get_gene_info,
)

from .seed_scan import (
    scan_canonical_sites,
    compute_seed_patterns,
    extract_region_sequence,
    check_compensatory_pairing,
)

from .align import (
    run_mafft,
    find_mafft_executable,
    validate_alignment,
)

__all__ = [
    'search_refseq_mrna_accessions',
    'fetch_genbank_record',
    'get_cds_bounds',
    'get_gene_info',
    'scan_canonical_sites',
    'compute_seed_patterns',
    'extract_region_sequence',
    'check_compensatory_pairing',
    'run_mafft',
    'find_mafft_executable',
    'validate_alignment',
]
