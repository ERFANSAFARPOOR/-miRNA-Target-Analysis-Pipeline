# Changelog

All notable changes to the miRNA Target Analysis Pipeline.

## [2.0.0] - 2025-11-01

### 🎉 Major Enhancements

#### Robust NCBI Queries
- **Pagination Support**: Automatically retrieves all results even when count exceeds retmax
- **Retry Logic**: Exponential backoff on failed requests (3 attempts by default)
- **Rate Limiting**: Automatic compliance with NCBI rate limits (3 req/sec)
- **Alternative Search**: Falls back to Title search if Gene search fails
- **Gene ID Support**: `--gene_id` flag for precise searching using NCBI Gene IDs
- **Extended Types**: `--include_xm` and `--include_xr` flags for predicted transcripts

#### Enhanced Seed Detection
- **3' Compensatory Pairing**: New `--check_3p_compensatory` flag detects supplementary pairing at positions 13-17
- **Configurable AU Window**: `--window_au` parameter (default 30nt)
- **Sequence Context**: `--context_window` parameter (default 10nt) with bracketed site format
- **Region Filtering**: `--regions` flag to limit scanning to specific regions (5UTR, CDS, 3UTR)
- **Improved Deduplication**: Better handling of overlapping sites with priority ranking

#### Cross-Platform MAFFT
- **Windows Support**: Automatic detection of .bat files with shell=True
- **Path Finding**: Smart search in common installation locations
- **Custom Arguments**: `--mafft_args` flag for advanced MAFFT parameters
- **Validation**: Post-alignment validation checks
- **Better Error Messages**: Clear guidance when MAFFT not found

#### Rich Output Formats
- **BED Format**: New `.bed` file for genome browser visualization (IGV, UCSC)
- **Enhanced CSV**: Additional columns including context_seq, site_sequence, has_3p_compensatory
- **Timestamped Files**: Automatic timestamp in filenames (disable with `--no_timestamp`)
- **Multiple FASTA Files**: Separate files for mRNA, 5'UTR, CDS, 3'UTR
- **Comprehensive Summary**: Enhanced transcripts_summary.csv with region-specific counts

#### Code Quality
- **Modular Architecture**: Separated into entrez_utils, seed_scan, align modules
- **Type Hints**: Full type annotations throughout
- **Logging System**: Structured logging with INFO/DEBUG/ERROR levels
- **Test Suite**: pytest-based tests for core functionality
- **Documentation**: Comprehensive docstrings for all functions

### 🐛 Bug Fixes
- Fixed issue where only 3 transcripts were returned for BCL2
- Corrected seed type priority in deduplication
- Fixed CDS boundary handling for transcripts without annotations
- Improved error handling for malformed GenBank records

### 📝 Documentation
- **Complete README**: Installation guide for Windows/Mac/Linux
- **MAFFT Setup Guide**: Step-by-step with PATH configuration
- **Example Scripts**: 7 real-world usage examples
- **Seed Detection Logic**: Detailed explanation with diagrams
- **Output Format Guide**: Complete description of all output files
- **Troubleshooting Section**: Common issues and solutions

### ⚡ Performance
- Batch fetching of accessions (200 per request)
- Efficient sequence scanning with single-pass algorithm
- Reduced memory footprint for large transcript sets

### 🔧 Technical
- Python 3.9+ required
- BioPython >=1.80
- pandas >=1.5.0
- pytest >=7.0.0 (for testing)

---

## [1.0.0] - Initial Release

### Features
- Basic Entrez queries for RefSeq NM_* transcripts
- Canonical seed detection (8mer, 7mer-m8, 7mer-A1, 6mer)
- Simple MAFFT integration
- CSV output files
- FASTA export

### Known Issues
- Limited to ~3 transcripts per gene due to pagination issues
- MAFFT path must be manually specified on Windows
- No retry logic for failed NCBI requests
- Basic error messages

---

## Future Plans (v3.0.0)

### Planned Features
- G:U wobble detection
- Secondary structure prediction integration (RNAfold)
- Site accessibility scoring
- Conservation analysis across species
- miRanda/RNAhybrid integration for validation
- GUI interface
- Database caching for offline analysis
- Support for custom genome annotations (GTF/GFF)

### Under Consideration
- Machine learning-based site scoring
- Integration with expression databases (GEO, GTEx)
- Batch processing of multiple miRNAs
- Web service API
- Docker container

---

## Versioning

This project follows [Semantic Versioning](https://semver.org/):
- MAJOR version: incompatible API changes
- MINOR version: backwards-compatible functionality additions
- PATCH version: backwards-compatible bug fixes
