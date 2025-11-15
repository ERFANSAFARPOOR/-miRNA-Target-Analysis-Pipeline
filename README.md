# 🧬 Enhanced miRNA Target Analysis Pipeline

A comprehensive BioPython-based pipeline for analyzing miRNA target sites across RefSeq transcripts with robust NCBI queries, canonical and compensatory seed detection, and optional MAFFT alignment.

## 📋 Table of Contents

- [Features](#features)
- [Installation](#installation)
  - [Windows](#windows-installation)
  - [macOS/Linux](#macoslinux-installation)
  - [MAFFT Setup](#mafft-setup)
- [Quick Start](#quick-start)
- [Usage Examples](#usage-examples)
- [Command-Line Options](#command-line-options)
- [Output Files](#output-files)
- [Seed Detection Logic](#seed-detection-logic)
- [Known Limitations](#known-limitations)
- [NCBI Usage Guidelines](#ncbi-usage-guidelines)
- [Citation](#citation)

---

## ✨ Features

- **Robust Entrez Queries**: Retrieves all RefSeq transcripts (NM_*, optionally XM_/XR_*) with:
  - Automatic retry with exponential backoff
  - Pagination for large result sets
  - NCBI rate limit compliance (3 requests/second)
  - Alternative search strategies if initial query fails

- **Comprehensive Seed Detection**:
  - Canonical seed types: 8mer, 7mer-m8, 7mer-A1, 6mer
  - Optional 3' compensatory/supplementary pairing detection
  - AU-rich context analysis with configurable windows
  - Sequence context reporting (±10nt by default)
  - Region-specific filtering (5'UTR, CDS, 3'UTR)

- **Multiple Sequence Alignment**:
  - MAFFT integration with Windows/Mac/Linux support
  - Automatic batch file detection on Windows
  - Custom MAFFT parameter support
  - Alignment validation

- **Rich Output Formats**:
  - CSV files with detailed site information
  - BED format for genome browser visualization (IGV, UCSC)
  - FASTA files for all transcripts and regions
  - Comprehensive summary statistics

---

## 💻 Installation

### Prerequisites

- Python 3.9 or higher
- pip (Python package manager)
- Internet connection (for NCBI queries)
- MAFFT (optional, for alignment)

### Windows Installation

1. **Install Python** (if not already installed):
   - Download from [python.org](https://www.python.org/downloads/)
   - During installation, check "Add Python to PATH"

2. **Install pipeline**:
```cmd
cd path\to\mirna_pipeline
pip install -r requirements.txt
```

3. **Verify installation**:
```cmd
python pipeline_mirna_target.py --help
```

### macOS/Linux Installation

1. **Install Python** (if not already installed):
```bash
# macOS
brew install python3

# Ubuntu/Debian
sudo apt-get update
sudo apt-get install python3 python3-pip

# Fedora/RHEL
sudo dnf install python3 python3-pip
```

2. **Install pipeline**:
```bash
cd /path/to/mirna_pipeline
pip3 install -r requirements.txt
```

3. **Verify installation**:
```bash
python3 pipeline_mirna_target.py --help
```

### MAFFT Setup

MAFFT is optional but recommended for sequence alignment.

#### Windows

1. Download MAFFT from [https://mafft.cbrc.jp/alignment/software/windows.html](https://mafft.cbrc.jp/alignment/software/windows.html)

2. Extract to `C:\mafft` (or your preferred location)

3. **Option A**: Add to PATH (Recommended)
   - Open System Properties → Advanced → Environment Variables
   - Under "System Variables", find "Path" and click Edit
   - Add new entry: `C:\mafft\mafft-win`
   - Click OK and restart terminal

   ![Windows PATH Setup](docs/images/windows_path.png)

4. **Option B**: Specify path in command
   ```cmd
   --mafft_path "C:\mafft\mafft-win\mafft.bat"
   ```

#### macOS

```bash
# Using Homebrew
brew install mafft

# Using conda
conda install -c bioconda mafft

# Verify
mafft --version
```

#### Linux

```bash
# Ubuntu/Debian
sudo apt-get install mafft

# Fedora/RHEL
sudo dnf install mafft

# From source
wget https://mafft.cbrc.jp/alignment/software/mafft-7.526-without-extensions-src.tgz
tar xzf mafft-7.526-without-extensions-src.tgz
cd mafft-7.526-without-extensions/core
make clean
make
sudo make install

# Verify
mafft --version
```

---

## 🚀 Quick Start

### Example 1: BCL2 + hsa-miR-497-5p

Basic analysis without alignment:

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com \
    --outdir results/BCL2_mir497
```

With MAFFT alignment:

```bash
# Windows
python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU --email your.email@example.com --run_mafft --mafft_path "C:\mafft\mafft-win\mafft.bat" --outdir results/BCL2_mir497

# macOS/Linux
python3 pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU --email your.email@example.com --run_mafft --outdir results/BCL2_mir497
```

### Example 2: PTEN + hsa-miR-21-5p

Analysis with 3' compensatory pairing and 3'UTR-only scanning:

```bash
python pipeline_mirna_target.py \
    --gene PTEN \
    --mirna UAGCUUAUCAGACUGAUGUUGA \
    --email your.email@example.com \
    --regions 3UTR \
    --check_3p_compensatory \
    --run_mafft \
    --align_region 3utr \
    --outdir results/PTEN_mir21
```

---

## 📖 Usage Examples

### Use Gene ID for Precise Search

```bash
python pipeline_mirna_target.py \
    --gene_id 596 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com
```

### Include Predicted Transcripts

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com \
    --include_xm \
    --include_xr
```

### Custom AU-Context Window

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com \
    --window_au 50 \
    --context_window 15
```

### Custom MAFFT Parameters

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com \
    --run_mafft \
    --mafft_args "--maxiterate 1000 --localpair"
```

### Verbose Logging

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com \
    --verbose
```

---

## ⚙️ Command-Line Options

### Required Arguments

| Argument | Description |
|----------|-------------|
| `--gene` | Gene symbol (e.g., BCL2, PTEN) |
| `--mirna` | Mature miRNA sequence 5'→3' (e.g., CAGCAGCACACUGUGGUUUGU) |
| `--email` | Your email address (required by NCBI Entrez) |

**Note**: Either `--gene` or `--gene_id` must be specified.

### Search Options

| Argument | Default | Description |
|----------|---------|-------------|
| `--gene_id` | - | NCBI Gene ID for precise search (alternative to --gene) |
| `--organism` | Homo sapiens | Organism name |
| `--include_xm` | False | Include predicted model RefSeq transcripts (XM_*) |
| `--include_xr` | False | Include predicted non-coding RNAs (XR_*) |
| `--max_results` | 500 | Maximum number of transcripts to retrieve |

### Seed Detection Options

| Argument | Default | Description |
|----------|---------|-------------|
| `--regions` | all | Comma-separated regions to scan (e.g., "3UTR,CDS") |
| `--window_au` | 30 | Window size for AU% calculation (±N nucleotides) |
| `--context_window` | 10 | Window size for sequence context reporting (±N nt) |
| `--check_3p_compensatory` | False | Check for 3' compensatory/supplementary pairing |

**Regions**: Options are `5UTR`, `CDS`, `3UTR`. If not specified, all regions are scanned.

### Alignment Options

| Argument | Default | Description |
|----------|---------|-------------|
| `--run_mafft` | False | Run MAFFT multiple sequence alignment |
| `--align_region` | 3utr | Region to align (mrna, 5utr, cds, 3utr) |
| `--mafft_path` | - | Path to MAFFT executable |
| `--mafft_args` | - | Additional MAFFT arguments |

### Output Options

| Argument | Default | Description |
|----------|---------|-------------|
| `--outdir` | out | Output directory |
| `--no_timestamp` | False | Disable timestamp in output filenames |
| `--verbose` | False | Enable verbose logging (DEBUG level) |

---

## 📊 Output Files

All output files are prefixed with `{GENE}_{miRNA}_{timestamp}` (unless `--no_timestamp` is used).

### 1. FASTA Files

| File | Description |
|------|-------------|
| `*_transcripts_mrna.fasta` | Full mRNA sequences for all transcripts |
| `*_transcripts_3utr.fasta` | 3'UTR sequences only |
| `*_transcripts_5utr.fasta` | 5'UTR sequences only |
| `*_transcripts_cds.fasta` | CDS sequences only |
| `*_transcripts_*_aligned.fasta` | MAFFT alignment (if `--run_mafft`) |

### 2. CSV Files

#### `*_transcripts_meta.csv`

Metadata for each transcript:

| Column | Description |
|--------|-------------|
| accession | RefSeq accession (e.g., NM_000633.3) |
| description | Transcript description |
| organism | Source organism |
| length_mrna | Total mRNA length (bp) |
| cds_start | CDS start position (0-based) |
| cds_end | CDS end position (0-based, exclusive) |
| length_5utr | 5'UTR length (bp) |
| length_cds | CDS length (bp) |
| length_3utr | 3'UTR length (bp) |

#### `*_sites_per_hit.csv`

Detailed information for each detected site:

| Column | Description |
|--------|-------------|
| gene | Gene symbol |
| accession | RefSeq accession |
| region | Genomic region (5UTR, CDS, 3UTR) |
| seed_type | Seed type (8mer, 7mer-m8, 7mer-A1, 6mer) |
| start | Site start position (0-based) |
| end | Site end position (0-based, exclusive) |
| site_len | Site length (6, 7, or 8) |
| AU_pct_pm30 | AU percentage in ±30nt window |
| dist_to_stop | Distance to stop codon (bp) |
| context_seq | Sequence context: `lowercase[SITE]lowercase` |
| site_sequence | Actual site sequence |
| has_3p_compensatory* | 3' compensatory pairing present (if checked) |

*Only present if `--check_3p_compensatory` is used.

**Example row**:
```csv
gene,accession,region,seed_type,start,end,site_len,AU_pct_pm30,dist_to_stop,context_seq,site_sequence
BCL2,NM_000633.3,3UTR,8mer,1523,1530,8,62.5,123,agcugcauug[ACACCAA]ugcagcuauc,ACACCAA
```

#### `*_transcripts_summary.csv`

Summary statistics per transcript:

| Column | Description |
|--------|-------------|
| accession | RefSeq accession |
| description | Transcript description |
| length_mrna | Total mRNA length |
| cds_start, cds_end | CDS coordinates |
| length_5utr, length_cds, length_3utr | Region lengths |
| 5UTR_8mer, 5UTR_7mer-m8, etc. | Site counts per region and type |
| total_sites | Total number of sites |
| total_8mer | Total 8mer sites |
| total_7mer | Total 7mer sites (m8 + A1) |

### 3. BED Format

#### `*_sites.bed`

Tab-separated values for genome browser visualization:

| Column | Description |
|--------|-------------|
| chrom | Transcript accession (e.g., NM_000633.3) |
| chromStart | Site start position (0-based) |
| chromEnd | Site end position (0-based) |
| name | Site name (e.g., BCL2_8mer) |
| score | Seed strength score (8mer=1000, 7mer-m8=800, etc.) |
| region | Genomic region |
| AU_pct | AU percentage in context |

**Import to IGV**:
1. Open IGV
2. File → Load from File
3. Select the `.bed` file
4. View sites along transcripts

---

## 🔬 Seed Detection Logic

### Canonical Seed Types

The pipeline detects four canonical seed match types based on Watson-Crick base pairing between miRNA positions 2-8 and the target mRNA:

| Seed Type | miRNA Positions | Target Requirements | Priority |
|-----------|----------------|---------------------|----------|
| **8mer** | 2-8 (7 nt) | Perfect match + A at position 1 | Highest |
| **7mer-m8** | 2-8 (7 nt) | Perfect match | High |
| **7mer-A1** | 2-7 (6 nt) | Perfect match + A at position 1 | Medium |
| **6mer** | 3-8 (6 nt) | Perfect match (offset by 1) | Low |

### Seed Site Illustration

```
miRNA:    5'- N [N N N N N N N] N N N N ... -3'
Position:     1  2 3 4 5 6 7 8  9 ...
                 └─────seed─────┘

Target:   3'- ... N N N N N N N [N] ... -5'
                     └─ match ─┘  A1

8mer    = match at 2-8 + A at 1
7mer-m8 = match at 2-8
7mer-A1 = match at 2-7 + A at 1  
6mer    = match at 3-8
```

### Example: hsa-miR-497-5p

```
miRNA-497-5p: 5'- C A G C A G C A C A C U G U G G U U U G U -3'
Position:         1 2 3 4 5 6 7 8 9 ...

Seed (2-8): AGCAGCA
Reverse complement (for target scan): UGCUGCU

8mer target:  5'- ... [UGCUGCU] A ... -3'
7mer-m8:      5'- ... [UGCUGCU] N ... -3'
7mer-A1:      5'- ... [UGCUGC] A ... -3'  (positions 2-7)
6mer:         5'- ... [GCUGCU] ... -3'    (positions 3-8)
```

### 3' Compensatory Pairing

When `--check_3p_compensatory` is enabled, the pipeline checks for additional base pairing at miRNA positions 13-17 that can compensate for weaker seed matches:

```
miRNA:  5'- seed (2-8) ... [13 14 15 16 17] ... -3'
                            └─ compensatory ─┘
Target: 3'- ... [match] ... ... -5'
```

This is particularly important for:
- Sites with G:U wobbles in the seed
- Evolutionary conservation analysis
- Functional validation prediction

### AU-Rich Context

The pipeline calculates AU percentage in windows around each site (default ±30nt) because:
- AU-rich contexts enhance miRNA accessibility
- Target sites in AU-rich regions show higher efficacy
- Used for site prioritization in experimental validation

---

## ⚠️ Known Limitations

1. **NCBI Rate Limits**:
   - Without API key: 3 requests/second
   - With API key: 10 requests/second
   - The pipeline automatically respects these limits with 0.4s delays

2. **Transcript Retrieval**:
   - Only retrieves RefSeq transcripts (NM_*, optionally XM_/XR_*)
   - Does not include Ensembl or UCSC transcripts
   - Requires exact gene symbol or Gene ID

3. **Seed Detection**:
   - Only canonical Watson-Crick base pairing
   - Does not detect G:U wobbles or bulged sites
   - Does not predict site accessibility or secondary structure

4. **MAFFT Alignment**:
   - Requires manual installation
   - Large alignments (>100 sequences) may be slow
   - Windows users must specify `.bat` file path

5. **Memory Usage**:
   - Large genes with many isoforms may require significant memory
   - Consider using `--max_results` to limit transcript count

---

## 📝 NCBI Usage Guidelines

### Email Requirement

NCBI requires an email address to:
- Track usage and identify heavy users
- Contact users if there are problems
- Never used for spam or shared with third parties

### API Keys (Optional)

For higher rate limits (10 requests/second), get a free API key:

1. Create an NCBI account: [https://www.ncbi.nlm.nih.gov/account/](https://www.ncbi.nlm.nih.gov/account/)
2. Get API key from account settings
3. Set environment variable:
   ```bash
   # Windows
   set NCBI_API_KEY=your_key_here
   
   # macOS/Linux
   export NCBI_API_KEY=your_key_here
   ```

### Best Practices

- Use off-peak hours for large queries (evenings/weekends US Eastern Time)
- Use `--gene_id` when possible for more precise searches
- Don't run multiple instances simultaneously
- Cache results when possible (the pipeline saves all data)

### Terms of Use

By using this pipeline, you agree to:
- NCBI's [Terms and Conditions](https://www.ncbi.nlm.nih.gov/home/about/policies/)
- Not overwhelm NCBI servers
- Properly cite NCBI databases in publications

---

## 🧪 Testing

Run the test suite:

```bash
# Install pytest
pip install pytest

# Run tests
pytest tests/test_basic.py -v

# Run with coverage
pip install pytest-cov
pytest tests/ --cov=src --cov-report=html
```

---

## 🐛 Troubleshooting

### "No RefSeq transcripts found"

**Solutions**:
1. Check gene symbol spelling: `BCL2` not `Bcl2` or `bcl2`
2. Verify organism: Use `--organism "Mus musculus"` for mouse
3. Try Gene ID: `--gene_id 596` instead of `--gene BCL2`
4. Check NCBI Gene database directly

### "MAFFT not found"

**Solutions**:
1. Verify MAFFT installation: `mafft --version` (or `C:\mafft\mafft-win\mafft.bat --version`)
2. Add MAFFT to PATH (see installation instructions)
3. Use `--mafft_path` to specify exact location
4. Skip alignment: remove `--run_mafft` flag

### "NCBI rate limit exceeded"

**Solutions**:
1. Wait a few minutes before retrying
2. Get an NCBI API key (see above)
3. Reduce `--max_results`
4. Run during off-peak hours

### "Empty 3'UTR sequences"

**Causes**:
- Transcript lacks CDS annotation in GenBank
- Transcript is non-coding RNA
- CDS extends to end of sequence

**Solutions**:
- Check transcript manually on NCBI
- Use different transcript isoforms
- Try `--include_xm` for additional models

---

## 📚 Citation

If you use this pipeline in your research, please cite:

**miRNA Target Databases**:
- TargetScan: Agarwal V, et al. (2015) eLife 4:e05005
- miRDB: Chen Y, Wang X (2020) Nucleic Acids Res 48:D127-D131

**NCBI Resources**:
- Entrez: Sayers EW, et al. (2021) Nucleic Acids Res 49:D1
- RefSeq: O'Leary NA, et al. (2016) Nucleic Acids Res 44:D733-D745

**Tools**:
- BioPython: Cock PJ, et al. (2009) Bioinformatics 25:1422-1423
- MAFFT: Katoh K, Standley DM (2013) Mol Biol Evol 30:772-780

---

## 📄 License

This project is released under the MIT License. See LICENSE file for details.

---

## 🤝 Contributing

Contributions are welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Add tests for new features
4. Submit a pull request

---

## 📧 Contact

For questions, issues, or suggestions:
- Open an issue on GitHub
- Check existing documentation
- Review NCBI Entrez documentation

---

## 🔄 Version History

### v2.0.0 (Current)
- Enhanced Entrez queries with retry and pagination
- Added 3' compensatory pairing detection
- Improved MAFFT integration for Windows
- Added BED format output
- Comprehensive logging
- Full test suite

### v1.0.0
- Initial release
- Basic seed detection
- Simple MAFFT integration

---

**Happy analyzing! 🧬🔬**
