# 🚀 Quick Start Guide

Get up and running with the miRNA Target Pipeline in 5 minutes!

## Installation (One-Time Setup)

```bash
# 1. Install Python dependencies
pip install -r requirements.txt

# 2. (Optional) Install MAFFT for alignment
# Windows: Download from https://mafft.cbrc.jp/alignment/software/windows.html
# Mac: brew install mafft
# Linux: sudo apt-get install mafft
```

## Basic Usage

### Minimal Command

```bash
python pipeline_mirna_target.py \
    --gene BCL2 \
    --mirna CAGCAGCACACUGUGGUUUGU \
    --email your.email@example.com
```

**Output**: Results in `out/` directory

### With Alignment (Recommended)

```bash
# Windows
python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU --email your.email@example.com --run_mafft --mafft_path "C:\mafft\mafft-win\mafft.bat"

# Mac/Linux
python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU --email your.email@example.com --run_mafft
```

## Understanding Output

After running, you'll find in `out/`:

| File | What It Contains |
|------|------------------|
| `*_sites_per_hit.csv` | ⭐ **Main results**: All detected miRNA binding sites |
| `*_transcripts_summary.csv` | Summary: Site counts per transcript |
| `*_transcripts_meta.csv` | Metadata: Transcript lengths, CDS coordinates |
| `*_transcripts_mrna.fasta` | Full mRNA sequences |
| `*_transcripts_3utr.fasta` | 3'UTR sequences only |
| `*_sites.bed` | For genome browser (IGV) |

### Quick Analysis

Open `*_sites_per_hit.csv` in Excel/LibreOffice:

```csv
gene,accession,region,seed_type,start,end,AU_pct_pm30,dist_to_stop,context_seq
BCL2,NM_000633.3,3UTR,8mer,1523,1530,62.5,123,agcugcauug[ACACCAA]ugcagcu
```

**Key columns**:
- `seed_type`: 8mer (strongest) > 7mer-m8 > 7mer-A1 > 6mer (weakest)
- `region`: 5UTR, CDS, or 3UTR
- `AU_pct_pm30`: Higher = better accessibility (typically 40-70%)
- `context_seq`: `lowercase[SITE]lowercase` shows ±10nt context

## Common miRNA Sequences

```bash
# hsa-miR-497-5p (targets BCL2)
--mirna CAGCAGCACACUGUGGUUUGU

# hsa-miR-21-5p (targets PTEN, PDCD4)
--mirna UAGCUUAUCAGACUGAUGUUGA

# hsa-miR-34a-5p (targets BCL2, MYC)
--mirna UGGCAGUGUCUUAGCUGGUUGU

# hsa-miR-155-5p (targets TP53INP1)
--mirna UUAAUGCUAAUCGUGAUAGGGGU
```

## Next Steps

1. **View Results**: Open CSV files in Excel/spreadsheet software
2. **Visualize**: Import `.bed` file into IGV for genomic view
3. **Align**: Compare isoforms using `*_aligned.fasta` (if you ran `--run_mafft`)
4. **Filter**: Use `--regions 3UTR` to scan only 3'UTR
5. **Advanced**: Add `--check_3p_compensatory` for compensatory pairing

## Troubleshooting

### "No transcripts found"
- ✅ Check gene name spelling: `BCL2` not `Bcl2`
- ✅ Try `--gene_id 596` instead of `--gene BCL2`

### "MAFFT not found"
- ✅ Use `--mafft_path` to specify location
- ✅ Or skip alignment: remove `--run_mafft`

### "Rate limit exceeded"
- ✅ Wait 1-2 minutes and retry
- ✅ Get free NCBI API key for faster access

## Full Documentation

See [README.md](README.md) for:
- Detailed installation instructions
- All command-line options
- Output file formats
- Seed detection methodology
- NCBI guidelines

## Examples

See [examples/run_examples.py](examples/run_examples.py) for 7 real-world usage scenarios.

---

**Need help?** Check [README.md](README.md) or open an issue on GitHub.
