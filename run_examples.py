#!/usr/bin/env python3
"""
Example scripts for running the miRNA target pipeline.

These commands demonstrate typical use cases.
Copy and modify for your needs.
"""

# Example 1: Basic analysis of BCL2 with miR-497-5p
EXAMPLE_1_BASIC = """
python pipeline_mirna_target.py \\
    --gene BCL2 \\
    --mirna CAGCAGCACACUGUGGUUUGU \\
    --email your.email@example.com \\
    --outdir results/BCL2_mir497_basic
"""

# Example 2: BCL2 with alignment (Windows)
EXAMPLE_2_WINDOWS = """
python pipeline_mirna_target.py ^
    --gene BCL2 ^
    --mirna CAGCAGCACACUGUGGUUUGU ^
    --email your.email@example.com ^
    --run_mafft ^
    --mafft_path "C:\\mafft\\mafft-win\\mafft.bat" ^
    --align_region 3utr ^
    --outdir results/BCL2_mir497_aligned
"""

# Example 3: PTEN with miR-21-5p, 3'UTR only, with compensatory pairing
EXAMPLE_3_ADVANCED = """
python pipeline_mirna_target.py \\
    --gene PTEN \\
    --mirna UAGCUUAUCAGACUGAUGUUGA \\
    --email your.email@example.com \\
    --regions 3UTR \\
    --check_3p_compensatory \\
    --window_au 50 \\
    --run_mafft \\
    --mafft_args "--maxiterate 1000 --localpair" \\
    --outdir results/PTEN_mir21_advanced \\
    --verbose
"""

# Example 4: Using Gene ID for precise search
EXAMPLE_4_GENE_ID = """
python pipeline_mirna_target.py \\
    --gene_id 596 \\
    --mirna CAGCAGCACACUGUGGUUUGU \\
    --email your.email@example.com \\
    --outdir results/BCL2_by_geneid
"""

# Example 5: Include predicted transcripts
EXAMPLE_5_PREDICTED = """
python pipeline_mirna_target.py \\
    --gene TP53 \\
    --mirna UAAAGUGCUAACAGAUGGCUGU \\
    --email your.email@example.com \\
    --include_xm \\
    --include_xr \\
    --max_results 1000 \\
    --outdir results/TP53_all_transcripts
"""

# Example 6: Multiple miRNAs (requires running separately)
EXAMPLE_6_BATCH = """
# Create a shell script for batch processing
# bash version (save as run_batch.sh):

#!/bin/bash
GENE="BCL2"
EMAIL="your.email@example.com"
OUTDIR="results/BCL2_multiple_mirnas"

# miR-497-5p
python pipeline_mirna_target.py --gene $GENE --mirna CAGCAGCACACUGUGGUUUGU --email $EMAIL --outdir $OUTDIR/mir497

# miR-195-5p (same seed as miR-497)  
python pipeline_mirna_target.py --gene $GENE --mirna UAGCAGCACACAGAAAUAUUGGC --email $EMAIL --outdir $OUTDIR/mir195

# miR-34a-5p
python pipeline_mirna_target.py --gene $GENE --mirna UGGCAGUGUCUUAGCUGGUUGU --email $EMAIL --outdir $OUTDIR/mir34a
"""

# Example 7: CDS and 3'UTR scanning only
EXAMPLE_7_REGIONS = """
python pipeline_mirna_target.py \\
    --gene BCL2 \\
    --mirna CAGCAGCACACUGUGGUUUGU \\
    --email your.email@example.com \\
    --regions CDS,3UTR \\
    --outdir results/BCL2_cds_3utr_only
"""

if __name__ == "__main__":
    print("=" * 80)
    print("miRNA Target Pipeline - Example Commands")
    print("=" * 80)
    
    examples = [
        ("Basic Analysis", EXAMPLE_1_BASIC),
        ("Windows with MAFFT", EXAMPLE_2_WINDOWS),
        ("Advanced with Compensatory", EXAMPLE_3_ADVANCED),
        ("Using Gene ID", EXAMPLE_4_GENE_ID),
        ("Include Predicted Transcripts", EXAMPLE_5_PREDICTED),
        ("Batch Processing", EXAMPLE_6_BATCH),
        ("Region Filtering", EXAMPLE_7_REGIONS),
    ]
    
    for i, (title, cmd) in enumerate(examples, 1):
        print(f"\n{'=' * 80}")
        print(f"Example {i}: {title}")
        print('=' * 80)
        print(cmd.strip())
    
    print("\n" + "=" * 80)
    print("Copy and modify these commands for your analysis!")
    print("=" * 80)
