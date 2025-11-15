#!/usr/bin/env python3
"""
Enhanced BioPython miRNA Target Pipeline

Comprehensive analysis of miRNA target sites across RefSeq transcripts with:
- Robust Entrez queries with retry and pagination
- Canonical seed site detection (8mer, 7mer-m8, 7mer-A1, 6mer)
- Optional 3' compensatory pairing detection
- MAFFT alignment with cross-platform support
- Rich CSV outputs with AU-context and sequence context
- BED/GFF format export for genome browsers

Author: Enhanced version
Date: 2025
Requirements:
    - Python 3.9+
    - biopython
    - pandas
    - MAFFT (optional, for alignment)
"""

import sys
import argparse
import logging
from pathlib import Path
from datetime import datetime
from typing import List, Dict, Optional, Set
from collections import Counter

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

# Import our custom modules
sys.path.insert(0, str(Path(__file__).parent / "src"))
from entrez_utils import (
    search_refseq_mrna_accessions,
    fetch_genbank_record,
    get_cds_bounds,
    get_gene_info,
)
from seed_scan import (
    scan_canonical_sites,
    extract_region_sequence,
    to_rna,
    to_dna,
)
from align import run_mafft, validate_alignment


# ============================================================================
# Logging Setup
# ============================================================================

def setup_logging(verbose: bool = False):
    """Configure logging with appropriate level."""
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )


logger = logging.getLogger(__name__)


# ============================================================================
# Output Utilities
# ============================================================================

def generate_output_prefix(gene: str, mirna: str, timestamp: bool = True) -> str:
    """Generate consistent output file prefix."""
    # Clean mirna sequence for filename
    mirna_short = mirna[:15] if len(mirna) > 15 else mirna
    prefix = f"{gene}_{mirna_short}"
    
    if timestamp:
        date_str = datetime.now().strftime("%Y%m%d_%H%M%S")
        prefix = f"{prefix}_{date_str}"
    
    return prefix


def write_fasta(records: List[Dict], output_path: Path, description_key: str = "description"):
    """Write sequences to FASTA file."""
    with open(output_path, 'w') as f:
        for rec in records:
            header = f"{rec['accession']} {rec.get(description_key, '')}"
            seq = rec['sequence']
            f.write(f">{header}\n{seq}\n")
    logger.info(f"Wrote {len(records)} sequences to {output_path}")


def write_bed_format(sites_df: pd.DataFrame, output_path: Path, gene: str):
    """
    Write sites in BED-like TSV format for genome browsers.
    
    BED format: chrom, chromStart, chromEnd, name, score, strand, ...
    Here we use: accession, start, end, seed_type, score, region, ...
    """
    if sites_df.empty:
        logger.warning("No sites to write in BED format")
        return
    
    bed_data = []
    for _, row in sites_df.iterrows():
        bed_data.append({
            'chrom': row['accession'],
            'chromStart': row['start'],
            'chromEnd': row['end'],
            'name': f"{gene}_{row['seed_type']}",
            'score': _seed_type_score(row['seed_type']),
            'region': row['region'],
            'AU_pct': row.get('AU_pct_pm30', 0),
        })
    
    bed_df = pd.DataFrame(bed_data)
    bed_df.to_csv(output_path, sep='\t', index=False)
    logger.info(f"Wrote BED format to {output_path}")


def _seed_type_score(seed_type: str) -> int:
    """Assign score for BED format based on seed strength."""
    scores = {"8mer": 1000, "7mer-m8": 800, "7mer-A1": 600, "6mer": 400}
    return scores.get(seed_type, 100)


# ============================================================================
# Main Pipeline
# ============================================================================

def run_pipeline(args):
    """Execute the complete miRNA target analysis pipeline."""
    
    # Setup
    setup_logging(args.verbose)
    logger.info("=" * 80)
    logger.info("miRNA Target Analysis Pipeline - Enhanced Version")
    logger.info("=" * 80)
    logger.info(f"Gene: {args.gene}")
    logger.info(f"miRNA: {args.mirna}")
    logger.info(f"Organism: {args.organism}")
    logger.info(f"Output directory: {args.outdir}")
    
    # Create output directory
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    
    # Generate output prefix
    prefix = generate_output_prefix(
        args.gene, 
        args.mirna, 
        timestamp=not args.no_timestamp
    )
    
    # ========================================================================
    # Step 1: Search for RefSeq transcripts
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("STEP 1: Searching for RefSeq transcripts")
    logger.info("=" * 80)
    
    accessions = search_refseq_mrna_accessions(
        gene=args.gene,
        email=args.email,
        organism=args.organism,
        gene_id=args.gene_id,
        include_xm=args.include_xm,
        include_xr=args.include_xr,
        retmax=args.max_results,
    )
    
    if not accessions:
        logger.error(f"No RefSeq transcripts found for {args.gene}")
        logger.error("Try checking:")
        logger.error("  - Gene symbol spelling")
        logger.error("  - Organism name")
        logger.error("  - Using --gene_id for more precise search")
        sys.exit(1)
    
    logger.info(f"Found {len(accessions)} transcript(s): {', '.join(accessions)}")
    
    # ========================================================================
    # Step 2: Fetch GenBank records and extract sequences
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("STEP 2: Fetching GenBank records")
    logger.info("=" * 80)
    
    transcript_data = []
    
    for acc in accessions:
        logger.info(f"Fetching {acc}...")
        
        try:
            record = fetch_genbank_record(acc, args.email)
            
            # Get metadata
            cds_start, cds_end = get_cds_bounds(record)
            gene_info = get_gene_info(record)
            
            seq_dna = str(record.seq).upper()
            
            # Extract regions
            if cds_start is not None and cds_end is not None:
                utr5_seq = seq_dna[:cds_start] if cds_start > 0 else ""
                cds_seq = seq_dna[cds_start:cds_end]
                utr3_seq = seq_dna[cds_end:] if cds_end < len(seq_dna) else ""
            else:
                logger.warning(f"No CDS annotation for {acc}")
                utr5_seq = ""
                cds_seq = ""
                utr3_seq = ""
            
            transcript_data.append({
                'accession': acc,
                'description': record.description,
                'organism': gene_info.get('organism', args.organism),
                'sequence': seq_dna,
                'length_mrna': len(seq_dna),
                'cds_start': cds_start,
                'cds_end': cds_end,
                'length_5utr': len(utr5_seq),
                'length_cds': len(cds_seq),
                'length_3utr': len(utr3_seq),
                'utr5_seq': utr5_seq,
                'cds_seq': cds_seq,
                'utr3_seq': utr3_seq,
            })
            
        except Exception as e:
            logger.error(f"Failed to fetch {acc}: {e}")
            continue
    
    if not transcript_data:
        logger.error("No transcripts were successfully fetched")
        sys.exit(1)
    
    logger.info(f"Successfully fetched {len(transcript_data)} transcript(s)")
    
    # ========================================================================
    # Step 3: Write FASTA files
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("STEP 3: Writing FASTA files")
    logger.info("=" * 80)
    
    # Full mRNA
    mrna_fasta = outdir / f"{prefix}_transcripts_mrna.fasta"
    write_fasta(transcript_data, mrna_fasta)
    
    # 3' UTR
    utr3_records = [
        {
            'accession': t['accession'],
            'description': t['description'],
            'sequence': t['utr3_seq']
        }
        for t in transcript_data if t['utr3_seq']
    ]
    
    if utr3_records:
        utr3_fasta = outdir / f"{prefix}_transcripts_3utr.fasta"
        write_fasta(utr3_records, utr3_fasta)
    else:
        logger.warning("No 3'UTR sequences to write")
        utr3_fasta = None
    
    # 5' UTR
    utr5_records = [
        {
            'accession': t['accession'],
            'description': t['description'],
            'sequence': t['utr5_seq']
        }
        for t in transcript_data if t['utr5_seq']
    ]
    
    if utr5_records:
        utr5_fasta = outdir / f"{prefix}_transcripts_5utr.fasta"
        write_fasta(utr5_records, utr5_fasta)
    
    # CDS
    cds_records = [
        {
            'accession': t['accession'],
            'description': t['description'],
            'sequence': t['cds_seq']
        }
        for t in transcript_data if t['cds_seq']
    ]
    
    if cds_records:
        cds_fasta = outdir / f"{prefix}_transcripts_cds.fasta"
        write_fasta(cds_records, cds_fasta)
    
    # ========================================================================
    # Step 4: MAFFT alignment (optional)
    # ========================================================================
    if args.run_mafft:
        logger.info("\n" + "=" * 80)
        logger.info("STEP 4: Running MAFFT alignment")
        logger.info("=" * 80)
        
        align_input = None
        align_output = None
        
        if args.align_region == "3utr" and utr3_fasta:
            align_input = utr3_fasta
            align_output = outdir / f"{prefix}_transcripts_3utr_aligned.fasta"
        elif args.align_region == "5utr" and utr5_records:
            align_input = outdir / f"{prefix}_transcripts_5utr.fasta"
            align_output = outdir / f"{prefix}_transcripts_5utr_aligned.fasta"
        elif args.align_region == "cds" and cds_records:
            align_input = outdir / f"{prefix}_transcripts_cds.fasta"
            align_output = outdir / f"{prefix}_transcripts_cds_aligned.fasta"
        elif args.align_region == "mrna":
            align_input = mrna_fasta
            align_output = outdir / f"{prefix}_transcripts_mrna_aligned.fasta"
        
        if align_input and align_output:
            # Parse mafft_args if provided
            mafft_args = None
            if args.mafft_args:
                mafft_args = args.mafft_args.strip().split()
            
            success = run_mafft(
                input_fasta=align_input,
                output_fasta=align_output,
                mafft_path=args.mafft_path,
                mafft_args=mafft_args,
            )
            
            if success and validate_alignment(align_output):
                logger.info(f"Alignment successful: {align_output}")
            elif success:
                logger.warning("Alignment completed but validation failed")
            else:
                logger.error("Alignment failed")
        else:
            logger.warning(f"No sequences available for {args.align_region} alignment")
    
    # ========================================================================
    # Step 5: Scan for seed sites
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("STEP 5: Scanning for miRNA seed sites")
    logger.info("=" * 80)
    logger.info(f"Seed types: 8mer, 7mer-m8, 7mer-A1, 6mer")
    logger.info(f"AU-context window: ±{args.window_au} nt")
    logger.info(f"Sequence context: ±{args.context_window} nt")
    
    if args.regions:
        regions_filter = set(args.regions.split(','))
        logger.info(f"Region filter: {regions_filter}")
    else:
        regions_filter = None
        logger.info("Scanning all regions")
    
    all_sites = []
    site_counter = Counter()
    
    for transcript in transcript_data:
        acc = transcript['accession']
        logger.debug(f"Scanning {acc}...")
        
        sites = scan_canonical_sites(
            mirna=args.mirna,
            target_seq=transcript['sequence'],
            cds_start=transcript['cds_start'],
            cds_end=transcript['cds_end'],
            window_au=args.window_au,
            context_window=args.context_window,
            regions_filter=regions_filter,
            check_3p_compensatory=args.check_3p_compensatory,
        )
        
        for site in sites:
            site['gene'] = args.gene
            site['accession'] = acc
            all_sites.append(site)
            
            # Count for summary
            key = (acc, site['seed_type'], site['region'])
            site_counter[key] += 1
    
    logger.info(f"Found {len(all_sites)} total seed sites across {len(transcript_data)} transcripts")
    
    # ========================================================================
    # Step 6: Write output files
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("STEP 6: Writing output files")
    logger.info("=" * 80)
    
    # Transcript metadata
    meta_df = pd.DataFrame([
        {
            'accession': t['accession'],
            'description': t['description'],
            'organism': t['organism'],
            'length_mrna': t['length_mrna'],
            'cds_start': t['cds_start'],
            'cds_end': t['cds_end'],
            'length_5utr': t['length_5utr'],
            'length_cds': t['length_cds'],
            'length_3utr': t['length_3utr'],
        }
        for t in transcript_data
    ])
    
    meta_file = outdir / f"{prefix}_transcripts_meta.csv"
    meta_df.to_csv(meta_file, index=False)
    logger.info(f"Wrote metadata: {meta_file}")
    
    # Sites per hit
    if all_sites:
        sites_df = pd.DataFrame(all_sites)
        
        # Reorder columns
        col_order = [
            'gene', 'accession', 'region', 'seed_type',
            'start', 'end', 'site_len',
            'AU_pct_pm30', 'dist_to_stop',
            'context_seq', 'site_sequence'
        ]
        
        if args.check_3p_compensatory and 'has_3p_compensatory' in sites_df.columns:
            col_order.append('has_3p_compensatory')
        
        # Only include columns that exist
        col_order = [c for c in col_order if c in sites_df.columns]
        sites_df = sites_df[col_order]
        
        # Sort
        sites_df = sites_df.sort_values(['accession', 'region', 'start'])
        
        # Write CSV
        sites_file = outdir / f"{prefix}_sites_per_hit.csv"
        sites_df.to_csv(sites_file, index=False)
        logger.info(f"Wrote sites: {sites_file} ({len(sites_df)} sites)")
        
        # Write BED format
        bed_file = outdir / f"{prefix}_sites.bed"
        write_bed_format(sites_df, bed_file, args.gene)
        
    else:
        logger.warning("No sites found - skipping sites output files")
        sites_df = pd.DataFrame()
    
    # Transcript summary
    summary_rows = []
    
    for transcript in transcript_data:
        acc = transcript['accession']
        row = {'accession': acc}
        
        # Count sites by type and region
        for region in ['5UTR', 'CDS', '3UTR', 'unknown']:
            for seed_type in ['8mer', '7mer-m8', '7mer-A1', '6mer']:
                key = (acc, seed_type, region)
                count = site_counter.get(key, 0)
                row[f"{region}_{seed_type}"] = count
        
        # Total counts
        row['total_sites'] = sum(1 for s in all_sites if s['accession'] == acc)
        row['total_8mer'] = sum(1 for s in all_sites if s['accession'] == acc and s['seed_type'] == '8mer')
        row['total_7mer'] = sum(1 for s in all_sites if s['accession'] == acc and s['seed_type'] in ['7mer-m8', '7mer-A1'])
        
        summary_rows.append(row)
    
    summary_df = pd.DataFrame(summary_rows)
    
    # Merge with metadata
    final_summary = pd.merge(meta_df, summary_df, on='accession', how='left')
    final_summary = final_summary.fillna(0)
    
    # Convert count columns to int
    count_cols = [c for c in final_summary.columns if c not in ['accession', 'description', 'organism']]
    for col in count_cols:
        if final_summary[col].dtype == 'float':
            final_summary[col] = final_summary[col].astype(int)
    
    summary_file = outdir / f"{prefix}_transcripts_summary.csv"
    final_summary.to_csv(summary_file, index=False)
    logger.info(f"Wrote summary: {summary_file}")
    
    # ========================================================================
    # Final Summary
    # ========================================================================
    logger.info("\n" + "=" * 80)
    logger.info("ANALYSIS COMPLETE")
    logger.info("=" * 80)
    logger.info(f"Gene: {args.gene}")
    logger.info(f"miRNA: {args.mirna}")
    logger.info(f"Transcripts analyzed: {len(transcript_data)}")
    logger.info(f"Total seed sites found: {len(all_sites)}")
    
    if all_sites:
        seed_type_counts = Counter(s['seed_type'] for s in all_sites)
        logger.info("Sites by type:")
        for seed_type in ['8mer', '7mer-m8', '7mer-A1', '6mer']:
            count = seed_type_counts.get(seed_type, 0)
            logger.info(f"  {seed_type}: {count}")
        
        region_counts = Counter(s['region'] for s in all_sites)
        logger.info("Sites by region:")
        for region in ['5UTR', 'CDS', '3UTR', 'unknown']:
            count = region_counts.get(region, 0)
            logger.info(f"  {region}: {count}")
    
    logger.info(f"\nOutput files written to: {outdir}")
    logger.info("\nNext steps:")
    logger.info("  1. Review sites_per_hit.csv for detailed site information")
    logger.info("  2. Check transcripts_summary.csv for site counts per transcript")
    logger.info("  3. Import .bed file into IGV/UCSC Genome Browser for visualization")
    if args.run_mafft:
        logger.info("  4. Examine alignment to identify conserved vs. isoform-specific sites")


# ============================================================================
# Command-line Interface
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Enhanced miRNA target analysis pipeline with robust Entrez queries and comprehensive seed detection",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage for BCL2 and miR-497-5p
  python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU --email you@example.com
  
  # With MAFFT alignment and all features
  python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU \\
      --email you@example.com --run_mafft --mafft_path "C:\\mafft\\mafft-win\\mafft.bat" \\
      --check_3p_compensatory --regions 3UTR --outdir results
  
  # Using Gene ID for precise search
  python pipeline_mirna_target.py --gene_id 596 --mirna CAGCAGCACACUGUGGUUUGU --email you@example.com
  
  # Include predicted transcripts (XM_)
  python pipeline_mirna_target.py --gene BCL2 --mirna CAGCAGCACACUGUGGUUUGU \\
      --email you@example.com --include_xm

For more information, see README.md
        """
    )
    
    # Required arguments
    required = parser.add_argument_group('required arguments')
    required.add_argument(
        '--gene',
        help='Gene symbol (e.g., BCL2, PTEN). Use --gene_id for more precise search.'
    )
    required.add_argument(
        '--mirna',
        required=True,
        help="Mature miRNA sequence 5'->3' (e.g., CAGCAGCACACUGUGGUUUGU)"
    )
    required.add_argument(
        '--email',
        required=True,
        help='Your email address (required by NCBI Entrez)'
    )
    
    # Search options
    search = parser.add_argument_group('search options')
    search.add_argument(
        '--gene_id',
        help='NCBI Gene ID for precise search (alternative to --gene)'
    )
    search.add_argument(
        '--organism',
        default='Homo sapiens',
        help='Organism name (default: Homo sapiens)'
    )
    search.add_argument(
        '--include_xm',
        action='store_true',
        help='Include predicted model RefSeq transcripts (XM_*)'
    )
    search.add_argument(
        '--include_xr',
        action='store_true',
        help='Include predicted non-coding RNAs (XR_*)'
    )
    search.add_argument(
        '--max_results',
        type=int,
        default=500,
        help='Maximum number of transcripts to retrieve (default: 500)'
    )
    
    # Seed detection options
    seed = parser.add_argument_group('seed detection options')
    seed.add_argument(
        '--regions',
        help='Comma-separated regions to scan (e.g., "3UTR,CDS"). Options: 5UTR, CDS, 3UTR'
    )
    seed.add_argument(
        '--window_au',
        type=int,
        default=30,
        help='Window size for AU%% calculation (±N nucleotides, default: 30)'
    )
    seed.add_argument(
        '--context_window',
        type=int,
        default=10,
        help='Window size for sequence context reporting (±N nucleotides, default: 10)'
    )
    seed.add_argument(
        '--check_3p_compensatory',
        action='store_true',
        help='Check for 3\' compensatory/supplementary pairing (positions 13-17)'
    )
    
    # Alignment options
    alignment = parser.add_argument_group('alignment options')
    alignment.add_argument(
        '--run_mafft',
        action='store_true',
        help='Run MAFFT multiple sequence alignment'
    )
    alignment.add_argument(
        '--align_region',
        choices=['mrna', '5utr', 'cds', '3utr'],
        default='3utr',
        help='Region to align (default: 3utr)'
    )
    alignment.add_argument(
        '--mafft_path',
        help='Path to MAFFT executable (e.g., "C:\\mafft\\mafft-win\\mafft.bat")'
    )
    alignment.add_argument(
        '--mafft_args',
        help='Additional MAFFT arguments (e.g., "--maxiterate 1000 --localpair")'
    )
    
    # Output options
    output = parser.add_argument_group('output options')
    output.add_argument(
        '--outdir',
        default='out',
        help='Output directory (default: out)'
    )
    output.add_argument(
        '--no_timestamp',
        action='store_true',
        help='Disable timestamp in output filenames'
    )
    output.add_argument(
        '--verbose',
        action='store_true',
        help='Enable verbose logging (DEBUG level)'
    )
    
    args = parser.parse_args()
    
    # Validate arguments
    if not args.gene and not args.gene_id:
        parser.error('Either --gene or --gene_id must be specified')
    
    # Run pipeline
    try:
        run_pipeline(args)
    except KeyboardInterrupt:
        logger.error("\nInterrupted by user")
        sys.exit(1)
    except Exception as e:
        logger.error(f"Pipeline failed: {e}", exc_info=True)
        sys.exit(1)


if __name__ == '__main__':
    main()
