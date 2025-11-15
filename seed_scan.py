#!/usr/bin/env python3
"""
miRNA seed site scanning with support for canonical and compensatory pairing.
"""
from typing import List, Dict, Optional, Tuple, Set
import logging

logger = logging.getLogger(__name__)


def rc_rna(seq: str) -> str:
    """Reverse complement for RNA sequences."""
    seq = seq.upper().replace("T", "U")
    comp = str.maketrans("AUCG", "UAGC")
    return seq.translate(comp)[::-1]


def to_rna(seq: str) -> str:
    """Convert DNA/RNA sequence to RNA alphabet."""
    return seq.upper().replace("T", "U")


def to_dna(seq: str) -> str:
    """Convert RNA sequence to DNA alphabet."""
    return seq.upper().replace("U", "T")


def au_percent(seq: str) -> float:
    """Calculate AU percentage in RNA sequence."""
    if not seq:
        return 0.0
    rna_seq = to_rna(seq)
    au_count = sum(1 for nt in rna_seq if nt in ("A", "U"))
    return round(100.0 * au_count / len(rna_seq), 2)


def slice_safe(seq: str, start: int, end: int) -> str:
    """Safely slice sequence with boundary checking."""
    start = max(0, start)
    end = min(len(seq), end)
    if start >= end:
        return ""
    return seq[start:end]


def compute_seed_patterns(mirna: str) -> Dict[str, Dict]:
    """
    Compute reverse-complement patterns for canonical seed types.
    
    Args:
        mirna: Mature miRNA sequence 5'->3'
    
    Returns:
        Dictionary with seed patterns for scanning in target RNA
    """
    m = to_rna(mirna)
    
    # Seed regions (1-indexed in literature, 0-indexed here):
    # - Position 1: nucleotide opposite to A1 in target
    # - Positions 2-8: seed region (7 nucleotides)
    # - Positions 2-7: 6mer core
    
    seed7 = m[1:8]  # positions 2-8 (7 nt)
    seed6 = m[1:7]  # positions 2-7 (6 nt)
    seed6_6mer = m[2:8]  # positions 3-8 for 6mer type
    
    patterns = {
        "8mer": {
            "rc": rc_rna(seed7),
            "len": 7,
            "description": "7mer-m8 match + A at position 1 of target"
        },
        "7mer-m8": {
            "rc": rc_rna(seed7),
            "len": 7,
            "description": "Positions 2-8 match"
        },
        "7mer-A1": {
            "rc": rc_rna(seed6),
            "len": 6,
            "description": "Positions 2-7 match + A at position 1 of target"
        },
        "6mer": {
            "rc": rc_rna(seed6_6mer),
            "len": 6,
            "description": "Positions 3-8 match (offset by 1)"
        },
    }
    
    return patterns


def check_compensatory_pairing(
    mirna: str,
    target_seq: str,
    site_start: int,
    min_matches: int = 4,
) -> bool:
    """
    Check for 3' compensatory/supplementary pairing (positions 13-17 of miRNA).
    
    This compensates for seed mismatches with strong 3' pairing.
    
    Args:
        mirna: Full miRNA sequence
        target_seq: Target mRNA sequence (RNA alphabet)
        site_start: Start position of seed site in target
        min_matches: Minimum number of matches required in 3' region
    
    Returns:
        True if compensatory pairing is present
    """
    mirna_rna = to_rna(mirna)
    
    # 3' supplementary region: positions 13-17 of miRNA (0-indexed: 12-17)
    if len(mirna_rna) < 17:
        return False
    
    supp_region = mirna_rna[12:17]  # 5 nucleotides
    supp_rc = rc_rna(supp_region)
    
    # Expected position in target (approximate)
    # Seed at positions 2-8 of miRNA pairs with target
    # 3' region at 13-17 would pair ~5-11 nt downstream
    target_start = site_start + 8  # After seed region
    target_end = target_start + 5
    
    if target_end > len(target_seq):
        return False
    
    target_supp = target_seq[target_start:target_end]
    
    # Count matches
    matches = sum(1 for i in range(len(supp_rc)) if i < len(target_supp) and supp_rc[i] == target_supp[i])
    
    return matches >= min_matches


def scan_canonical_sites(
    mirna: str,
    target_seq: str,
    cds_start: Optional[int],
    cds_end: Optional[int],
    window_au: int = 30,
    context_window: int = 10,
    regions_filter: Optional[Set[str]] = None,
    check_3p_compensatory: bool = False,
) -> List[Dict]:
    """
    Scan target sequence for canonical miRNA seed sites.
    
    Args:
        mirna: Mature miRNA sequence 5'->3'
        target_seq: Target mRNA sequence (DNA or RNA alphabet)
        cds_start: CDS start position (0-based)
        cds_end: CDS end position (0-based, exclusive)
        window_au: Window size for AU% calculation (±window_au nt)
        context_window: Window size for sequence context reporting
        regions_filter: Set of regions to scan (e.g., {'3UTR', 'CDS'}). None = all regions
        check_3p_compensatory: Check for 3' compensatory pairing
    
    Returns:
        List of dictionaries with site information
    """
    target_rna = to_rna(target_seq)
    patterns = compute_seed_patterns(mirna)
    
    hits = []
    target_len = len(target_rna)
    
    # Scan for each seed type
    for i in range(target_len):
        # 8mer: 7mer-m8 + A1
        if i + 7 <= target_len:
            rc7 = patterns["8mer"]["rc"]
            if target_rna[i:i+7] == rc7:
                a1_pos = i + 7
                if a1_pos < target_len and target_rna[a1_pos] == "A":
                    site = _create_site_record(
                        seed_type="8mer",
                        start=i,
                        end=i + 7,
                        site_len=8,
                        target_rna=target_rna,
                        target_seq=target_seq,
                        cds_start=cds_start,
                        cds_end=cds_end,
                        window_au=window_au,
                        context_window=context_window,
                    )
                    if _passes_region_filter(site["region"], regions_filter):
                        hits.append(site)
        
        # 7mer-m8
        if i + 7 <= target_len:
            rc7 = patterns["7mer-m8"]["rc"]
            if target_rna[i:i+7] == rc7:
                # Check it's not already counted as 8mer
                a1_pos = i + 7
                is_8mer = a1_pos < target_len and target_rna[a1_pos] == "A"
                if not is_8mer:
                    site = _create_site_record(
                        seed_type="7mer-m8",
                        start=i,
                        end=i + 7,
                        site_len=7,
                        target_rna=target_rna,
                        target_seq=target_seq,
                        cds_start=cds_start,
                        cds_end=cds_end,
                        window_au=window_au,
                        context_window=context_window,
                    )
                    if _passes_region_filter(site["region"], regions_filter):
                        hits.append(site)
        
        # 7mer-A1
        if i + 6 <= target_len:
            rc6 = patterns["7mer-A1"]["rc"]
            if target_rna[i:i+6] == rc6:
                a1_pos = i + 6
                if a1_pos < target_len and target_rna[a1_pos] == "A":
                    # Make sure it's not 8mer
                    if i + 7 > target_len or target_rna[i:i+7] != patterns["8mer"]["rc"]:
                        site = _create_site_record(
                            seed_type="7mer-A1",
                            start=i,
                            end=i + 6,
                            site_len=7,
                            target_rna=target_rna,
                            target_seq=target_seq,
                            cds_start=cds_start,
                            cds_end=cds_end,
                            window_au=window_au,
                            context_window=context_window,
                        )
                        if _passes_region_filter(site["region"], regions_filter):
                            hits.append(site)
        
        # 6mer
        if i + 6 <= target_len:
            rc6 = patterns["6mer"]["rc"]
            if target_rna[i:i+6] == rc6:
                # Check not already counted as 7mer-A1 or 8mer
                is_7mer_a1 = (i + 6 < target_len and 
                             target_rna[i:i+6] == patterns["7mer-A1"]["rc"] and 
                             target_rna[i+6] == "A")
                is_8mer_or_7m8 = (i + 7 <= target_len and 
                                  target_rna[i:i+7] == patterns["8mer"]["rc"])
                
                if not (is_7mer_a1 or is_8mer_or_7m8):
                    site = _create_site_record(
                        seed_type="6mer",
                        start=i,
                        end=i + 6,
                        site_len=6,
                        target_rna=target_rna,
                        target_seq=target_seq,
                        cds_start=cds_start,
                        cds_end=cds_end,
                        window_au=window_au,
                        context_window=context_window,
                    )
                    if _passes_region_filter(site["region"], regions_filter):
                        hits.append(site)
    
    # Check for 3' compensatory if requested
    if check_3p_compensatory:
        for site in hits:
            site["has_3p_compensatory"] = check_compensatory_pairing(
                mirna, target_rna, site["start"]
            )
    
    # Remove duplicates based on position and prioritize by seed strength
    hits = _deduplicate_sites(hits)
    
    return hits


def _create_site_record(
    seed_type: str,
    start: int,
    end: int,
    site_len: int,
    target_rna: str,
    target_seq: str,
    cds_start: Optional[int],
    cds_end: Optional[int],
    window_au: int,
    context_window: int,
) -> Dict:
    """Create a site record with all metadata."""
    mid_pos = (start + end) // 2
    region = _classify_region(mid_pos, cds_start, cds_end)
    
    # AU-rich context
    left = slice_safe(target_seq, start - window_au, start)
    right = slice_safe(target_seq, end, end + window_au)
    au_context = to_rna(left + right)
    au_pct = au_percent(au_context) if au_context else 0.0
    
    # Distance to stop codon
    dist_to_stop = None
    if cds_end is not None:
        dist_to_stop = max(0, start - cds_end)
    
    # Sequence context for reporting
    context_left = slice_safe(target_rna, start - context_window, start)
    context_right = slice_safe(target_rna, end, end + context_window)
    site_seq = target_rna[start:end]
    context_seq = f"{context_left.lower()}[{site_seq.upper()}]{context_right.lower()}"
    
    return {
        "seed_type": seed_type,
        "start": start,
        "end": end,
        "site_len": site_len,
        "region": region,
        "AU_pct_pm30": au_pct,
        "dist_to_stop": dist_to_stop,
        "context_seq": context_seq,
        "site_sequence": site_seq,
    }


def _classify_region(
    position: int,
    cds_start: Optional[int],
    cds_end: Optional[int]
) -> str:
    """Classify genomic region based on CDS coordinates."""
    if cds_start is None or cds_end is None:
        return "unknown"
    
    if position < cds_start:
        return "5UTR"
    elif position < cds_end:
        return "CDS"
    else:
        return "3UTR"


def _passes_region_filter(region: str, regions_filter: Optional[Set[str]]) -> bool:
    """Check if region passes the filter."""
    if regions_filter is None:
        return True
    return region in regions_filter


def _deduplicate_sites(sites: List[Dict]) -> List[Dict]:
    """
    Remove duplicate sites at the same position, keeping highest priority seed type.
    Priority: 8mer > 7mer-m8 > 7mer-A1 > 6mer
    """
    priority = {"8mer": 0, "7mer-m8": 1, "7mer-A1": 2, "6mer": 3}
    
    # Sort by position, then by priority
    sites.sort(key=lambda s: (s["start"], s["end"], priority.get(s["seed_type"], 99)))
    
    # Keep only unique positions
    seen_positions = set()
    unique_sites = []
    
    for site in sites:
        pos_key = (site["start"], site["end"])
        if pos_key not in seen_positions:
            seen_positions.add(pos_key)
            unique_sites.append(site)
    
    return unique_sites


def extract_region_sequence(
    seq: str,
    region: str,
    cds_start: Optional[int],
    cds_end: Optional[int]
) -> str:
    """
    Extract specific region from mRNA sequence.
    
    Args:
        seq: Full mRNA sequence
        region: Region to extract ('5UTR', 'CDS', '3UTR')
        cds_start: CDS start coordinate
        cds_end: CDS end coordinate
    
    Returns:
        Sequence of the specified region
    """
    if cds_start is None or cds_end is None:
        if region == "3UTR":
            return ""  # Can't extract without CDS info
        return seq  # Return full sequence
    
    if region == "5UTR":
        return seq[:cds_start]
    elif region == "CDS":
        return seq[cds_start:cds_end]
    elif region == "3UTR":
        return seq[cds_end:]
    else:
        return seq
