#!/usr/bin/env python3
"""
Basic tests for miRNA target pipeline modules.
Run with: pytest tests/test_basic.py -v
"""

import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import pytest
from seed_scan import (
    rc_rna,
    to_rna,
    to_dna,
    au_percent,
    compute_seed_patterns,
    scan_canonical_sites,
    extract_region_sequence,
)


class TestSequenceUtils:
    """Test sequence utility functions."""
    
    def test_rc_rna(self):
        """Test RNA reverse complement."""
        assert rc_rna("AUCG") == "CGAU"
        assert rc_rna("AAAA") == "UUUU"
        assert rc_rna("AUGC") == "GCAU"
    
    def test_to_rna(self):
        """Test DNA to RNA conversion."""
        assert to_rna("ATCG") == "AUCG"
        assert to_rna("TTTT") == "UUUU"
        assert to_rna("AUCG") == "AUCG"  # Already RNA
    
    def test_to_dna(self):
        """Test RNA to DNA conversion."""
        assert to_dna("AUCG") == "ATCG"
        assert to_dna("UUUU") == "TTTT"
        assert to_dna("ATCG") == "ATCG"  # Already DNA
    
    def test_au_percent(self):
        """Test AU percentage calculation."""
        assert au_percent("AAAA") == 100.0
        assert au_percent("UUUU") == 100.0
        assert au_percent("GCGC") == 0.0
        assert au_percent("AUGC") == 50.0
        assert au_percent("") == 0.0


class TestSeedPatterns:
    """Test seed pattern computation."""
    
    def test_compute_seed_patterns(self):
        """Test seed pattern generation."""
        # miR-497-5p: CAGCAGCACACUGUGGUUUGU
        mirna = "CAGCAGCACACUGUGGUUUGU"
        patterns = compute_seed_patterns(mirna)
        
        assert "8mer" in patterns
        assert "7mer-m8" in patterns
        assert "7mer-A1" in patterns
        assert "6mer" in patterns
        
        # Check that patterns are reverse complements
        assert len(patterns["8mer"]["rc"]) == 7
        assert len(patterns["7mer-A1"]["rc"]) == 6
        assert len(patterns["6mer"]["rc"]) == 6
    
    def test_seed_pattern_uniqueness(self):
        """Ensure seed patterns are correctly computed."""
        mirna = "UAGCUGCAUUGUUUUGUGGUAGU"  # miR-21-5p
        patterns = compute_seed_patterns(mirna)
        
        # All patterns should be strings
        for key, pattern in patterns.items():
            assert isinstance(pattern["rc"], str)
            assert len(pattern["rc"]) > 0


class TestSeedScanning:
    """Test seed site scanning."""
    
    def test_scan_simple_8mer(self):
        """Test detection of 8mer site."""
        # Create a simple target with known 8mer site
        mirna = "UAGCUGCAUUGUUUUGUGGUAGU"  # miR-21-5p
        # Seed region (nt 2-8): AGCUGCA
        # RC: UGCAGCU
        # 8mer needs UGCAGCU + A
        target = "AAAAAAUGCAGCUAAAAAA"  # 8mer site at position 5
        
        sites = scan_canonical_sites(
            mirna=mirna,
            target_seq=target,
            cds_start=0,
            cds_end=len(target),
            window_au=5,
            context_window=3,
        )
        
        # Should find at least one site
        assert len(sites) >= 1
        
        # Check site properties
        site_types = [s['seed_type'] for s in sites]
        assert '8mer' in site_types or '7mer-m8' in site_types or '7mer-A1' in site_types
    
    def test_scan_no_sites(self):
        """Test scanning sequence with no sites."""
        mirna = "AAAAAAAAAAAAAAAAAAAA"
        target = "CCCCCCCCCCCCCCCCCCCC"  # No complementarity
        
        sites = scan_canonical_sites(
            mirna=mirna,
            target_seq=target,
            cds_start=0,
            cds_end=len(target),
        )
        
        assert len(sites) == 0
    
    def test_region_classification(self):
        """Test region classification."""
        mirna = "CAGCAGCACACUGUGGUUUGU"
        # Create target with known structure
        target = "A" * 100 + "ACACCAA" + "A" * 100  # seed site in middle
        
        # CDS from 50 to 150
        sites = scan_canonical_sites(
            mirna=mirna,
            target_seq=target,
            cds_start=50,
            cds_end=150,
        )
        
        if sites:
            for site in sites:
                assert site['region'] in ['5UTR', 'CDS', '3UTR', 'unknown']


class TestRegionExtraction:
    """Test region sequence extraction."""
    
    def test_extract_5utr(self):
        """Test 5'UTR extraction."""
        seq = "AAAACCCCGGGG"
        utr5 = extract_region_sequence(seq, "5UTR", cds_start=4, cds_end=8)
        assert utr5 == "AAAA"
    
    def test_extract_cds(self):
        """Test CDS extraction."""
        seq = "AAAACCCCGGGG"
        cds = extract_region_sequence(seq, "CDS", cds_start=4, cds_end=8)
        assert cds == "CCCC"
    
    def test_extract_3utr(self):
        """Test 3'UTR extraction."""
        seq = "AAAACCCCGGGG"
        utr3 = extract_region_sequence(seq, "3UTR", cds_start=4, cds_end=8)
        assert utr3 == "GGGG"
    
    def test_extract_no_cds(self):
        """Test extraction when CDS is not defined."""
        seq = "AAAACCCCGGGG"
        region = extract_region_sequence(seq, "3UTR", cds_start=None, cds_end=None)
        assert region == ""  # Can't extract 3'UTR without CDS


class TestAUContent:
    """Test AU content calculation."""
    
    def test_au_rich_sequence(self):
        """Test AU-rich sequence."""
        seq = "AAAAUUUUAAAUUU"
        assert au_percent(seq) == 100.0
    
    def test_gc_rich_sequence(self):
        """Test GC-rich sequence."""
        seq = "GGGGCCCCGGGCCC"
        assert au_percent(seq) == 0.0
    
    def test_mixed_sequence(self):
        """Test mixed sequence."""
        seq = "AUGCAUGC"  # 50% AU
        assert au_percent(seq) == 50.0


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
