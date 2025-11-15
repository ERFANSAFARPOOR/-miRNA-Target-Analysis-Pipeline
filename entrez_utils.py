#!/usr/bin/env python3
"""
Entrez utilities for robust NCBI queries with retry, rate limiting, and pagination.
"""
import time
from typing import List, Optional, Tuple
from Bio import Entrez, SeqIO
import logging

logger = logging.getLogger(__name__)


def search_refseq_mrna_accessions(
    gene: str,
    email: str,
    organism: str = "Homo sapiens",
    gene_id: Optional[str] = None,
    include_xm: bool = False,
    include_xr: bool = False,
    retmax: int = 500,
    max_retries: int = 3,
    retry_delay: float = 1.0,
) -> List[str]:
    """
    Search for RefSeq mRNA accessions for a given gene with robust error handling.
    
    Args:
        gene: Gene symbol (e.g., 'BCL2')
        email: Email for NCBI Entrez
        organism: Organism name (default: 'Homo sapiens')
        gene_id: Optional NCBI Gene ID for more precise search
        include_xm: Include predicted model mRNAs (XM_*)
        include_xr: Include predicted non-coding RNAs (XR_*)
        retmax: Maximum number of results per query
        max_retries: Number of retry attempts on failure
        retry_delay: Initial delay between retries (exponential backoff)
    
    Returns:
        List of unique RefSeq accession numbers with versions
    """
    Entrez.email = email
    
    # Build search query
    if gene_id:
        query = f'{gene_id}[Gene ID] AND "{organism}"[Organism] AND refseq[filter]'
    else:
        query = f'"{gene}"[Gene] AND "{organism}"[Organism] AND refseq[filter] AND biomol_mrna[PROP]'
    
    logger.info(f"Searching NCBI with query: {query}")
    
    # Try search with retries
    for attempt in range(max_retries):
        try:
            handle = Entrez.esearch(db="nuccore", term=query, retmax=retmax, usehistory="y")
            record = Entrez.read(handle)
            handle.close()
            
            count = int(record.get("Count", 0))
            ids = record.get("IdList", [])
            
            logger.info(f"Found {count} total records, retrieved {len(ids)} IDs")
            
            if count == 0:
                # Try alternative search strategies
                logger.warning(f"No results with Gene field. Trying Title search...")
                query_alt = f'"{gene}"[Title] AND "{organism}"[Organism] AND refseq[filter] AND biomol_mrna[PROP]'
                handle_alt = Entrez.esearch(db="nuccore", term=query_alt, retmax=retmax, usehistory="y")
                record_alt = Entrez.read(handle_alt)
                handle_alt.close()
                
                count = int(record_alt.get("Count", 0))
                ids = record_alt.get("IdList", [])
                logger.info(f"Alternative search found {count} records")
            
            if not ids:
                return []
            
            # Handle pagination if count > retmax
            all_ids = ids.copy()
            if count > retmax:
                logger.info(f"Paginating through {count} results...")
                for start in range(retmax, count, retmax):
                    time.sleep(0.4)  # NCBI rate limit: 3 requests/sec without API key
                    handle_page = Entrez.esearch(
                        db="nuccore", 
                        term=query, 
                        retstart=start, 
                        retmax=retmax
                    )
                    record_page = Entrez.read(handle_page)
                    handle_page.close()
                    all_ids.extend(record_page.get("IdList", []))
            
            # Fetch accessions
            accessions = _fetch_accessions_from_ids(all_ids, email, include_xm, include_xr, max_retries)
            return accessions
            
        except Exception as e:
            logger.warning(f"Attempt {attempt + 1}/{max_retries} failed: {e}")
            if attempt < max_retries - 1:
                delay = retry_delay * (2 ** attempt)  # Exponential backoff
                logger.info(f"Retrying in {delay} seconds...")
                time.sleep(delay)
            else:
                logger.error(f"All retry attempts failed")
                raise
    
    return []


def _fetch_accessions_from_ids(
    ids: List[str],
    email: str,
    include_xm: bool = False,
    include_xr: bool = False,
    max_retries: int = 3,
) -> List[str]:
    """
    Fetch accession numbers from NCBI IDs with retry logic.
    """
    Entrez.email = email
    accessions = []
    chunk_size = 200
    
    for i in range(0, len(ids), chunk_size):
        chunk_ids = ids[i:i + chunk_size]
        
        for attempt in range(max_retries):
            try:
                time.sleep(0.4)  # Rate limiting
                handle = Entrez.efetch(
                    db="nuccore",
                    id=",".join(chunk_ids),
                    rettype="acc",
                    retmode="text"
                )
                text = handle.read().strip()
                handle.close()
                
                for line in text.splitlines():
                    acc = line.strip()
                    if acc.startswith("NM_"):
                        accessions.append(acc)
                    elif include_xm and acc.startswith("XM_"):
                        accessions.append(acc)
                    elif include_xr and acc.startswith("XR_"):
                        accessions.append(acc)
                
                break  # Success, exit retry loop
                
            except Exception as e:
                logger.warning(f"Fetch attempt {attempt + 1}/{max_retries} failed for chunk: {e}")
                if attempt < max_retries - 1:
                    time.sleep(1 * (2 ** attempt))
                else:
                    logger.error(f"Failed to fetch chunk after {max_retries} attempts")
                    raise
    
    # Deduplicate while preserving order
    seen = set()
    unique_accessions = []
    for acc in accessions:
        if acc not in seen:
            seen.add(acc)
            unique_accessions.append(acc)
    
    return unique_accessions


def fetch_genbank_record(
    accession: str,
    email: str,
    max_retries: int = 3,
    retry_delay: float = 1.0,
):
    """
    Fetch a GenBank record with retry logic.
    
    Args:
        accession: RefSeq accession (e.g., 'NM_000633.3')
        email: Email for NCBI Entrez
        max_retries: Number of retry attempts
        retry_delay: Initial delay between retries
    
    Returns:
        Bio.SeqRecord.SeqRecord object
    """
    Entrez.email = email
    
    for attempt in range(max_retries):
        try:
            time.sleep(0.4)  # Rate limiting
            handle = Entrez.efetch(db="nuccore", id=accession, rettype="gb", retmode="text")
            record = SeqIO.read(handle, "genbank")
            handle.close()
            return record
            
        except Exception as e:
            logger.warning(f"Fetch attempt {attempt + 1}/{max_retries} for {accession} failed: {e}")
            if attempt < max_retries - 1:
                delay = retry_delay * (2 ** attempt)
                time.sleep(delay)
            else:
                logger.error(f"Failed to fetch {accession} after {max_retries} attempts")
                raise
    
    return None


def get_cds_bounds(record) -> Tuple[Optional[int], Optional[int]]:
    """
    Extract CDS boundaries from a GenBank record.
    
    Args:
        record: Bio.SeqRecord.SeqRecord object
    
    Returns:
        Tuple of (cds_start, cds_end) as 0-based half-open coordinates,
        or (None, None) if CDS feature is not found
    """
    for feat in record.features:
        if feat.type == "CDS":
            try:
                start = int(feat.location.nofuzzy_start)
                end = int(feat.location.nofuzzy_end)
                return start, end
            except AttributeError:
                try:
                    start = int(feat.location.start)
                    end = int(feat.location.end)
                    return start, end
                except Exception:
                    pass
    return None, None


def get_gene_info(record) -> dict:
    """
    Extract gene metadata from GenBank record.
    
    Returns:
        Dictionary with gene information (symbol, description, organism, etc.)
    """
    info = {
        "accession": record.id,
        "description": record.description,
        "organism": record.annotations.get("organism", ""),
        "length": len(record.seq),
    }
    
    # Extract gene symbol from features
    for feat in record.features:
        if feat.type == "gene":
            info["gene_symbol"] = feat.qualifiers.get("gene", [""])[0]
            break
    
    return info
