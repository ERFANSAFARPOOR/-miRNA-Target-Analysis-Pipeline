#!/usr/bin/env python3
"""
Multiple sequence alignment using MAFFT with cross-platform support.
"""
import subprocess
import platform
import shutil
from pathlib import Path
from typing import Optional, List
import logging

logger = logging.getLogger(__name__)


def find_mafft_executable(mafft_path: Optional[str] = None) -> Optional[str]:
    """
    Locate MAFFT executable on the system.
    
    Args:
        mafft_path: User-provided path to MAFFT
    
    Returns:
        Path to MAFFT executable or None if not found
    """
    if mafft_path:
        mafft_path = Path(mafft_path)
        if mafft_path.exists():
            return str(mafft_path)
        else:
            logger.warning(f"Provided MAFFT path does not exist: {mafft_path}")
            return None
    
    # Try to find in PATH
    mafft_cmd = "mafft.bat" if platform.system() == "Windows" else "mafft"
    mafft_in_path = shutil.which(mafft_cmd)
    
    if mafft_in_path:
        logger.info(f"Found MAFFT in PATH: {mafft_in_path}")
        return mafft_in_path
    
    # Try common installation locations
    if platform.system() == "Windows":
        common_paths = [
            r"C:\mafft\mafft-win\mafft.bat",
            r"C:\Program Files\mafft\mafft.bat",
            r"C:\Program Files (x86)\mafft\mafft.bat",
        ]
        for path in common_paths:
            if Path(path).exists():
                logger.info(f"Found MAFFT at: {path}")
                return path
    else:
        common_paths = [
            "/usr/local/bin/mafft",
            "/usr/bin/mafft",
            "/opt/local/bin/mafft",
        ]
        for path in common_paths:
            if Path(path).exists():
                logger.info(f"Found MAFFT at: {path}")
                return path
    
    logger.error("MAFFT not found. Please install MAFFT or provide --mafft_path")
    return None


def run_mafft(
    input_fasta: Path,
    output_fasta: Path,
    mafft_path: Optional[str] = None,
    mafft_args: Optional[List[str]] = None,
) -> bool:
    """
    Run MAFFT alignment on FASTA file.
    
    Args:
        input_fasta: Path to input FASTA file
        output_fasta: Path to output alignment file
        mafft_path: Path to MAFFT executable
        mafft_args: Additional MAFFT arguments (e.g., ['--maxiterate', '1000'])
    
    Returns:
        True if successful, False otherwise
    """
    # Find MAFFT executable
    mafft_exe = find_mafft_executable(mafft_path)
    if not mafft_exe:
        return False
    
    # Check input file
    if not input_fasta.exists():
        logger.error(f"Input FASTA not found: {input_fasta}")
        return False
    
    # Check if input has sequences
    with open(input_fasta, 'r') as f:
        content = f.read().strip()
        if not content or content.count('>') < 2:
            logger.warning(f"Input FASTA has fewer than 2 sequences. Skipping alignment.")
            # Copy input to output
            shutil.copy(input_fasta, output_fasta)
            return True
    
    # Build command
    if mafft_args:
        cmd = [mafft_exe] + mafft_args + [str(input_fasta)]
    else:
        cmd = [mafft_exe, "--auto", str(input_fasta)]
    
    logger.info(f"Running MAFFT: {' '.join(cmd)}")
    
    try:
        # On Windows with .bat files, we need shell=True
        use_shell = platform.system() == "Windows" and mafft_exe.endswith(".bat")
        
        if use_shell:
            # Quote paths for Windows shell
            cmd_str = " ".join(f'"{arg}"' if " " in arg else arg for arg in cmd)
            result = subprocess.run(
                cmd_str,
                shell=True,
                capture_output=True,
                text=True,
                check=False,
            )
        else:
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                check=False,
            )
        
        if result.returncode != 0:
            logger.error(f"MAFFT failed with return code {result.returncode}")
            logger.error(f"STDERR: {result.stderr}")
            return False
        
        # Write output
        output_fasta.write_text(result.stdout)
        logger.info(f"MAFFT alignment written to: {output_fasta}")
        
        # Log MAFFT messages (usually on stderr even on success)
        if result.stderr:
            logger.debug(f"MAFFT messages:\n{result.stderr}")
        
        return True
        
    except FileNotFoundError:
        logger.error(f"MAFFT executable not found: {mafft_exe}")
        logger.error("Please install MAFFT or provide correct --mafft_path")
        return False
    except Exception as e:
        logger.error(f"MAFFT execution failed: {e}")
        return False


def validate_alignment(alignment_file: Path) -> bool:
    """
    Validate that alignment file is properly formatted.
    
    Args:
        alignment_file: Path to alignment FASTA file
    
    Returns:
        True if valid, False otherwise
    """
    if not alignment_file.exists():
        return False
    
    try:
        with open(alignment_file, 'r') as f:
            lines = f.readlines()
        
        if not lines:
            return False
        
        # Check FASTA format
        seq_count = sum(1 for line in lines if line.startswith('>'))
        if seq_count < 1:
            return False
        
        # Check alignment (all sequences same length)
        sequences = []
        current_seq = []
        
        for line in lines:
            line = line.strip()
            if line.startswith('>'):
                if current_seq:
                    sequences.append(''.join(current_seq))
                    current_seq = []
            else:
                current_seq.append(line)
        
        if current_seq:
            sequences.append(''.join(current_seq))
        
        if not sequences:
            return False
        
        lengths = [len(seq) for seq in sequences]
        if len(set(lengths)) != 1:
            logger.warning(f"Alignment sequences have different lengths: {lengths}")
            return False
        
        logger.info(f"Alignment validation passed: {seq_count} sequences, length {lengths[0]}")
        return True
        
    except Exception as e:
        logger.error(f"Error validating alignment: {e}")
        return False
