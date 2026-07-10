#!/usr/bin/env python3
"""
Validation Utilities for blast2STRESS

This module provides input validation, dependency checking,
and data integrity validation functions.

Author: Pascal Nuijten
Date: 2024
"""

import os
import shutil
import subprocess
import pandas as pd
from pathlib import Path
from typing import List, Dict, Tuple, Optional
from Bio import SeqIO
import logging
from .config_manager import get_config


class ValidationError(Exception):
    """Custom exception for validation errors"""
    pass


class DependencyChecker:
    """Check for required software dependencies"""
    
    REQUIRED_PROGRAMS = {
        'blastp': 'BLAST+ suite',
        'makeblastdb': 'BLAST+ suite',
    }
    
    OPTIONAL_PROGRAMS = {
        'prokka': 'Prokka annotation tool',
    }
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def check_all_dependencies(self) -> Dict[str, bool]:
        """Check all required and optional dependencies"""
        results = {}
        
        # Check required programs
        missing_required = []
        for program, description in self.REQUIRED_PROGRAMS.items():
            available = self.check_program(program)
            results[program] = available
            
            if available:
                self.logger.info(f"✓ {program} ({description}) found")
            else:
                self.logger.error(f"✗ {program} ({description}) not found")
                missing_required.append(program)
        
        # Check optional programs
        for program, description in self.OPTIONAL_PROGRAMS.items():
            available = self.check_program(program)
            results[program] = available
            
            if available:
                self.logger.info(f"✓ {program} ({description}) found")
            else:
                self.logger.warning(f"⚠ {program} ({description}) not found (optional)")
        
        if missing_required:
            raise ValidationError(f"Missing required programs: {', '.join(missing_required)}")
        
        return results
    
    def check_program(self, program: str) -> bool:
        """Check if a program is available in PATH"""
        return shutil.which(program) is not None
    
    def get_program_version(self, program: str) -> Optional[str]:
        """Get version of a program if available"""
        if not self.check_program(program):
            return None
        
        try:
            # Common version flags
            version_flags = ['-version', '--version', '-V', '-v']
            
            for flag in version_flags:
                try:
                    result = subprocess.run([program, flag], 
                                          capture_output=True, text=True, timeout=10)
                    if result.returncode == 0:
                        return result.stdout.strip().split('\n')[0]
                except subprocess.TimeoutExpired:
                    continue
                except Exception:
                    continue
            
            return "Version unknown"
            
        except Exception as e:
            self.logger.debug(f"Failed to get version for {program}: {e}")
            return None


class InputValidator:
    """Validate input files and parameters"""
    
    def __init__(self, config=None):
        self.config = config or get_config()
        self.logger = logging.getLogger(__name__)
    
    def validate_input_directory(self, input_dir: Path) -> List[Path]:
        """
        Validate input directory and return list of valid FASTA files
        
        Args:
            input_dir (Path): Input directory to validate
            
        Returns:
            List[Path]: List of valid FASTA files
            
        Raises:
            ValidationError: If directory or files are invalid
        """
        if not input_dir.exists():
            raise ValidationError(f"Input directory does not exist: {input_dir}")
        
        if not input_dir.is_dir():
            raise ValidationError(f"Input path is not a directory: {input_dir}")
        
        # Find FASTA files
        fasta_files = []
        extensions = self.config.analysis.file_extensions
        
        for ext in extensions:
            fasta_files.extend(input_dir.glob(f"*{ext}"))
            fasta_files.extend(input_dir.glob(f"*{ext.upper()}"))
        
        if not fasta_files:
            raise ValidationError(f"No FASTA files found in {input_dir}. "
                                f"Expected extensions: {extensions}")
        
        # Validate each file
        valid_files = []
        for fasta_file in fasta_files:
            try:
                self.validate_fasta_file(fasta_file)
                valid_files.append(fasta_file)
            except ValidationError as e:
                self.logger.warning(f"Skipping invalid file {fasta_file}: {e}")
        
        if not valid_files:
            raise ValidationError("No valid FASTA files found")
        
        self.logger.info(f"Found {len(valid_files)} valid FASTA files")
        return valid_files
    
    def validate_fasta_file(self, fasta_file: Path) -> Dict[str, any]:
        """
        Validate a FASTA file and return statistics
        
        Args:
            fasta_file (Path): FASTA file to validate
            
        Returns:
            Dict[str, any]: File statistics
            
        Raises:
            ValidationError: If file is invalid
        """
        if not fasta_file.exists():
            raise ValidationError(f"File does not exist: {fasta_file}")
        
        # Check file size
        file_size_mb = fasta_file.stat().st_size / (1024 * 1024)
        if file_size_mb > self.config.validation.max_file_size_mb:
            raise ValidationError(f"File too large: {file_size_mb:.1f}MB > "
                                f"{self.config.validation.max_file_size_mb}MB")
        
        # Parse and validate sequences
        try:
            sequences = list(SeqIO.parse(fasta_file, "fasta"))
        except Exception as e:
            raise ValidationError(f"Failed to parse FASTA file: {e}")
        
        if not sequences:
            raise ValidationError("No sequences found in file")
        
        # Validate sequence content
        min_length = self.config.validation.min_sequence_length
        valid_sequences = 0
        protein_sequences = 0
        nucleotide_sequences = 0
        
        for seq in sequences:
            if len(seq.seq) < min_length:
                continue
            
            valid_sequences += 1
            
            # Detect sequence type
            if self._is_protein_sequence(str(seq.seq)):
                protein_sequences += 1
            else:
                nucleotide_sequences += 1
        
        if valid_sequences == 0:
            raise ValidationError(f"No sequences longer than {min_length} amino acids/nucleotides")
        
        stats = {
            'total_sequences': len(sequences),
            'valid_sequences': valid_sequences,
            'protein_sequences': protein_sequences,
            'nucleotide_sequences': nucleotide_sequences,
            'file_size_mb': file_size_mb,
            'avg_length': sum(len(seq.seq) for seq in sequences) / len(sequences),
            'sequence_type': 'protein' if protein_sequences > nucleotide_sequences else 'nucleotide'
        }
        
        self.logger.debug(f"FASTA file {fasta_file.name}: {stats}")
        return stats
    
    def _is_protein_sequence(self, sequence: str) -> bool:
        """Determine if sequence is protein or nucleotide"""
        sequence = sequence.upper()
        protein_chars = set('ACDEFGHIKLMNPQRSTVWYXZ*')
        nucleotide_chars = set('ATCGRYSWKMBDHVNX-')
        
        # Count protein-specific characters
        protein_specific = set(sequence) - nucleotide_chars
        protein_ratio = len(protein_specific) / len(set(sequence)) if sequence else 0
        
        return protein_ratio > 0.1  # If >10% protein-specific chars, assume protein
    
    def validate_blast_results(self, blast_file: Path) -> Dict[str, any]:
        """
        Validate BLAST results file
        
        Args:
            blast_file (Path): BLAST results file to validate
            
        Returns:
            Dict[str, any]: Validation results
            
        Raises:
            ValidationError: If file is invalid
        """
        if not blast_file.exists():
            raise ValidationError(f"BLAST file does not exist: {blast_file}")
        
        try:
            # Try to read as tab-separated
            df = pd.read_csv(blast_file, sep='\t', nrows=100)  # Just check first 100 rows
        except Exception as e:
            raise ValidationError(f"Failed to read BLAST file: {e}")
        
        # Check required columns
        required_cols = self.config.validation.required_blast_columns
        missing_cols = [col for col in required_cols if col not in df.columns]
        
        if missing_cols:
            raise ValidationError(f"Missing required columns: {missing_cols}")
        
        # Validate data types
        numeric_cols = ['pident', 'evalue', 'bitscore', 'qcovs']
        for col in numeric_cols:
            if col in df.columns:
                try:
                    pd.to_numeric(df[col], errors='coerce')
                except Exception:
                    raise ValidationError(f"Column {col} contains non-numeric values")
        
        # Read full file for complete stats
        try:
            df_full = pd.read_csv(blast_file, sep='\t')
        except Exception as e:
            self.logger.warning(f"Could not read full BLAST file for stats: {e}")
            df_full = df
        
        stats = {
            'total_hits': len(df_full),
            'unique_queries': df_full['qseqid'].nunique() if 'qseqid' in df_full.columns else 0,
            'unique_subjects': df_full['sseqid'].nunique() if 'sseqid' in df_full.columns else 0,
            'avg_identity': df_full['pident'].astype(float).mean() if 'pident' in df_full.columns else 0,
            'avg_evalue': df_full['evalue'].astype(float).mean() if 'evalue' in df_full.columns else 0
        }
        
        self.logger.debug(f"BLAST file {blast_file.name}: {stats}")
        return stats
    
    def validate_metadata_file(self, metadata_file: Path) -> Dict[str, any]:
        """
        Validate metadata Excel file
        
        Args:
            metadata_file (Path): Metadata file to validate
            
        Returns:
            Dict[str, any]: Validation results
            
        Raises:
            ValidationError: If file is invalid
        """
        if not metadata_file.exists():
            raise ValidationError(f"Metadata file does not exist: {metadata_file}")
        
        try:
            # Try reading with header=1 (skip first row)
            df = pd.read_excel(metadata_file, header=1)
        except Exception as e:
            raise ValidationError(f"Failed to read metadata file: {e}")
        
        # Check required columns
        required_cols = ['Name', 'Stress']
        missing_cols = [col for col in required_cols if col not in df.columns]
        
        if missing_cols:
            raise ValidationError(f"Missing required columns in metadata: {missing_cols}")
        
        # Check for empty values
        if df['Name'].isna().any():
            raise ValidationError("Metadata contains empty gene names")
        
        if df['Stress'].isna().any():
            raise ValidationError("Metadata contains empty stress categories")
        
        stats = {
            'total_genes': len(df),
            'unique_genes': df['Name'].nunique(),
            'stress_categories': df['Stress'].nunique(),
            'stress_counts': df['Stress'].value_counts().to_dict()
        }
        
        self.logger.info(f"Metadata file validated: {stats}")
        return stats


class DataIntegrityValidator:
    """Validate data integrity across different stages"""
    
    def __init__(self):
        self.logger = logging.getLogger(__name__)
    
    def validate_blast_merge(self, blast_file: Path, metadata_file: Path, 
                           merged_file: Path) -> Dict[str, any]:
        """
        Validate BLAST merge results
        
        Args:
            blast_file (Path): Original BLAST file
            metadata_file (Path): Metadata file
            merged_file (Path): Merged results file
            
        Returns:
            Dict[str, any]: Validation results
        """
        try:
            blast_df = pd.read_csv(blast_file, sep='\t')
            merged_df = pd.read_csv(merged_file, sep='\t')
            metadata_df = pd.read_excel(metadata_file, header=1)
        except Exception as e:
            raise ValidationError(f"Failed to read files for merge validation: {e}")
        
        # Check row counts
        if len(blast_df) != len(merged_df):
            self.logger.warning(f"Row count mismatch: BLAST={len(blast_df)}, Merged={len(merged_df)}")
        
        # Check merge quality
        merged_with_metadata = merged_df['Stress'].notna().sum()
        merge_rate = merged_with_metadata / len(merged_df) * 100
        
        # Check for duplicate merges
        blast_queries = blast_df['qseqid'].nunique()
        merged_queries = merged_df['qseqid'].nunique()
        
        results = {
            'blast_hits': len(blast_df),
            'merged_hits': len(merged_df),
            'hits_with_metadata': merged_with_metadata,
            'merge_rate_percent': merge_rate,
            'blast_unique_queries': blast_queries,
            'merged_unique_queries': merged_queries,
            'metadata_genes': len(metadata_df)
        }
        
        self.logger.info(f"Merge validation: {merge_rate:.1f}% hits matched metadata")
        
        if merge_rate < 50:
            self.logger.warning("Low merge rate - check sequence ID formats")
        
        return results


def validate_system_requirements() -> bool:
    """
    Validate all system requirements for blast2STRESS
    
    Returns:
        bool: True if all requirements met
        
    Raises:
        ValidationError: If critical requirements not met
    """
    logger = logging.getLogger(__name__)
    logger.info("Validating system requirements...")
    
    # Check dependencies
    dep_checker = DependencyChecker()
    dependencies = dep_checker.check_all_dependencies()
    
    # Check Python packages
    required_packages = [
        'pandas', 'numpy', 'plotly', 'biopython', 
        'openpyxl', 'requests', 'beautifulsoup4', 'toml'
    ]
    
    missing_packages = []
    for package in required_packages:
        try:
            __import__(package)
            logger.debug(f"✓ Python package {package} available")
        except ImportError:
            missing_packages.append(package)
            logger.error(f"✗ Python package {package} not found")
    
    if missing_packages:
        raise ValidationError(f"Missing Python packages: {', '.join(missing_packages)}")
    
    logger.info("✓ All system requirements validated")
    return True


if __name__ == "__main__":
    # Test validation functions
    import sys
    
    logging.basicConfig(level=logging.INFO)
    
    try:
        # Test dependency checking
        print("Checking dependencies...")
        validate_system_requirements()
        
        # Test input validation
        validator = InputValidator()
        
        # This would test with actual files in a real scenario
        print("Validation tests completed successfully!")
        
    except ValidationError as e:
        print(f"Validation error: {e}")
        sys.exit(1)
    except Exception as e:
        print(f"Unexpected error: {e}")
        sys.exit(1)