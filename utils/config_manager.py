#!/usr/bin/env python3
"""
Configuration Manager for blast2STRESS

This module handles loading and validation of configuration settings
from TOML files, environment variables, and command-line arguments.

Author: Pascal Nuijten
Date: 2024
"""

import os
import toml
import logging
from pathlib import Path
from typing import Dict, Any, Optional, Union
from dataclasses import dataclass, field


@dataclass
class DatabaseConfig:
    """Database configuration settings"""
    stressdb_url: str = "https://carrionlab.com/wp-content/uploads/2025/12/STRESSdb_table_Hormones.xlsx"
    local_excel_path: str = "db/STRESSdb_table.xlsx"
    stress_genes_folder: str = "db/stress_genes"
    database_name: str = "microstress"
    fasta_database: str = "db/microSTRESSdb_named.fasta"
    ncbi_email: str = "your_email@example.com"
    download_timeout: int = 30
    max_retries: int = 3


@dataclass
class BlastMode:
    """Minimum values a BLAST hit needs to pass this filter preset"""
    pident: float
    bitscore: float
    qcovs: float
    max_target_seqs: int = 10


@dataclass
class BlastConfig:
    """BLAST configuration settings

    The three presets are used by both the -m option and the HTML report buttons.
    """
    relaxed: BlastMode = field(default_factory=lambda: BlastMode(pident=30, bitscore=50, qcovs=40))
    moderate: BlastMode = field(default_factory=lambda: BlastMode(pident=50, bitscore=100, qcovs=60))
    strict: BlastMode = field(default_factory=lambda: BlastMode(pident=70, bitscore=200, qcovs=80))
    default_threads: int = 1
    blast_output_format: str = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs"


@dataclass 
class DirectoryConfig:
    """Directory structure configuration"""
    input_dir: str = "input"
    output_dir: str = "output"
    db_dir: str = "db"
    tables_dir: str = "output/tables"
    merged_dir: str = "output/tables/merged_tables"
    reports_dir: str = "output/reports"
    gbk_dir: str = "output/gbk"


@dataclass
class LoggingConfig:
    """Logging configuration"""
    log_level: str = "INFO"
    log_format: str = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
    log_to_file: bool = True
    log_dir: str = "logs"


@dataclass
class ReportsConfig:
    """Report generation configuration"""
    color_schemes: Dict[str, str] = field(default_factory=lambda: {
        "stress_coverage": "Viridis",
        "gene_functions": "Set3",
        "product_types": "Pastel1"
    })
    top_functions_count: int = 15
    include_heatmap: bool = True
    include_distributions: bool = True


@dataclass
class AnalysisConfig:
    """General analysis configuration"""
    file_extensions: list = field(default_factory=lambda: [".fasta", ".faa"])
    memory_limit_gb: int = 8
    temp_dir: str = "temp"
    clean_temp_files: bool = True


@dataclass
class ValidationConfig:
    """Input validation configuration"""
    min_sequence_length: int = 10
    max_file_size_mb: int = 500
    required_blast_columns: list = field(default_factory=lambda: [
        "qseqid", "sseqid", "pident", "evalue", "qcovs"
    ])


@dataclass
class BlastSTRESSConfig:
    """Complete blast2STRESS configuration"""
    database: DatabaseConfig = field(default_factory=DatabaseConfig)
    blast: BlastConfig = field(default_factory=BlastConfig)
    directories: DirectoryConfig = field(default_factory=DirectoryConfig)
    logging: LoggingConfig = field(default_factory=LoggingConfig)
    reports: ReportsConfig = field(default_factory=ReportsConfig)
    analysis: AnalysisConfig = field(default_factory=AnalysisConfig)
    validation: ValidationConfig = field(default_factory=ValidationConfig)


class ConfigManager:
    """Configuration manager for blast2STRESS"""
    
    def __init__(self, config_file: Optional[str] = None):
        """
        Initialize configuration manager
        
        Args:
            config_file (str, optional): Path to configuration file
        """
        self.config_file = config_file or self._find_config_file()
        self.config = self._load_config()
        
    def _find_config_file(self) -> Optional[str]:
        """Find configuration file in standard locations"""
        search_paths = [
            "config.toml",
            "blast2stress.toml",
            "config/config.toml",
            os.path.expanduser("~/.blast2stress/config.toml"),
            "/etc/blast2stress/config.toml"
        ]
        
        for path in search_paths:
            if os.path.exists(path):
                return path
        
        return None
    
    def _load_config(self) -> BlastSTRESSConfig:
        """Load configuration from file and environment variables"""
        # Start with default configuration
        config_dict = {}
        
        # Load from TOML file if available
        if self.config_file and os.path.exists(self.config_file):
            try:
                with open(self.config_file, 'r') as f:
                    config_dict = toml.load(f)
                logging.info(f"Loaded configuration from: {self.config_file}")
            except Exception as e:
                logging.warning(f"Failed to load config file {self.config_file}: {e}")
        
        # Override with environment variables
        config_dict = self._apply_env_overrides(config_dict)
        
        # Convert to configuration objects
        return self._dict_to_config(config_dict)
    
    def _apply_env_overrides(self, config_dict: Dict[str, Any]) -> Dict[str, Any]:
        """Apply environment variable overrides"""
        env_mappings = {
            'BLAST2STRESS_STRESSDB_URL': ('database', 'stressdb_url'),
            'BLAST2STRESS_NCBI_EMAIL': ('database', 'ncbi_email'),
            'BLAST2STRESS_LOG_LEVEL': ('logging', 'log_level'),
            'BLAST2STRESS_THREADS': ('blast', 'default_threads'),
            'BLAST2STRESS_OUTPUT_DIR': ('directories', 'output_dir'),
            'BLAST2STRESS_INPUT_DIR': ('directories', 'input_dir'),
        }
        
        for env_var, (section, key) in env_mappings.items():
            value = os.getenv(env_var)
            if value:
                if section not in config_dict:
                    config_dict[section] = {}
                
                # Convert value to appropriate type
                if key in ['default_threads']:
                    value = int(value)
                elif key in ['log_to_file', 'include_heatmap', 'include_distributions', 'clean_temp_files']:
                    value = value.lower() in ('true', '1', 'yes', 'on')
                
                config_dict[section][key] = value
        
        return config_dict
    
    def _dict_to_config(self, config_dict: Dict[str, Any]) -> BlastSTRESSConfig:
        """Convert dictionary to configuration objects"""
        config = BlastSTRESSConfig()
        
        # Database config
        if 'database' in config_dict:
            db_config = config_dict['database']
            config.database = DatabaseConfig(**{k: v for k, v in db_config.items() 
                                               if hasattr(DatabaseConfig, k)})
        
        # BLAST config
        if 'blast' in config_dict:
            blast_config = config_dict['blast']
            
            # Handle nested mode configurations
            modes = {}
            for mode in ['relaxed', 'moderate', 'strict']:
                if mode in blast_config:
                    mode_config = blast_config[mode]
                    modes[mode] = BlastMode(**{k: v for k, v in mode_config.items() 
                                             if hasattr(BlastMode, k)})
            
            # Other BLAST settings
            other_blast = {k: v for k, v in blast_config.items() 
                          if k not in ['relaxed', 'moderate', 'strict'] and hasattr(BlastConfig, k)}
            
            config.blast = BlastConfig(**modes, **other_blast)
        
        # Other configurations
        config_classes = {
            'directories': DirectoryConfig,
            'logging': LoggingConfig,
            'reports': ReportsConfig,
            'analysis': AnalysisConfig,
            'validation': ValidationConfig
        }
        
        for section, config_class in config_classes.items():
            if section in config_dict:
                section_config = config_dict[section]
                setattr(config, section, config_class(**{k: v for k, v in section_config.items() 
                                                        if hasattr(config_class, k)}))
        
        return config
    
    def get_blast_params(self, mode: str) -> BlastMode:
        """Get BLAST parameters for specified mode"""
        mode_map = {
            'relaxed': self.config.blast.relaxed,
            'moderate': self.config.blast.moderate,
            'strict': self.config.blast.strict
        }
        
        if mode not in mode_map:
            raise ValueError(f"Invalid BLAST mode: {mode}. Must be one of {list(mode_map.keys())}")
        
        return mode_map[mode]
    
    def get_directory_paths(self) -> Dict[str, Path]:
        """Get all directory paths as Path objects"""
        dirs = self.config.directories
        return {
            'input': Path(dirs.input_dir),
            'output': Path(dirs.output_dir),
            'db': Path(dirs.db_dir),
            'tables': Path(dirs.tables_dir),
            'merged': Path(dirs.merged_dir),
            'reports': Path(dirs.reports_dir),
            'gbk': Path(dirs.gbk_dir)
        }
    
    def create_directories(self) -> None:
        """Create all necessary directories"""
        paths = self.get_directory_paths()
        
        for name, path in paths.items():
            try:
                path.mkdir(parents=True, exist_ok=True)
                logging.debug(f"Created directory: {path}")
            except Exception as e:
                logging.error(f"Failed to create directory {path}: {e}")
                raise
    
    def validate_config(self) -> bool:
        """Validate configuration settings"""
        errors = []
        
        # Validate email format
        email = self.config.database.ncbi_email
        if '@' not in email or email == "your_email@example.com":
            errors.append("Please set a valid NCBI email address")
        
        # Validate numeric ranges
        if self.config.analysis.memory_limit_gb < 1:
            errors.append("Memory limit must be at least 1 GB")
        
        if self.config.reports.top_functions_count < 1:
            errors.append("Top functions count must be at least 1")
        
        # Validate file extensions
        if not self.config.analysis.file_extensions:
            errors.append("At least one file extension must be specified")
        
        # Log errors
        for error in errors:
            logging.error(f"Configuration error: {error}")
        
        return len(errors) == 0
    
    def save_config(self, output_path: str) -> None:
        """Save current configuration to file"""
        config_dict = self._config_to_dict()
        
        try:
            with open(output_path, 'w') as f:
                toml.dump(config_dict, f)
            logging.info(f"Configuration saved to: {output_path}")
        except Exception as e:
            logging.error(f"Failed to save configuration: {e}")
            raise
    
    def _config_to_dict(self) -> Dict[str, Any]:
        """Convert configuration objects back to dictionary"""
        # This would implement the reverse of _dict_to_config
        # For now, return a basic structure
        return {
            'database': {
                'stressdb_url': self.config.database.stressdb_url,
                'ncbi_email': self.config.database.ncbi_email,
                'local_excel_path': self.config.database.local_excel_path,
                'stress_genes_folder': self.config.database.stress_genes_folder,
                'database_name': self.config.database.database_name,
                'fasta_database': self.config.database.fasta_database,
                'download_timeout': self.config.database.download_timeout,
                'max_retries': self.config.database.max_retries
            },
            'blast': {
                'relaxed': {
                    'pident': self.config.blast.relaxed.pident,
                    'bitscore': self.config.blast.relaxed.bitscore,
                    'qcovs': self.config.blast.relaxed.qcovs,
                    'max_target_seqs': self.config.blast.relaxed.max_target_seqs
                },
                'moderate': {
                    'pident': self.config.blast.moderate.pident,
                    'bitscore': self.config.blast.moderate.bitscore,
                    'qcovs': self.config.blast.moderate.qcovs,
                    'max_target_seqs': self.config.blast.moderate.max_target_seqs
                },
                'strict': {
                    'pident': self.config.blast.strict.pident,
                    'bitscore': self.config.blast.strict.bitscore,
                    'qcovs': self.config.blast.strict.qcovs,
                    'max_target_seqs': self.config.blast.strict.max_target_seqs
                },
                'default_threads': self.config.blast.default_threads,
                'blast_output_format': self.config.blast.blast_output_format
            }
            # Add other sections as needed
        }


# Global configuration instance
_config_manager = None

def get_config(config_file: Optional[str] = None) -> BlastSTRESSConfig:
    """Get global configuration instance"""
    global _config_manager
    
    if _config_manager is None:
        _config_manager = ConfigManager(config_file)
    
    return _config_manager.config

def get_config_manager(config_file: Optional[str] = None) -> ConfigManager:
    """Get global configuration manager instance"""
    global _config_manager
    
    if _config_manager is None:
        _config_manager = ConfigManager(config_file)
    
    return _config_manager


if __name__ == "__main__":
    # Test configuration loading
    import sys
    
    # Set up basic logging
    logging.basicConfig(level=logging.INFO)
    
    try:
        config_manager = ConfigManager()
        config = config_manager.config
        
        print("Configuration loaded successfully!")
        print(f"Database URL: {config.database.stressdb_url}")
        print(f"NCBI Email: {config.database.ncbi_email}")
        print(f"Default threads: {config.blast.default_threads}")
        print(f"Output directory: {config.directories.output_dir}")
        
        # Validate configuration
        if config_manager.validate_config():
            print("✓ Configuration is valid")
        else:
            print("✗ Configuration has errors")
            sys.exit(1)
            
    except Exception as e:
        print(f"Error loading configuration: {e}")
        sys.exit(1)