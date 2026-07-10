#!/usr/bin/env python3
"""
Logging Utilities for blast2STRESS

This module provides centralized logging configuration and utilities
for consistent logging across all blast2STRESS components.

Author: Pascal Nuijten
Date: 2024
"""

import logging
import logging.handlers
import sys
import os
from pathlib import Path
from datetime import datetime
from typing import Optional, Union
from .config_manager import get_config


class ColoredFormatter(logging.Formatter):
    """Custom formatter with color support for console output"""
    
    COLORS = {
        'DEBUG': '\033[36m',    # Cyan
        'INFO': '\033[32m',     # Green
        'WARNING': '\033[33m',  # Yellow
        'ERROR': '\033[31m',    # Red
        'CRITICAL': '\033[35m', # Magenta
    }
    RESET = '\033[0m'
    
    def format(self, record):
        if record.levelname in self.COLORS:
            record.levelname = f"{self.COLORS[record.levelname]}{record.levelname}{self.RESET}"
        return super().format(record)


class BlastSTRESSLogger:
    """Centralized logger for blast2STRESS"""
    
    def __init__(self, config=None):
        """Initialize logger with configuration"""
        self.config = config or get_config()
        self.loggers = {}
        self._setup_root_logger()
    
    def _setup_root_logger(self):
        """Set up the root logger configuration"""
        # Get logging configuration
        log_config = self.config.logging
        
        # Set root logger level
        root_logger = logging.getLogger()
        root_logger.setLevel(getattr(logging, log_config.log_level.upper()))
        
        # Remove existing handlers
        for handler in root_logger.handlers[:]:
            root_logger.removeHandler(handler)
        
        # Console handler with colors
        console_handler = logging.StreamHandler(sys.stdout)
        console_formatter = ColoredFormatter(
            '%(asctime)s - %(name)s - %(levelname)s - %(message)s',
            datefmt='%Y-%m-%d %H:%M:%S'
        )
        console_handler.setFormatter(console_formatter)
        console_handler.setLevel(getattr(logging, log_config.log_level.upper()))
        root_logger.addHandler(console_handler)
        
        # File handler if enabled
        if log_config.log_to_file:
            self._setup_file_handler(root_logger, log_config)
    
    def _setup_file_handler(self, root_logger, log_config):
        """Set up file logging handler"""
        try:
            # Create log directory
            log_dir = Path(log_config.log_dir)
            log_dir.mkdir(parents=True, exist_ok=True)
            
            # Create log file with timestamp
            timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
            log_file = log_dir / f"blast2stress_{timestamp}.log"
            
            # Create rotating file handler
            file_handler = logging.handlers.RotatingFileHandler(
                log_file,
                maxBytes=10*1024*1024,  # 10MB
                backupCount=5,
                encoding='utf-8'
            )
            
            # File formatter (no colors)
            file_formatter = logging.Formatter(
                log_config.log_format,
                datefmt='%Y-%m-%d %H:%M:%S'
            )
            file_handler.setFormatter(file_formatter)
            file_handler.setLevel(logging.DEBUG)  # File gets all messages
            
            root_logger.addHandler(file_handler)
            
            # Log the log file location
            logging.info(f"Logging to file: {log_file}")
            
        except Exception as e:
            logging.warning(f"Failed to set up file logging: {e}")
    
    def get_logger(self, name: str) -> logging.Logger:
        """Get a logger for a specific module or component"""
        if name not in self.loggers:
            logger = logging.getLogger(name)
            self.loggers[name] = logger
        
        return self.loggers[name]
    
    def log_system_info(self):
        """Log system information for debugging"""
        logger = self.get_logger('blast2stress.system')
        
        try:
            import platform
            import psutil
            
            logger.info("=== System Information ===")
            logger.info(f"Platform: {platform.platform()}")
            logger.info(f"Python: {platform.python_version()}")
            logger.info(f"CPU cores: {psutil.cpu_count()}")
            logger.info(f"Memory: {psutil.virtual_memory().total / (1024**3):.1f} GB")
            logger.info(f"Available memory: {psutil.virtual_memory().available / (1024**3):.1f} GB")
            
        except ImportError:
            logger.debug("psutil not available, skipping detailed system info")
        except Exception as e:
            logger.debug(f"Error getting system info: {e}")
    
    def log_config_summary(self):
        """Log configuration summary"""
        logger = self.get_logger('blast2stress.config')
        
        logger.info("=== Configuration Summary ===")
        logger.info(f"Database URL: {self.config.database.stressdb_url}")
        logger.info(f"NCBI Email: {self.config.database.ncbi_email}")
        logger.info(f"Output directory: {self.config.directories.output_dir}")
        logger.info(f"Default threads: {self.config.blast.default_threads}")
        logger.info(f"Log level: {self.config.logging.log_level}")
    
    def setup_module_logger(self, module_name: str, level: Optional[str] = None) -> logging.Logger:
        """Set up a logger for a specific module with optional custom level"""
        logger = self.get_logger(module_name)
        
        if level:
            logger.setLevel(getattr(logging, level.upper()))
        
        return logger


class ProgressLogger:
    """Logger for tracking progress of long-running operations"""
    
    def __init__(self, name: str, total_items: int, log_interval: int = 10):
        """
        Initialize progress logger
        
        Args:
            name (str): Operation name
            total_items (int): Total number of items to process
            log_interval (int): Log progress every N percent
        """
        self.name = name
        self.total_items = total_items
        self.log_interval = log_interval
        self.processed_items = 0
        self.last_logged_percent = 0
        self.logger = logging.getLogger(f'blast2stress.progress.{name}')
        
        self.logger.info(f"Starting {self.name}: {self.total_items} items to process")
    
    def update(self, increment: int = 1, item_name: str = None):
        """Update progress and log if threshold reached"""
        self.processed_items += increment
        
        if self.total_items > 0:
            percent = (self.processed_items / self.total_items) * 100
            
            if percent - self.last_logged_percent >= self.log_interval:
                self.last_logged_percent = int(percent / self.log_interval) * self.log_interval
                
                if item_name:
                    self.logger.info(f"{self.name}: {percent:.1f}% ({self.processed_items}/{self.total_items}) - {item_name}")
                else:
                    self.logger.info(f"{self.name}: {percent:.1f}% ({self.processed_items}/{self.total_items})")
    
    def complete(self):
        """Mark operation as complete"""
        self.logger.info(f"{self.name} completed: {self.processed_items} items processed")


class PerformanceLogger:
    """Logger for tracking performance metrics"""
    
    def __init__(self, operation_name: str):
        """Initialize performance logger for an operation"""
        self.operation_name = operation_name
        self.start_time = datetime.now()
        self.logger = logging.getLogger(f'blast2stress.performance')
        
        self.logger.info(f"Starting {self.operation_name}")
    
    def checkpoint(self, message: str):
        """Log a checkpoint with elapsed time"""
        elapsed = datetime.now() - self.start_time
        self.logger.info(f"{self.operation_name} - {message} (elapsed: {elapsed})")
    
    def complete(self, items_processed: int = None):
        """Log completion with total time and throughput"""
        elapsed = datetime.now() - self.start_time
        
        if items_processed:
            throughput = items_processed / elapsed.total_seconds()
            self.logger.info(f"{self.operation_name} completed in {elapsed} - {items_processed} items ({throughput:.2f} items/sec)")
        else:
            self.logger.info(f"{self.operation_name} completed in {elapsed}")


# Global logger instance
_blast_logger = None

def setup_logging(config=None) -> BlastSTRESSLogger:
    """Set up global logging configuration"""
    global _blast_logger
    
    if _blast_logger is None:
        _blast_logger = BlastSTRESSLogger(config)
    
    return _blast_logger

def get_logger(name: str) -> logging.Logger:
    """Get a logger for a specific module"""
    global _blast_logger
    
    if _blast_logger is None:
        _blast_logger = BlastSTRESSLogger()
    
    return _blast_logger.get_logger(name)


# Convenience functions
def log_info(message: str, logger_name: str = "blast2stress"):
    """Log an info message"""
    get_logger(logger_name).info(message)

def log_warning(message: str, logger_name: str = "blast2stress"):
    """Log a warning message"""
    get_logger(logger_name).warning(message)

def log_error(message: str, logger_name: str = "blast2stress"):
    """Log an error message"""
    get_logger(logger_name).error(message)

def log_debug(message: str, logger_name: str = "blast2stress"):
    """Log a debug message"""
    get_logger(logger_name).debug(message)


if __name__ == "__main__":
    # Test logging setup
    blast_logger = setup_logging()
    
    # Test different loggers
    main_logger = get_logger('blast2stress.main')
    test_logger = get_logger('blast2stress.test')
    
    # Test different log levels
    main_logger.debug("This is a debug message")
    main_logger.info("This is an info message")
    main_logger.warning("This is a warning message")
    main_logger.error("This is an error message")
    
    # Test progress logger
    progress = ProgressLogger("test_operation", 100, 25)
    for i in range(100):
        progress.update(item_name=f"item_{i}")
    progress.complete()
    
    # Test performance logger
    perf = PerformanceLogger("test_performance")
    import time
    time.sleep(0.1)
    perf.checkpoint("halfway done")
    time.sleep(0.1)
    perf.complete(100)
    
    print("Logging test completed!")