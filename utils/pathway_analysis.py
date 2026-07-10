"""
Pathway Analysis Module for MicroSTRESSdb

This module handles pathway-level analysis including:
- Grouping genes by pathway
- Identifying orthologues (same pathway + same gene number)
- Checking pathway completeness
- Calculating pathway statistics
"""

import pandas as pd
import numpy as np
from typing import Dict, List, Tuple, Set
from collections import defaultdict


class PathwayAnalyzer:
    """Analyzes pathway completeness and orthologue relationships"""
    
    def __init__(self, metadata_df: pd.DataFrame):
        """
        Initialize PathwayAnalyzer with metadata
        
        Args:
            metadata_df: DataFrame with columns including 'Gene', 'Pathway', 'Gene number in pathway'
        """
        self.metadata_df = metadata_df.copy()
        self.pathway_structure = self._build_pathway_structure()
        
        # Pre-build lookup dictionaries for O(1) access
        self._build_lookup_caches()
        
    def _build_pathway_structure(self) -> Dict:
        """
        Build pathway structure mapping
        
        Returns:
            Dictionary with pathway information:
            {
                'pathway_name': {
                    'gene_numbers': [1.0, 2.0, 3.0, ...],
                    'genes_by_number': {
                        1.0: ['AAO3'],
                        2.0: ['NCED1', 'NCED2', 'NCED3', ...],  # orthologues
                        ...
                    },
                    'total_steps': int
                }
            }
        """
        pathway_structure = defaultdict(lambda: {
            'gene_numbers': set(),
            'genes_by_number': defaultdict(list),
            'total_steps': 0
        })
        
        # Filter rows with pathway info
        df_pathway = self.metadata_df[self.metadata_df['Pathway'].notna()].copy()
        
        for _, row in df_pathway.iterrows():
            pathway = row['Pathway']
            gene = row['Gene']
            gene_number = row['Gene number in pathway']
            
            if pd.notna(gene_number):
                # Convert to float to ensure consistent type
                try:
                    gene_number = float(gene_number)
                except (ValueError, TypeError):
                    continue  # Skip if can't convert to float
                
                pathway_structure[pathway]['gene_numbers'].add(gene_number)
                pathway_structure[pathway]['genes_by_number'][gene_number].append(gene)
        
        # Convert sets to sorted lists and calculate total steps
        for pathway in pathway_structure:
            gene_numbers = sorted(list(pathway_structure[pathway]['gene_numbers']))
            pathway_structure[pathway]['gene_numbers'] = gene_numbers
            pathway_structure[pathway]['total_steps'] = len(gene_numbers)
        
        return dict(pathway_structure)
    
    def _build_lookup_caches(self):
        """
        Build lookup dictionaries for fast O(1) gene access
        This replaces slow DataFrame filtering operations
        """
        # Cache: accession ID -> pathway info
        self.gene_to_pathway_cache = {}
        
        # Cache: accession ID -> gene name (for backwards compatibility)
        self.accession_to_gene = {}
        
        for _, row in self.metadata_df.iterrows():
            accession_id = row.get('Name')
            gene_name = row.get('Gene')
            pathway = row.get('Pathway')
            gene_number = row.get('Gene number in pathway')
            
            if pd.notna(accession_id):
                self.accession_to_gene[accession_id] = gene_name
                
                if pd.notna(pathway):
                    pathway_info = {
                        'pathway': pathway,
                        'gene_number': gene_number,
                        'total_steps': self.pathway_structure.get(pathway, {}).get('total_steps', 0),
                        'orthologues': self.pathway_structure.get(pathway, {}).get('genes_by_number', {}).get(gene_number, [])
                    }
                    self.gene_to_pathway_cache[accession_id] = pathway_info
    
    def get_pathway_info(self, gene_name: str) -> Dict:
        """
        Get pathway information for a specific gene
        
        Args:
            gene_name: Accession ID of the gene (from Name column, e.g., 'NP_188859.1')
            
        Returns:
            Dictionary with pathway info or None if not in pathway
        """
        # Use O(1) dictionary lookup instead of O(n) DataFrame filtering
        return self.gene_to_pathway_cache.get(gene_name)
    
    def analyze_blast_results(self, blast_df: pd.DataFrame) -> pd.DataFrame:
        """
        Analyze BLAST results for pathway completeness
        
        Args:
            blast_df: DataFrame with BLAST results (must have 'sseqid' column with gene names)
            
        Returns:
            DataFrame with pathway information added
        """
        # Add pathway columns
        blast_df = blast_df.copy()
        blast_df['pathway'] = None
        blast_df['gene_number_in_pathway'] = None
        blast_df['is_orthologue'] = False
        
        for idx, row in blast_df.iterrows():
            gene_name = row['sseqid']
            pathway_info = self.get_pathway_info(gene_name)
            
            if pathway_info:
                blast_df.at[idx, 'pathway'] = pathway_info['pathway']
                blast_df.at[idx, 'gene_number_in_pathway'] = pathway_info['gene_number']
                
                # Check if this is one of multiple orthologues
                if len(pathway_info['orthologues']) > 1:
                    blast_df.at[idx, 'is_orthologue'] = True
        
        return blast_df
    
    def get_pathway_completeness(self, found_genes: List[str]) -> pd.DataFrame:
        """
        Calculate pathway completeness based on found genes
        
        Args:
            found_genes: List of gene names found in BLAST results
            
        Returns:
            DataFrame with pathway completeness information
        """
        pathway_status = []
        
        for pathway, info in self.pathway_structure.items():
            total_steps = info['total_steps']
            required_gene_numbers = info['gene_numbers']
            genes_by_number = info['genes_by_number']
            
            # Check which gene numbers are present (considering orthologues)
            found_gene_numbers = set()
            found_genes_detail = []
            missing_genes_detail = []
            
            for gene_number in required_gene_numbers:
                orthologues = genes_by_number[gene_number]
                # Check if ANY orthologue is found
                found_orthologues = [g for g in orthologues if g in found_genes]
                
                if found_orthologues:
                    found_gene_numbers.add(gene_number)
                    found_genes_detail.append({
                        'gene_number': gene_number,
                        'found_genes': found_orthologues,
                        'total_orthologues': len(orthologues)
                    })
                else:
                    missing_genes_detail.append({
                        'gene_number': gene_number,
                        'missing_genes': orthologues
                    })
            
            steps_complete = len(found_gene_numbers)
            completeness_pct = (steps_complete / total_steps * 100) if total_steps > 0 else 0
            is_complete = steps_complete == total_steps
            
            pathway_status.append({
                'pathway': pathway,
                'total_steps': total_steps,
                'steps_complete': steps_complete,
                'steps_missing': total_steps - steps_complete,
                'completeness_pct': completeness_pct,
                'is_complete': is_complete,
                'found_genes': found_genes_detail,
                'missing_genes': missing_genes_detail,
                'status': 'Complete' if is_complete else 'Partial' if steps_complete > 0 else 'Not Found'
            })
        
        return pd.DataFrame(pathway_status)
    
    def get_pathway_summary(self, blast_df: pd.DataFrame) -> Dict:
        """
        Get summary statistics for pathways in BLAST results
        
        Args:
            blast_df: DataFrame with BLAST results
            
        Returns:
            Dictionary with pathway summary statistics
        """
        # Get unique genes found
        found_genes = blast_df['sseqid'].unique().tolist()
        
        # Calculate pathway completeness
        pathway_completeness = self.get_pathway_completeness(found_genes)
        
        complete_pathways = pathway_completeness[pathway_completeness['is_complete']]
        partial_pathways = pathway_completeness[
            (pathway_completeness['steps_complete'] > 0) & 
            (~pathway_completeness['is_complete'])
        ]
        
        return {
            'total_pathways': len(self.pathway_structure),
            'complete_pathways': len(complete_pathways),
            'partial_pathways': len(partial_pathways),
            'not_found_pathways': len(pathway_completeness) - len(complete_pathways) - len(partial_pathways),
            'completeness_df': pathway_completeness,
            'complete_pathway_names': complete_pathways['pathway'].tolist() if not complete_pathways.empty else [],
            'partial_pathway_names': partial_pathways['pathway'].tolist() if not partial_pathways.empty else []
        }
    
    def get_orthologue_info(self, gene_name: str) -> Dict:
        """
        Get information about orthologues for a specific gene
        
        Args:
            gene_name: Name of the gene
            
        Returns:
            Dictionary with orthologue information
        """
        pathway_info = self.get_pathway_info(gene_name)
        
        if not pathway_info or not pathway_info.get('orthologues'):
            return {
                'has_orthologues': False,
                'orthologues': [],
                'total_orthologues': 0
            }
        
        orthologues = pathway_info['orthologues']
        
        return {
            'has_orthologues': len(orthologues) > 1,
            'orthologues': [g for g in orthologues if g != gene_name],
            'total_orthologues': len(orthologues),
            'gene_number': pathway_info['gene_number'],
            'pathway': pathway_info['pathway']
        }
