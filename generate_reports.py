#!/usr/bin/env python3
from __future__ import annotations

"""
Report Generation Module for MicroStressDB

This module generates comprehensive interactive HTML reports from BLAST results
merged with stress gene metadata. Reports include visualizations and detailed
tables for analyzing stress-alleviating gene potential in microbial genomes.

Author: Pascal Nuijten
Date: 2024
"""

import os
import logging
import pandas as pd
import numpy as np
import json
import shutil
import plotly.express as px
import plotly.io as pio
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from pathlib import Path
from datetime import datetime
from typing import Optional, List, Dict, Any
from Bio import SeqIO

from utils.config_manager import BlastConfig


def _pathway_label(hit):
    """Return a clean pathway-level label for a BLAST hit.

    Prefers the 'Pathway' column (which groups multi-step pathways under one
    name) over the gene-level 'Gene Function' column.  Organism/strain info
    is stripped from pathway names (e.g. 'pteridic acids synthesis
    Streptomyces iranensis HM 35' → 'pteridic acids synthesis').
    """
    pw = hit.get("Pathway", None)
    if pw and isinstance(pw, str) and pw.strip() and pw.strip().lower() not in ("nan", "none", ""):
        parts = pw.strip().split()
        clean = []
        for i, w in enumerate(parts):
            # A word that looks like an organism genus: capitalized, ≥3 chars,
            # all-lowercase after the first character, and NOT the first word.
            if i > 0 and len(w) >= 3 and w[0].isupper() and w[1:].islower():
                break
            clean.append(w)
        result = " ".join(clean)
        return result if result else pw.strip()
    gf = hit.get("Gene Function", "Unknown")
    if gf and str(gf).strip().lower() not in ("nan", "none", ""):
        return str(gf).strip()
    return "Unknown"


class BlastReportGenerator:
    """Class for generating interactive HTML reports from BLAST results"""
    
    def __init__(self, output_dir: str = "output/reports", debug: bool = False):
        """
        Initialize report generator
        
        Args:
            output_dir (str): Directory to save reports
            debug (bool): Enable debug mode for verbose output
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.debug = debug
        self.logger = logging.getLogger(__name__)
        
        # Color schemes for consistency
        self.color_schemes = {
            'stress_coverage': 'Viridis',
            'gene_functions': 'Set3',
            'product_types': 'Pastel1'
        }
        
        # Stress category colors for genome map
        self.stress_colors = {
            'None': '#E8E8E8',
            'Drought': '#D2691E',
            'Salt': '#4169E1',
            'Nutrient limitation': '#32CD32',
            'Cadmium': '#DC143C',
            'Nickel': '#9932CC',
            'Aluminium': '#FF8C00',
            'Unknown': '#696969'
        }
    
    def _parse_gbk_genes(self, gbk_path: Path) -> pd.DataFrame:
        """Parse genes from GenBank file"""
        genes = []
        try:
            for record in SeqIO.parse(gbk_path, "genbank"):
                for feature in record.features:
                    if feature.type == "CDS":
                        gene_id = feature.qualifiers.get("locus_tag", [""])[0]
                        if not gene_id:
                            gene_id = feature.qualifiers.get("protein_id", [""])[0]
                        if not gene_id:
                            gene_id = f"gene_{len(genes)+1}"
                        
                        start = int(feature.location.start)
                        end = int(feature.location.end)
                        strand = feature.location.strand
                        product = feature.qualifiers.get("product", ["hypothetical protein"])[0]
                        genes.append({
                            "qseqid": gene_id,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "product": product,
                            "contig": record.id
                        })
        except Exception as e:
            self.logger.warning(f"Error parsing GBK file {gbk_path}: {e}")
            return pd.DataFrame()
        
        if not genes:
            self.logger.warning(f"No CDS features found in {gbk_path}")
            return pd.DataFrame()
        
        self.logger.info(f"Parsed {len(genes)} genes from {gbk_path}")
        return pd.DataFrame(genes)
    
    def _create_id_mapping_from_fasta(self, sample_name: str, genes_df: pd.DataFrame) -> dict:
        """Create mapping from FASTA IDs to GenBank locus_tags by matching protein sequences
        Returns: dict mapping FASTA ID -> GenBank locus_tag"""
        fasta_path = Path("input") / f"{sample_name}.faa"
        if not fasta_path.exists():
            self.logger.warning(f"FASTA file not found: {fasta_path}")
            return {}
        
        # Load GenBank translations from genes_df
        gbk_translations = {}
        for _candidate in [
            Path("output/gbk") / f"{sample_name}.gbk",
            Path("input") / f"{sample_name}.gbk",
            Path("db") / f"{sample_name}.gbk",
        ]:
            if _candidate.exists():
                gbk_path = _candidate
                break
        else:
            self.logger.warning(f"No GenBank file found for translations: {sample_name}")
            return {}
        try:
            for record in SeqIO.parse(gbk_path, "genbank"):
                for feature in record.features:
                    if feature.type == "CDS":
                        locus = feature.qualifiers.get("locus_tag", [""])[0]
                        translation = feature.qualifiers.get("translation", [""])[0]
                        if locus and translation:
                            gbk_translations[translation] = locus
        except Exception as e:
            self.logger.warning(f"Error loading GenBank translations: {e}")
            return {}
        
        # Load FASTA sequences and match
        id_mapping = {}
        try:
            for record in SeqIO.parse(fasta_path, "fasta"):
                fasta_id = record.id
                fasta_seq = str(record.seq)
                # Match by sequence
                if fasta_seq in gbk_translations:
                    id_mapping[fasta_id] = gbk_translations[fasta_seq]
        except Exception as e:
            self.logger.warning(f"Error creating ID mapping: {e}")
            return {}
        
        self.logger.info(f"Created ID mapping for {len(id_mapping)} genes")
        return id_mapping
    
    def _format_dataframe_for_table(self, df: pd.DataFrame) -> list:
        """Format DataFrame for JSON serialization, properly handling e-values"""
        df_copy = df.copy()
        
        # Format e-value column if it exists
        if 'evalue' in df_copy.columns:
            df_copy['evalue'] = df_copy['evalue'].apply(
                lambda x: f"{float(x):.2e}" if pd.notna(x) else "N/A"
            )
        
        # Convert to records
        return df_copy.to_dict('records')
    
    def _create_genome_map(self, df_merged: pd.DataFrame, genes_df: pd.DataFrame, sample_name: str) -> tuple[str, str]:
        """Create interactive genome map showing all genes and highlighting BLAST hits"""
        if genes_df.empty:
            return '<p>Genome map not available (no GenBank file found)</p>'
        
        self.logger.info(f"Creating genome map: {len(df_merged)} BLAST hits, {len(genes_df)} genes from GBK")
        self.logger.info(f"df_merged columns: {df_merged.columns.tolist()}")
        self.logger.info(f"Hits with 'start' column: {df_merged['start'].notna().sum() if 'start' in df_merged.columns else 'NO START COLUMN'}")
        
        # Create comprehensive dataset for visualization
        viz_data = []
        
        # Add all genes from GBK (background genes)
        for _, gene in genes_df.iterrows():
            gene_data = {
                'qseqid': gene['qseqid'],
                'start': gene['start'],
                'end': gene['end'],
                'midpoint': (gene['start'] + gene['end']) / 2,
                'strand': gene['strand'],
                'product': gene['product'],
                'contig': gene['contig'],
                'gene_type': 'Background Gene',
                'stress_category': 'None',
                'has_blast_hit': False,
                'pident': 0,
                'bitscore': 5,
                'evalue': 1,
                'gene_function': 'Unknown',
                'product_type': 'Unknown'
            }
            viz_data.append(gene_data)
        
        # Update with BLAST hit information - keep BEST hit per gene (for genome map visualization)
        # Note: Full hit data is still available in the detailed tables
        blast_hits = {}  # Stores best hit per GenBank locus_tag
        for _, hit in df_merged.iterrows():
            if 'start' in hit and pd.notna(hit['start']):
                bitscore = hit.get('bitscore', 50)
                if pd.isna(bitscore) or bitscore == '' or bitscore is None:
                    bitscore = 50
                else:
                    bitscore = float(bitscore)
                
                # Use GenBank ID (gbk_id) if available, otherwise use qseqid
                gene_id = hit.get('gbk_id', hit['qseqid'])
                if pd.isna(gene_id):
                    continue
                
                hit_info = {
                    'stress_category': hit.get('Stress', 'Unknown'),
                    'pident': float(hit.get('pident', 0)) if pd.notna(hit.get('pident')) else 0,
                    'bitscore': bitscore,
                    'evalue': float(hit.get('evalue', 1)) if pd.notna(hit.get('evalue')) else 1,
                    'gene_function': _pathway_label(hit),
                    'product_type': hit.get('Product type', 'Unknown'),
                    'sseqid': hit.get('sseqid', 'Unknown')
                }
                
                # Keep only the best hit per gene (highest bitscore)
                if gene_id not in blast_hits or bitscore > blast_hits[gene_id]['bitscore']:
                    blast_hits[gene_id] = hit_info
        
        self.logger.info(f"Found {len(blast_hits)} genes with BLAST hits (genome map)")
        
        # Update viz_data with best hit information
        for gene_data in viz_data:
            if gene_data['qseqid'] in blast_hits:
                hit_info = blast_hits[gene_data['qseqid']]
                gene_data.update({
                    'gene_type': 'BLAST Hit',
                    'stress_category': hit_info['stress_category'],
                    'has_blast_hit': True,
                    'pident': hit_info['pident'],
                    'bitscore': max(hit_info['bitscore'], 10),
                    'evalue': hit_info['evalue'],
                    'sseqid': hit_info['sseqid'],
                    'gene_function': hit_info['gene_function'],
                    'product_type': hit_info['product_type']
                })
        
        # Convert to DataFrame
        viz_df = pd.DataFrame(viz_data)
        
        # Clean up data types
        viz_df['bitscore'] = pd.to_numeric(viz_df['bitscore'], errors='coerce').fillna(5).clip(lower=1)
        viz_df['pident'] = pd.to_numeric(viz_df['pident'], errors='coerce').fillna(0)
        viz_df['evalue'] = pd.to_numeric(viz_df['evalue'], errors='coerce').fillna(1)
        
        # Sort by genomic position
        viz_df = viz_df.sort_values('start')
        
        # Create the genome map using go.Figure for precise control
        fig = go.Figure()
        
        # First, add ALL genes as a background layer (gray circles)
        # This ensures complete genomic context is visible
        bg_customdata = list(zip(
            viz_df['qseqid'].tolist(),
            viz_df['product'].tolist(),
            viz_df['start'].astype(int).tolist(),
            viz_df['end'].astype(int).tolist(),
            viz_df['contig'].fillna('').tolist()
        ))
        
        fig.add_trace(go.Scattergl(
            x=viz_df['midpoint'].tolist(),
            y=[1] * len(viz_df),
            mode='markers',
            name='All Genes (Background)',
            marker=dict(
                color='#d3d3d3',  # Light gray
                size=3,
                sizemode='area',
                sizeref=0.5,
                sizemin=2,
                symbol='circle'
            ),
            customdata=bg_customdata,
            hoverinfo='skip',  # Don't show hover for background - let BLAST hits show through
            showlegend=True
        ))
        
        # Then, overlay BLAST hits as colored diamonds
        # Group by stress category and gene type for legend
        for (stress, gene_type), group in viz_df.groupby(['stress_category', 'gene_type']):
            # Skip background genes as we already have a comprehensive background layer
            if gene_type == 'Background Gene':
                continue
                
            color = self.stress_colors.get(stress, '#808080')
            symbol = 'diamond'
            
            # Scale bitscore to larger marker sizes with dramatic range (25-100 pixels)
            min_size, max_size = 25, 100
            bitscore_values = group['bitscore'].clip(lower=5, upper=500)
            sizes = (min_size + (bitscore_values - 5) / (500 - 5) * (max_size - min_size)).tolist()
            
            # Convert strand to direction labels
            direction_labels = ['Forward' if s == 1 else 'Reverse' for s in group['strand'].astype(int).tolist()]
            
            # Prepare customdata as list of tuples
            customdata_list = list(zip(
                group['qseqid'].tolist(),
                group['product'].tolist(),
                group['start'].astype(int).tolist(),
                group['end'].astype(int).tolist(),
                direction_labels,
                group['pident'].astype(float).tolist(),
                group['gene_function'].tolist(),
                group['product_type'].tolist(),
                group['stress_category'].tolist(),
                group['sseqid'].fillna('Unknown').tolist() if 'sseqid' in group.columns else ['Unknown'] * len(group),
                group['bitscore'].astype(float).tolist(),
                group['evalue'].astype(float).tolist(),
                group['contig'].fillna('').tolist()
            ))
            
            # Hover template for BLAST hits
            hover_template = ('<b>Gene ID:</b> %{customdata[0]}<br>' +
                            '<b>Gene Annotation:</b> %{customdata[1]}<br>' +
                            '<b>MicroStressDB Gene:</b> %{customdata[9]}<br>' +
                            '<b>MicroStressDB Predicted Function:</b> %{customdata[6]}<br>' +
                            '<b>Product Type:</b> %{customdata[7]}<br>' +
                            '<b>Stress Category:</b> %{customdata[8]}<br>' +
                            '<b>Identity:</b> %{customdata[5]:.1f}%<br>' +
                            '<b>Bitscore:</b> %{customdata[10]:.1f}<br>' +
                            '<b>E-value:</b> %{customdata[11]:.2e}<br>' +
                            '<b>Start:</b> %{customdata[2]}<br>' +
                            '<b>End:</b> %{customdata[3]}<br>' +
                            '<b>Gene Direction:</b> %{customdata[4]}<br>' +
                            '<extra></extra>')
            
            fig.add_trace(go.Scattergl(
                x=group['midpoint'].tolist(),
                y=[1] * len(group),
                mode='markers',
                name=f"{stress}",
                marker=dict(
                    color=color,
                    size=sizes,
                    sizemode='area',
                    sizeref=0.5,
                    sizemin=4,
                    symbol='diamond'
                ),
                customdata=customdata_list,
                hovertemplate=hover_template,
                showlegend=True
            ))
        
        # Customize the plot
        fig.update_layout(
            title=f'Interactive Genome Map - {sample_name}',
            xaxis=dict(title='Genomic Position (bp)', showgrid=True),
            yaxis=dict(
                title='',
                visible=False,
                showticklabels=False,
                range=[0.5, 1.5]
            ),
            height=500,
            width=1200,
            showlegend=True,
            legend=dict(
                title=dict(text='Stress Category'),
                tracegroupgap=0,
                itemsizing='constant',
                orientation='h',
                yanchor='bottom',
                y=1.05,
                xanchor='right',
                x=1
            ),
            margin=dict(l=50, r=50, t=150, b=80)
        )
        
        # Prepare data for interactive table - only BLAST hits
        blast_hits_data = viz_df[viz_df['has_blast_hit'] == True].copy()
        
        # Group by stress category
        data_by_stress = {}
        for stress, group in blast_hits_data.groupby('stress_category'):
            # Create DataFrame with only needed columns
            table_df = pd.DataFrame({
                'qseqid': group['qseqid'],
                'sseqid': '',  # Not available in genome map context
                'Gene Function': group['gene_function'],
                'Product type': group['product_type'],
                'pident': group['pident'].round(2),
                'qcovs': '',  # Not available
                'evalue': group['evalue'],
                'bitscore': group['bitscore'].round(2),
                'Stress': group['stress_category']
            })
            data_by_stress[stress] = self._format_dataframe_for_table(table_df)
        
        data_by_stress['__contigs__'] = sorted(
            viz_df['contig'].dropna().astype(str).unique().tolist()
        )
        return pio.to_html(fig, full_html=False, include_plotlyjs=False), json.dumps(data_by_stress)
    
    def _create_genome_map_by_gene(self, sample_name: str, df_merged: pd.DataFrame, gbk_genes: list, df_pathway=None) -> tuple:
        """Create genome map visualization colored by gene function instead of individual stress gene
        Returns: (plot_html, data_json)"""
        # Build sseqid -> is_pathway_complete lookup from df_pathway
        sseqid_complete = {}  # default True (single gene / always show)
        if df_pathway is not None and not df_pathway.empty and 'sseqid' in df_pathway.columns:
            cols_needed = [c for c in ['sseqid', 'is_pathway', 'pathway_completeness'] if c in df_pathway.columns]
            if cols_needed:
                for _, _row in df_pathway.drop_duplicates('sseqid')[cols_needed].iterrows():
                    _is_pw = bool(_row.get('is_pathway', False))
                    _comp  = float(_row.get('pathway_completeness', 0.0))
                    sseqid_complete[str(_row['sseqid'])] = (not _is_pw) or (_comp >= 100.0)

        fig = go.Figure()
        
        # Prepare visualization data
        viz_data = []
        for gene in gbk_genes:
            gene_data = {
                'qseqid': gene['locus_tag'],
                'product': gene.get('product', 'hypothetical protein'),
                'start': gene['start'],
                'end': gene['end'],
                'strand': gene['strand'],
                'midpoint': (gene['start'] + gene['end']) / 2,
                'contig': gene.get('contig', ''),
                'gene_type': 'Background',
                'stress_category': 'None',
                'has_blast_hit': False,
                'pident': 0,
                'bitscore': 0,
                'evalue': 1,
                'gene_function': 'None',
                'product_type': 'None',
                'sseqid': 'None',
                'gene_name': 'None',
                'is_pathway_complete': True
            }
            viz_data.append(gene_data)
        
        # Update with BLAST hit information - keep BEST hit per qseqid (for genome map visualization)
        # Note: Full hit data is still available in the detailed tables
        blast_hits = {}  # Stores best hit per GenBank locus_tag
        for _, hit in df_merged.iterrows():
            if 'start' in hit and pd.notna(hit['start']):
                bitscore = hit.get('bitscore', 50)
                if pd.isna(bitscore) or bitscore == '' or bitscore is None:
                    bitscore = 50
                else:
                    bitscore = float(bitscore)
                
                # Use GenBank ID (gbk_id) if available, otherwise use qseqid
                gene_id = hit.get('gbk_id', hit['qseqid'])
                if pd.isna(gene_id):
                    continue
                
                _sid = str(hit.get('sseqid', 'Unknown'))
                hit_info = {
                    'stress_category': hit.get('Stress', 'Unknown'),
                    'pident': float(hit.get('pident', 0)) if pd.notna(hit.get('pident')) else 0,
                    'bitscore': bitscore,
                    'evalue': float(hit.get('evalue', 1)) if pd.notna(hit.get('evalue')) else 1,
                    'gene_function': _pathway_label(hit),
                    'product_type': hit.get('Product type', 'Unknown'),
                    'sseqid': hit.get('sseqid', 'Unknown'),
                    'gene_name': hit.get('Gene', hit.get('sseqid', 'Unknown')),
                    'is_pathway_complete': sseqid_complete.get(_sid, True)
                }
                
                # Keep only the best hit per gene (highest bitscore)
                if gene_id not in blast_hits or bitscore > blast_hits[gene_id]['bitscore']:
                    blast_hits[gene_id] = hit_info
        
        # Update viz_data with best hit information
        for gene_data in viz_data:
            if gene_data['qseqid'] in blast_hits:
                hit_info = blast_hits[gene_data['qseqid']]
                gene_data.update({
                    'gene_type': 'BLAST Hit',
                    'stress_category': hit_info['stress_category'],
                    'has_blast_hit': True,
                    'pident': hit_info['pident'],
                    'bitscore': max(hit_info['bitscore'], 10),
                    'evalue': hit_info['evalue'],
                    'sseqid': hit_info['sseqid'],
                    'gene_name': hit_info['gene_name'],
                    'gene_function': hit_info['gene_function'],
                    'product_type': hit_info['product_type'],
                    'is_pathway_complete': hit_info['is_pathway_complete']
                })
        
        viz_df = pd.DataFrame(viz_data)
        
        # Generate colors grouped by gene_function
        blast_hits_only = viz_df[viz_df['has_blast_hit'] == True]
        unique_funcs = blast_hits_only['gene_function'].replace('None', 'Unknown').unique()
        colors = self._generate_color_palette(len(unique_funcs))
        gene_colors = dict(zip(unique_funcs, colors))
        
        # First, add ALL genes as a background layer (light gray circles, never filtered)
        bg_customdata = list(zip(
            viz_df['qseqid'].tolist(),
            viz_df['product'].tolist(),
            viz_df['start'].astype(int).tolist(),
            viz_df['end'].astype(int).tolist(),
            viz_df['contig'].fillna('').tolist()
        ))
        
        fig.add_trace(go.Scattergl(
            x=viz_df['midpoint'].tolist(),
            y=[1] * len(viz_df),
            mode='markers',
            name='All Genes (Background)',
            marker=dict(
                color='#d3d3d3',
                size=3,
                symbol='circle'
            ),
            customdata=bg_customdata,
            hoverinfo='skip',  # Don't show hover for background - let BLAST hits show through
            showlegend=True
        ))
        
        # Then add BLAST hits as colored diamonds on top
        # Plot genes grouped by gene_function and gene_type
        viz_df['gene_function'] = viz_df['gene_function'].replace('None', 'Unknown')
        for (gene_function, gene_type), group in viz_df.groupby(['gene_function', 'gene_type']):
            # Skip background genes - they're already shown in the comprehensive background layer
            if gene_type == 'Background':
                continue
            
            # All remaining traces are BLAST hits - colored diamonds grouped by gene function
            color = gene_colors.get(gene_function, '#808080')
            # Scale bitscore to larger marker sizes with dramatic range (25-100 pixels)
            min_size, max_size = 25, 100
            bitscore_values = group['bitscore'].clip(lower=5, upper=500)
            sizes = (min_size + (bitscore_values - 5) / (500 - 5) * (max_size - min_size)).tolist()
            
            direction_labels = ['Forward' if s == 1 else 'Reverse' for s in group['strand'].astype(int).tolist()]
            
            customdata_list = list(zip(
                group['qseqid'].tolist(),
                group['product'].tolist(),
                group['start'].astype(int).tolist(),
                group['end'].astype(int).tolist(),
                direction_labels,
                group['pident'].astype(float).tolist(),
                group['gene_function'].tolist(),
                group['product_type'].tolist(),
                group['stress_category'].tolist(),
                group['sseqid'].fillna('Unknown').tolist() if 'sseqid' in group.columns else ['Unknown'] * len(group),
                group['bitscore'].astype(float).tolist(),
                group['evalue'].astype(float).tolist(),
                group['contig'].fillna('').tolist(),
                group['is_pathway_complete'].apply(lambda v: 1 if bool(v) else 0).tolist()
            ))
            
            # All are BLAST hits
            hover_template = ('<b>Gene ID:</b> %{customdata[0]}<br>' +
                            '<b>Gene Annotation:</b> %{customdata[1]}<br>' +
                            '<b>MicroStressDB Gene:</b> %{customdata[9]}<br>' +
                            '<b>Function:</b> %{customdata[6]}<br>' +
                            '<b>Product Type:</b> %{customdata[7]}<br>' +
                            '<b>Stress Category:</b> %{customdata[8]}<br>' +
                            '<b>Identity:</b> %{customdata[5]:.1f}%<br>' +
                            '<b>Bitscore:</b> %{customdata[10]:.1f}<br>' +
                            '<b>E-value:</b> %{customdata[11]:.2e}<br>' +
                            '<b>Contig:</b> %{customdata[12]}<br>' +
                            '<b>Start:</b> %{customdata[2]}<br>' +
                            '<b>End:</b> %{customdata[3]}<br>' +
                            '<b>Gene Direction:</b> %{customdata[4]}<br>' +
                            '<extra></extra>')
            
            fig.add_trace(go.Scattergl(
                x=group['midpoint'].tolist(),
                y=[1] * len(group),
                mode='markers',
                name=gene_function,  # Use gene_function for legend
                marker=dict(
                    color=color,
                    size=sizes,
                    sizemode='area',
                    sizeref=0.5,
                    sizemin=4,
                    symbol='diamond'
                ),
                customdata=customdata_list,
                hovertemplate=hover_template,
                showlegend=True
            ))
        
        fig.update_layout(
            title=f'Interactive Genome Map - {sample_name} (Colored by Gene)',
            xaxis=dict(title='Genomic Position (bp)', showgrid=True),
            yaxis=dict(
                title='',
                visible=False,
                showticklabels=False,
                range=[0.5, 1.5]
            ),
            height=500,
            width=1200,
            showlegend=True,
            legend=dict(
                title=dict(text='Gene Function'),
                tracegroupgap=0,
                itemsizing='constant',
                orientation='v',
                yanchor='top',
                y=1,
                xanchor='left',
                x=1.02
            ),
            margin=dict(l=50, r=250, t=100, b=50)
        )
        
        # Prepare data for interactive table - grouped by gene
        blast_hits_data = viz_df[viz_df['has_blast_hit'] == True].copy()
        
        data_by_gene = {}
        for func, group in blast_hits_data.groupby('gene_function'):
            table_df = pd.DataFrame({
                'qseqid': group['qseqid'],
                'sseqid': group['sseqid'],
                'Gene Function': group['gene_function'],
                'Product type': group['product_type'],
                'pident': group['pident'].round(2),
                'qcovs': '',
                'evalue': group['evalue'],
                'bitscore': group['bitscore'].round(2),
                'Stress': group['stress_category']
            })
            data_by_gene[func] = self._format_dataframe_for_table(table_df)

        data_by_gene['__contigs__'] = sorted(
            viz_df['contig'].dropna().astype(str).unique().tolist()
        )
        return pio.to_html(fig, full_html=False, include_plotlyjs=False), json.dumps(data_by_gene)
    
    def _process_pathways(self, df: pd.DataFrame, df_meta: pd.DataFrame) -> pd.DataFrame:
        """Process pathways: only keep pathways where all gene numbers are present.
        Considers orthologues: if multiple genes have the same pathway + gene number,
        finding any one of them counts as that step being present.
        For complete pathways, use the worst-performing gene's best hit.
        
        Returns: DataFrame with pathway-level aggregation added
        """
        from utils.pathway_analysis import PathwayAnalyzer
        
        if 'Pathway' not in df.columns:
            self.logger.warning("No Pathway column found in data")
            return df
        
        # Initialize pathway analyzer
        try:
            pathway_analyzer = PathwayAnalyzer(df_meta)
        except Exception as e:
            self.logger.warning(f"Could not initialize pathway analyzer: {str(e)}")
            return df
        
        # Identify pathways (non-empty, non-NaN values)
        df_copy = df.copy()
        df_copy['Pathway'] = df_copy['Pathway'].fillna('')
        df_copy['Pathway'] = df_copy['Pathway'].astype(str).str.strip()
        
        # Separate non-pathway genes (empty pathway) from pathway genes
        non_pathway_mask = (df_copy['Pathway'] == '') | (df_copy['Pathway'] == 'nan')
        df_non_pathway = df_copy[non_pathway_mask].copy()
        df_pathway_genes = df_copy[~non_pathway_mask].copy()
        
        if len(df_pathway_genes) == 0:
            # Mark non-pathway genes with proper flags
            df_non_pathway['pathway_hit_count'] = df_non_pathway.groupby('sseqid')['sseqid'].transform('count')
            df_non_pathway['pathway_genes'] = ''
            df_non_pathway['is_pathway'] = False
            df_non_pathway['pathway_completeness'] = 0.0
            df_non_pathway['pathway_steps_complete'] = 0
            df_non_pathway['pathway_total_steps'] = 0
            return df_non_pathway
        
        # Filter out genes from pathways with missing gene numbers (total_steps == 0)
        # These should be treated as non-pathway genes since the pathway is not properly configured
        genes_to_reclassify = []
        for pathway_name in df_pathway_genes['Pathway'].unique():
            # Check if pathway exists in structure
            if pathway_name not in pathway_analyzer.pathway_structure:
                # Pathway not in structure at all - treat as unconfigured
                self.logger.warning(f"Pathway '{pathway_name}' not found in pathway structure. Treating genes as single genes.")
                genes_to_reclassify.append(pathway_name)
            elif pathway_analyzer.pathway_structure[pathway_name]['total_steps'] == 0:
                # Pathway exists but has no gene numbers configured
                self.logger.warning(f"Pathway '{pathway_name}' has no gene numbers configured (total_steps=0). Treating genes as single genes.")
                genes_to_reclassify.append(pathway_name)
        
        # Move unconfigured pathway genes to non-pathway category
        if genes_to_reclassify:
            reclassify_mask = df_pathway_genes['Pathway'].isin(genes_to_reclassify)
            df_reclassified = df_pathway_genes[reclassify_mask].copy()
            df_pathway_genes = df_pathway_genes[~reclassify_mask].copy()
            df_non_pathway = pd.concat([df_non_pathway, df_reclassified], ignore_index=True)
            self.logger.info(f"Reclassified {len(df_reclassified)} genes from unconfigured pathways to single genes")
        
        if len(df_pathway_genes) == 0:
            # All pathway genes were reclassified - mark non-pathway genes and return
            df_non_pathway['pathway_hit_count'] = df_non_pathway.groupby('sseqid')['sseqid'].transform('count')
            df_non_pathway['pathway_genes'] = ''
            df_non_pathway['is_pathway'] = False
            df_non_pathway['pathway_completeness'] = 0.0
            df_non_pathway['pathway_steps_complete'] = 0
            df_non_pathway['pathway_total_steps'] = 0
            return df_non_pathway
        
        # Get unique accession IDs found
        found_accessions = df_copy['sseqid'].unique().tolist()
        
        # Convert accession IDs to Gene names for pathway completeness check
        # The pathway structure uses Gene names (AAO3, NCED1, etc.), not accession IDs
        # Use cached mapping from pathway analyzer for speed
        accession_to_gene = pathway_analyzer.accession_to_gene
        found_genes = [accession_to_gene.get(acc) for acc in found_accessions if acc in accession_to_gene]
        found_genes = [g for g in found_genes if g is not None]  # Remove None values
        
        # Get pathway completeness
        pathway_completeness = pathway_analyzer.get_pathway_completeness(found_genes)
        
        # For each pathway, check if all gene numbers are present
        pathway_results = []
        incomplete_pathway_results = []
        
        for pathway_name in df_pathway_genes['Pathway'].unique():
            # Get pathway info from analyzer
            pathway_info = pathway_completeness[pathway_completeness['pathway'] == pathway_name]
            
            if pathway_info.empty:
                self.logger.warning(f"No pathway info found for: {pathway_name}")
                continue
            
            pathway_row = pathway_info.iloc[0]
            
            # Check if pathway is complete
            if pathway_row['is_complete']:
                # All gene numbers present - keep best hit for each unique gene (orthologue)
                steps_complete = int(pathway_row['steps_complete'])
                self.logger.info(f"Pathway '{pathway_name}': Complete - all {steps_complete} steps present")
                
                # Get all hits for this pathway
                pathway_hits = df_pathway_genes[df_pathway_genes['Pathway'] == pathway_name].copy()
                
                # Convert numeric columns for proper sorting
                pathway_hits['pident'] = pd.to_numeric(pathway_hits['pident'], errors='coerce')
                pathway_hits['evalue'] = pd.to_numeric(pathway_hits['evalue'], errors='coerce')
                pathway_hits['qcovs'] = pd.to_numeric(pathway_hits['qcovs'], errors='coerce')
                pathway_hits['bitscore'] = pd.to_numeric(pathway_hits['bitscore'], errors='coerce')
                
                # For each unique gene (sseqid), keep only the best hit based on bitscore
                best_hits_per_gene = []
                for gene in pathway_hits['sseqid'].unique():
                    gene_hits = pathway_hits[pathway_hits['sseqid'] == gene].copy()
                    
                    # Get best hit: highest bitscore (primary), then highest pident, lowest evalue, highest coverage
                    best_hit_idx = gene_hits.sort_values(
                        by=['bitscore', 'pident', 'evalue', 'qcovs'],
                        ascending=[False, False, True, False]
                    ).index[0]
                    
                    best_hit = gene_hits.loc[best_hit_idx].copy()
                    best_hit['pathway_hit_count'] = len(gene_hits)  # Number of hits for this gene
                    best_hits_per_gene.append(best_hit)
                
                # Add pathway metadata to all best hits
                for hit in best_hits_per_gene:
                    hit['pathway_genes'] = ', '.join(sorted(pathway_hits['sseqid'].unique()))
                    hit['is_pathway'] = True
                    hit['pathway_completeness'] = 100.0
                    hit['pathway_steps_complete'] = steps_complete
                    hit['pathway_total_steps'] = int(pathway_row['total_steps'])
                    pathway_results.append(hit)
            else:
                # Not all gene numbers present - keep best hit for each unique gene with incomplete status
                steps_complete = int(pathway_row['steps_complete'])
                total_steps = int(pathway_row['total_steps'])
                steps_missing = total_steps - steps_complete
                self.logger.info(f"Pathway '{pathway_name}': Incomplete - {steps_complete}/{total_steps} steps ({pathway_row['completeness_pct']:.1f}%), missing {steps_missing} steps")
                
                # Get all hits for this incomplete pathway
                pathway_hits = df_pathway_genes[df_pathway_genes['Pathway'] == pathway_name].copy()
                
                # Convert numeric columns for proper sorting
                pathway_hits['pident'] = pd.to_numeric(pathway_hits['pident'], errors='coerce')
                pathway_hits['evalue'] = pd.to_numeric(pathway_hits['evalue'], errors='coerce')
                pathway_hits['qcovs'] = pd.to_numeric(pathway_hits['qcovs'], errors='coerce')
                pathway_hits['bitscore'] = pd.to_numeric(pathway_hits['bitscore'], errors='coerce')
                
                # For each unique gene (sseqid), keep only the best hit based on bitscore
                best_hits_incomplete = []
                for gene in pathway_hits['sseqid'].unique():
                    gene_hits = pathway_hits[pathway_hits['sseqid'] == gene].copy()
                    
                    # Get best hit: highest bitscore (primary), then highest pident, lowest evalue, highest coverage
                    best_hit_idx = gene_hits.sort_values(
                        by=['bitscore', 'pident', 'evalue', 'qcovs'],
                        ascending=[False, False, True, False]
                    ).index[0]
                    
                    best_hit = gene_hits.loc[best_hit_idx].copy()
                    best_hit['pathway_hit_count'] = len(gene_hits)  # Number of hits for this gene
                    best_hit['pathway_genes'] = ', '.join(sorted(pathway_hits['sseqid'].unique()))
                    best_hit['is_pathway'] = True
                    best_hit['pathway_completeness'] = 0.0  # Mark as incomplete
                    best_hit['pathway_steps_complete'] = steps_complete
                    best_hit['pathway_total_steps'] = total_steps
                    best_hits_incomplete.append(best_hit)
                
                # Add all best hits from this incomplete pathway
                incomplete_pathway_results.extend(best_hits_incomplete)
        
        # Mark non-pathway genes
        df_non_pathway['pathway_hit_count'] = df_non_pathway.groupby('sseqid')['sseqid'].transform('count')
        df_non_pathway['pathway_genes'] = ''
        df_non_pathway['is_pathway'] = False
        df_non_pathway['pathway_completeness'] = 0.0
        df_non_pathway['pathway_steps_complete'] = 0
        df_non_pathway['pathway_total_steps'] = 0
        
        # Combine results
        result_dfs = [df_non_pathway]
        if pathway_results:
            df_pathway_complete = pd.DataFrame(pathway_results)
            result_dfs.append(df_pathway_complete)
        if incomplete_pathway_results:
            df_pathway_incomplete = pd.DataFrame(incomplete_pathway_results)
            result_dfs.append(df_pathway_incomplete)
        
        result = pd.concat(result_dfs, ignore_index=True)
        
        return result
    
    def generate_report(self, df: pd.DataFrame, df_meta: pd.DataFrame, 
                       sample_name: str, output_file: Optional[str] = None) -> str:
        """
        Generate comprehensive HTML report for a sample
        
        Args:
            df (pd.DataFrame): Merged BLAST results with metadata
            df_meta (pd.DataFrame): Metadata DataFrame with stress gene information
            sample_name (str): Name of the sample being analyzed
            output_file (str, optional): Custom output file path
            
        Returns:
            str: Path to generated report file
        """
        if self.debug:
            self.logger.info(f"Generating report for {sample_name}...")
        
        # Create samples subdirectory
        samples_dir = self.output_dir / "samples"
        samples_dir.mkdir(parents=True, exist_ok=True)
        
        # Set output file path (now in samples subfolder)
        if output_file is None:
            output_file = samples_dir / f"{sample_name}_report.html"
        else:
            output_file = Path(output_file)
        
        # Check if data is empty
        if df.empty:
            self.logger.warning(f"No data for {sample_name}. Creating empty report.")
            self._create_empty_report(sample_name, output_file)
            return str(output_file)
        
        try:
            # Process pathways
            df_processed = self._process_pathways(df, df_meta)
            
            # Keep original df for genome map and identity vs bitscore (show all genes)
            # Deduplicate to best hit per (qseqid, sseqid) to reduce plot/table size
            df_for_individual_genes = df.copy()
            if 'bitscore' in df_for_individual_genes.columns and \
               'qseqid' in df_for_individual_genes.columns and \
               'sseqid' in df_for_individual_genes.columns:
                df_for_individual_genes['_bs'] = pd.to_numeric(
                    df_for_individual_genes['bitscore'], errors='coerce').fillna(0)
                df_for_individual_genes = (
                    df_for_individual_genes
                    .sort_values('_bs', ascending=False)
                    .drop(columns=['_bs'])
                    .drop_duplicates(subset=['qseqid', 'sseqid'])
                )

            # Generate all visualizations
            plots, plot_data = self._generate_all_plots(df_processed, df_for_individual_genes, df_meta, sample_name)
            
            # Generate summary statistics using processed data (for consistency with visualizations)
            summary_stats = self._calculate_summary_statistics(df_processed, df_meta)
            
            # Create data table
            data_table_html = self._create_data_table(df)
            
            # Generate complete HTML report (pass df_processed which has pathway_completeness)
            html_content = self._create_html_report(
                sample_name, plots, summary_stats, data_table_html, plot_data, df_processed
            )

            # Use online logo URL — no local file needed
            html_content = html_content.replace("{LOGO_DATA_URI}",
                "https://carrionlab.com/wp-content/uploads/2021/05/final_logo-removebg.png")

            # Save report
            with open(output_file, 'w', encoding='utf-8') as f:
                f.write(html_content)
            
            # Logo loaded from online URL
            
            self.logger.info(f"Report saved: {output_file}")
            return str(output_file)
            
        except Exception as e:
            self.logger.error(f"Failed to generate report for {sample_name}: {str(e)}")
            raise
    
    def _generate_all_plots(self, df_pathway: pd.DataFrame, df_genes: pd.DataFrame,
                           df_meta: pd.DataFrame, sample_name: str) -> tuple:
        """Generate all plot visualizations and return as HTML divs and data
        Args:
            df_pathway: DataFrame with pathway-level aggregation
            df_genes: DataFrame with all individual genes for genome map and identity plots
            df_meta: Metadata DataFrame
            sample_name: Sample name
        Returns: (plots_dict, data_dict)"""
        plots = {}
        data = {}
        
        # 0. Interactive Genome Map (if GenBank file available) - use all genes
        plots['genome_map'], data['genome_map'] = self._load_and_create_genome_map(df_genes, sample_name)
        plots['genome_map_by_gene'], data['genome_map_by_gene'] = self._load_and_create_genome_map_by_gene(df_genes, sample_name, df_pathway)
        
        # 1. Stress Category Coverage - use pathway-aggregated data
        plots['stress_coverage'], data['stress_coverage'] = self._create_stress_coverage_plot(df_pathway, df_meta)
        
        # 2. Identity vs Bitscore scatter plot - use all genes
        plots['identity_bitscore'], data['identity_bitscore'] = self._create_identity_bitscore_plot(df_genes)
        plots['identity_bitscore_by_gene'], data['identity_bitscore_by_gene'] = self._create_identity_bitscore_by_gene_plot(df_genes)
        
        # 3. Top Gene Functions - use pathway-aggregated data
        plots['gene_functions'], data['gene_functions'] = self._create_top_functions_plot(df_pathway, 'Gene Function')
        
        # 4. Top Product Types - use pathway-aggregated data
        plots['product_types'], data['product_types'] = self._create_top_functions_plot(df_pathway, 'Product type')
        
        # 5. E-value distribution - use all genes (individual gene level)
        plots['evalue_dist'], data['evalue_dist'] = self._create_evalue_distribution_plot(df_genes)
        
        # 6. Query coverage distribution - use all genes (individual gene level)
        plots['qcovs_dist'], data['qcovs_dist'] = self._create_qcovs_distribution_plot(df_genes)
        
        # Heatmap tab removed — skip computing stress_heatmap and evalue_heatmap
        
        # 9. Complete Pathways Identity vs Bitscore with clustering - use df_pathway which has pathway_completeness
        plots['pathway_clusters'], data['pathway_clusters'] = self._create_pathway_identity_bitscore_plot(df_pathway)
        
        return plots, data
    
    def _load_and_create_genome_map(self, df: pd.DataFrame, sample_name: str) -> tuple[str, str]:
        """Load GenBank file and create genome map
        Returns: (plot_html, data_json)"""
        # Try to find GenBank file in multiple locations
        possible_paths = [
            Path("output/gbk") / f"{sample_name}.gbk",
            Path("input") / f"{sample_name}.gbk",
            Path("db") / f"{sample_name}.gbk",
            Path("output") / f"{sample_name}.gbk"
        ]
        
        gbk_file = None
        for path in possible_paths:
            if path.exists():
                gbk_file = path
                self.logger.info(f"Found GenBank file: {gbk_file}")
                break
        
        if gbk_file is None:
            self.logger.warning(f"No GenBank file found for {sample_name}")
            return '<p>Genome map not available (no GenBank file found)</p>', '{}'
        
        # Parse GenBank file
        genes_df = self._parse_gbk_genes(gbk_file)
        
        if genes_df.empty:
            return '<p>Genome map not available (failed to parse GenBank file)</p>', '{}'
        
        # Create ID mapping by matching protein sequences from FASTA
        id_mapping = self._create_id_mapping_from_fasta(sample_name, genes_df)
        
        # Map BLAST qseqid to GenBank locus_tag
        if id_mapping:
            df_mapped = df.copy()
            df_mapped['gbk_id'] = df_mapped['qseqid'].map(id_mapping)
            
            # Merge gene coordinates using mapped IDs
            df_with_coords = df_mapped.merge(
                genes_df[['qseqid', 'start', 'end', 'strand', 'contig']], 
                left_on='gbk_id',
                right_on='qseqid',
                how='left',
                suffixes=('', '_gbk')
            )
            # Keep gbk_id (GenBank locus tag) and drop the duplicate qseqid_gbk
            df_with_coords = df_with_coords.drop(columns=['qseqid_gbk'])
            # gbk_id now contains the GenBank locus tag for matching
        else:
            # Fallback to direct merge if mapping fails
            df_with_coords = df.merge(
                genes_df[['qseqid', 'start', 'end', 'strand', 'contig']], 
                on='qseqid', 
                how='left'
            )
        
        # Create genome map (returns tuple)
        return self._create_genome_map(df_with_coords, genes_df, sample_name)
    
    def _load_and_create_genome_map_by_gene(self, df: pd.DataFrame, sample_name: str, df_pathway=None) -> tuple[str, str]:
        """Load GenBank file and create genome map colored by gene
        Returns: (plot_html, data_json)"""
        # Try to find GenBank file in multiple locations
        possible_paths = [
            Path("output/gbk") / f"{sample_name}.gbk",
            Path("input") / f"{sample_name}.gbk",
            Path("db") / f"{sample_name}.gbk",
            Path("output") / f"{sample_name}.gbk"
        ]
        
        gbk_file = None
        for path in possible_paths:
            if path.exists():
                gbk_file = path
                break
        
        if gbk_file is None:
            return '<p>Genome map not available (no GenBank file found)</p>', '{}'
        
        # Parse GenBank file
        genes_df = self._parse_gbk_genes(gbk_file)
        
        if genes_df.empty:
            return '<p>Genome map not available (failed to parse GenBank file)</p>', '{}'
        
        # Create ID mapping by matching protein sequences from FASTA
        id_mapping = self._create_id_mapping_from_fasta(sample_name, genes_df)
        
        # Map BLAST qseqid to GenBank locus_tag
        if id_mapping:
            df_mapped = df.copy()
            df_mapped['gbk_id'] = df_mapped['qseqid'].map(id_mapping)
            
            # Merge gene coordinates using mapped IDs
            df_with_coords = df_mapped.merge(
                genes_df[['qseqid', 'start', 'end', 'strand', 'contig']], 
                left_on='gbk_id',
                right_on='qseqid',
                how='left',
                suffixes=('', '_gbk')
            )
            # Keep gbk_id (GenBank locus tag) and drop the duplicate qseqid_gbk
            df_with_coords = df_with_coords.drop(columns=['qseqid_gbk'])
            # gbk_id now contains the GenBank locus tag for matching
        else:
            # Fallback to direct merge if mapping fails
            df_with_coords = df.merge(
                genes_df[['qseqid', 'start', 'end', 'strand', 'contig']], 
                on='qseqid', 
                how='left'
            )
        
        # Create genome map by gene
        gbk_genes_list = [{'locus_tag': row['qseqid'], 'start': row['start'], 'end': row['end'],
                           'strand': row['strand'], 'product': row.get('product', 'hypothetical protein'),
                           'contig': row.get('contig', '')}
                          for _, row in genes_df.iterrows()]
        return self._create_genome_map_by_gene(sample_name, df_with_coords, gbk_genes_list, df_pathway)
    
    def _create_stress_coverage_plot(self, df: pd.DataFrame, df_meta: pd.DataFrame) -> tuple:
        """Create stress category coverage bar plot with click interactivity
        Returns: (plot_html, data_json)"""
        # Filter out rows with missing Stress values
        df = df[df['Stress'].notna() & (df['Stress'] != '')].copy()
        df_meta = df_meta[df_meta['Stress'].notna() & (df_meta['Stress'] != '')].copy()
        
        # Calculate stress coverage percentages (unique genes)
        df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
        total_genes = df_meta.drop_duplicates(subset=['Name', 'Stress']).groupby('Stress')['Name'].count()
        matched_genes = df_unique.groupby('Stress')['sseqid'].nunique()
        
        df_perc = pd.DataFrame({
            'Total Genes': total_genes,
            'Matched Genes': matched_genes
        }).fillna(0)
        df_perc['% Matched'] = (df_perc['Matched Genes'] / df_perc['Total Genes'] * 100).clip(upper=100)
        df_perc = df_perc.sort_values('% Matched', ascending=False).reset_index()
        
        # Create figure with go.Bar for better control
        fig = go.Figure()
        
        # Prepare customdata as list of tuples
        customdata_list = list(zip(
            df_perc['Matched Genes'].astype(int),
            df_perc['Total Genes'].astype(int)
        ))
        
        fig.add_trace(go.Bar(
            x=df_perc['Stress'].tolist(),
            y=df_perc['% Matched'].tolist(),
            marker=dict(
                color=df_perc['% Matched'].tolist(),
                colorscale=self.color_schemes['stress_coverage'],
                showscale=True,
                colorbar=dict(title="% Matched Genes")
            ),
            text=[f"{p:.1f}%" for p in df_perc['% Matched']],
            textposition='auto',
            customdata=customdata_list,
            hovertemplate='<b>%{x}</b><br>' +
                         '% Matched: %{y:.1f}%<br>' +
                         'Matched Genes: %{customdata[0]}<br>' +
                         'Total Genes: %{customdata[1]}<br>' +
                         '<extra></extra>'
        ))
        
        fig.update_layout(
            title='Stress Category Coverage (%)',
            xaxis=dict(title='Stress Category', tickangle=-45),
            yaxis=dict(title='% Matched Genes'),
            height=600,
            width=1000,
            showlegend=False,
            margin=dict(l=50, r=50, t=80, b=150)
        )
        
        # Prepare data for table grouped by stress category
        table_cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
        if 'Gene Function' in df.columns:
            table_cols.append('Gene Function')
        if 'Product type' in df.columns:
            table_cols.append('Product type')
        if 'Stress' in df.columns:
            table_cols.append('Stress')
        available_cols = [col for col in table_cols if col in df.columns]
        
        data_dict = {}
        for stress in df_perc['Stress']:
            filtered_df = df[df['Stress'] == stress][available_cols]
            data_dict[stress] = self._format_dataframe_for_table(filtered_df)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_identity_bitscore_plot(self, df: pd.DataFrame) -> tuple:
        """Create percent identity vs bitscore scatter plot with click interactivity
        Returns: (plot_html, data_json)"""
        fig = go.Figure()
        
        if 'Stress' in df.columns:
            # Group by stress category for coloring
            for stress, group in df.groupby('Stress'):
                color = self.stress_colors.get(stress, '#808080')
                
                # Prepare customdata as list of tuples
                customdata_list = list(zip(
                    group['Gene Function'].fillna('Unknown').tolist(),
                    group['Name'].fillna('Unknown').tolist(),
                    group['qseqid'].tolist(),
                    group['evalue'].tolist(),
                    group['Stress'].tolist()
                ))
                
                fig.add_trace(go.Scattergl(
                    x=group['pident'].tolist(),
                    y=group['bitscore'].tolist(),
                    mode='markers',
                    name=stress,
                    marker=dict(
                        color=color,
                        size=8,
                        opacity=0.6
                    ),
                    customdata=customdata_list,
                    hovertemplate='<b>Function:</b> %{customdata[0]}<br>' +
                                 '<b>Gene:</b> %{customdata[1]}<br>' +
                                 '<b>Query ID:</b> %{customdata[2]}<br>' +
                                 '<b>Identity:</b> %{x:.1f}%<br>' +
                                 '<b>Bitscore:</b> %{y:.1f}<br>' +
                                 '<b>E-value:</b> %{customdata[3]:.2e}<br>' +
                                 '<b>Stress:</b> %{customdata[4]}<br>' +
                                 '<extra></extra>'
                ))
        else:
            # No stress category available
            customdata_list = list(zip(
                df['Gene Function'].fillna('Unknown').tolist() if 'Gene Function' in df.columns else ['Unknown'] * len(df),
                df['Name'].fillna('Unknown').tolist() if 'Name' in df.columns else ['Unknown'] * len(df),
                df['qseqid'].tolist(),
                df['evalue'].tolist()
            ))
            
            fig.add_trace(go.Scattergl(
                x=df['pident'].tolist(),
                y=df['bitscore'].tolist(),
                mode='markers',
                marker=dict(
                    color='blue',
                    size=8,
                    opacity=0.6
                ),
                customdata=customdata_list,
                hovertemplate='<b>Function:</b> %{customdata[0]}<br>' +
                             '<b>Gene:</b> %{customdata[1]}<br>' +
                             '<b>Query ID:</b> %{customdata[2]}<br>' +
                             '<b>Identity:</b> %{x:.1f}%<br>' +
                             '<b>Bitscore:</b> %{y:.1f}<br>' +
                             '<b>E-value:</b> %{customdata[3]:.2e}<br>' +
                             '<extra></extra>'
            ))
        
        fig.update_layout(
            title='Percent Identity vs Bitscore',
            xaxis=dict(title='% Identity'),
            yaxis=dict(title='Bitscore'),
            height=600,
            width=1000,
            margin=dict(l=50, r=50, t=80, b=80),
            showlegend=True
        )
        
        # Prepare data for table grouped by stress category
        table_cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
        if 'Gene Function' in df.columns:
            table_cols.append('Gene Function')
        if 'Product type' in df.columns:
            table_cols.append('Product type')
        if 'Stress' in df.columns:
            table_cols.append('Stress')
        available_cols = [col for col in table_cols if col in df.columns]
        
        # Group by stress category (cap to top 500 rows per group by bitscore)
        data_dict = {}
        if 'Stress' in df.columns:
            for stress in df['Stress'].unique():
                filtered_df = df[df['Stress'] == stress][available_cols]
                if 'bitscore' in filtered_df.columns and len(filtered_df) > 500:
                    filtered_df = filtered_df.nlargest(500, 'bitscore')
                data_dict[stress] = self._format_dataframe_for_table(filtered_df)
        else:
            grp = df[available_cols]
            if 'bitscore' in grp.columns and len(grp) > 500:
                grp = grp.nlargest(500, 'bitscore')
            data_dict['all'] = self._format_dataframe_for_table(grp)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_identity_bitscore_by_gene_plot(self, df: pd.DataFrame) -> tuple:
        """Create percent identity vs bitscore scatter plot colored by gene function
        Returns: (plot_html, data_json)"""
        fig = go.Figure()
        
        # Generate colors for gene functions
        if 'Gene Function' in df.columns:
            unique_functions = df['Gene Function'].dropna().unique()
            # Use a color palette
            colors = self._generate_color_palette(len(unique_functions))
            function_colors = dict(zip(unique_functions, colors))
            
            # Group by gene function for coloring
            for func_name, group in df.groupby('Gene Function'):
                color = function_colors.get(func_name, '#808080')
                
                # Prepare customdata as list of tuples
                customdata_list = list(zip(
                    group['Gene Function'].fillna('Unknown').tolist(),
                    group['Gene'].fillna('Unknown').tolist() if 'Gene' in group.columns else ['Unknown'] * len(group),
                    group['qseqid'].tolist(),
                    group['evalue'].tolist(),
                    group['Stress'].tolist() if 'Stress' in group.columns else ['Unknown'] * len(group),
                    group['sseqid'].fillna('Unknown').tolist() if 'sseqid' in group.columns else ['Unknown'] * len(group)
                ))
                
                fig.add_trace(go.Scattergl(
                    x=group['pident'].tolist(),
                    y=group['bitscore'].tolist(),
                    mode='markers',
                    name=func_name,  # Use function name in legend
                    marker=dict(
                        color=color,
                        size=8,
                        opacity=0.6
                    ),
                    customdata=customdata_list,
                    hovertemplate='<b>Function:</b> %{customdata[0]}<br>' +
                                 '<b>Gene:</b> %{customdata[1]}<br>' +
                                 '<b>Gene ID:</b> %{customdata[5]}<br>' +
                                 '<b>Query ID:</b> %{customdata[2]}<br>' +
                                 '<b>Identity:</b> %{x:.1f}%<br>' +
                                 '<b>Bitscore:</b> %{y:.1f}<br>' +
                                 '<b>E-value:</b> %{customdata[3]:.2e}<br>' +
                                 '<b>Stress:</b> %{customdata[4]}<br>' +
                                 '<extra></extra>'
                ))
        
        fig.update_layout(
            title='Percent Identity vs Bitscore (Colored by Function)',
            xaxis=dict(title='% Identity'),
            yaxis=dict(title='Bitscore'),
            height=600,
            width=1000,
            margin=dict(l=50, r=50, t=80, b=80),
            showlegend=True,
            legend=dict(
                title=dict(text='Gene Function'),
                yanchor='top',
                y=0.99,
                xanchor='left',
                x=1.01
            )
        )
        
        # Prepare data for table grouped by gene name
        table_cols = ['qseqid', 'sseqid', 'Gene', 'pident', 'qcovs', 'evalue', 'bitscore']
        if 'Gene Function' in df.columns:
            table_cols.append('Gene Function')
        if 'Product type' in df.columns:
            table_cols.append('Product type')
        if 'Stress' in df.columns:
            table_cols.append('Stress')
        available_cols = [col for col in table_cols if col in df.columns]
        
        # Group by gene function (cap to top 500 rows per function by bitscore)
        data_dict = {}
        if 'Gene Function' in df.columns:
            for func_name in df['Gene Function'].dropna().unique():
                filtered_df = df[df['Gene Function'] == func_name][available_cols]
                if 'bitscore' in filtered_df.columns and len(filtered_df) > 500:
                    filtered_df = filtered_df.nlargest(500, 'bitscore')
                data_dict[str(func_name)] = self._format_dataframe_for_table(filtered_df)
        else:
            grp = df[available_cols]
            if 'bitscore' in grp.columns and len(grp) > 500:
                grp = grp.nlargest(500, 'bitscore')
            data_dict['all'] = self._format_dataframe_for_table(grp)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _generate_color_palette(self, n: int) -> list:
        """Generate n distinct colors for visualization"""
        import colorsys
        colors = []
        for i in range(n):
            hue = i / n
            rgb = colorsys.hsv_to_rgb(hue, 0.7, 0.9)
            colors.append(f'rgb({int(rgb[0]*255)},{int(rgb[1]*255)},{int(rgb[2]*255)})')
        return colors
    
    def _create_top_functions_plot(self, df: pd.DataFrame, column: str, top_n: int = 15) -> tuple:
        """Create horizontal bar plot for top functions/product types with click interactivity
        Counts unique hits (based on sseqid) for each function/product type.
        Shows only the best hit for each unique subject gene.
        Returns: (plot_html, data_json)"""
        if column not in df.columns:
            # Return empty plot if column doesn't exist
            fig = go.Figure()
            fig.add_annotation(text=f"Column '{column}' not found in data",
                             xref="paper", yref="paper", x=0.5, y=0.5)
            fig.update_layout(title=f"Top {top_n} Unique {column}")
            return pio.to_html(fig, full_html=False, include_plotlyjs=False), '{}'
        
        # Count unique hits (sseqid) for each function/product type
        unique_counts = df.groupby(column)['sseqid'].nunique().nlargest(top_n)
        
        # Extract labels and counts explicitly
        labels = unique_counts.index.tolist()
        counts = unique_counts.values.tolist()
        
        # Use a more vibrant color scale for better visibility
        color_scale = 'Viridis'  # Bright, high-contrast color scheme
        
        # Create horizontal bar plot using Graph Objects
        fig = go.Figure(data=[go.Bar(
            x=counts,
            y=labels,
            orientation='h',
            marker=dict(
                color=counts,
                colorscale=color_scale,
                showscale=True,
                colorbar=dict(title='Unique Hits')
            ),
            hovertemplate='<b>%{y}</b><br>Unique Hits: %{x}<extra></extra>'
        )])
        
        # Sort y-axis by Count value in descending order (highest at top)
        fig.update_layout(
            title=f'Top {top_n} Unique {column}',
            xaxis=dict(title='Number of Unique Hits'),
            yaxis=dict(
                title=column,
                categoryorder='total ascending'  # This puts highest values at top
            ),
            height=max(400, top_n * 25),
            showlegend=False
        )
        
        # Prepare data for table - select relevant columns
        table_cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
        if 'Gene Function' in df.columns and 'Gene Function' != column:
            table_cols.append('Gene Function')
        if 'Product type' in df.columns and 'Product type' != column:
            table_cols.append('Product type')
        if 'Stress' in df.columns:
            table_cols.append('Stress')
        if column not in table_cols:
            table_cols.insert(2, column)
        available_cols = [col for col in table_cols if col in df.columns]
        
        # Create data dictionary grouped by the column value
        # For each function/product type, keep only the best hit for each unique sseqid
        data_dict = {}
        for label in labels:
            filtered_df = df[df[column] == label].copy()
            
            # For each unique sseqid, keep only the best hit (highest pident, lowest evalue)
            if 'sseqid' in filtered_df.columns:
                # Sort by best criteria and keep first occurrence of each sseqid
                filtered_df['pident_num'] = pd.to_numeric(filtered_df['pident'], errors='coerce')
                filtered_df['evalue_num'] = pd.to_numeric(filtered_df['evalue'], errors='coerce')
                filtered_df = filtered_df.sort_values(
                    by=['pident_num', 'evalue_num'],
                    ascending=[False, True]
                ).drop_duplicates(subset=['sseqid'], keep='first')
                
                # Drop helper columns
                filtered_df = filtered_df.drop(columns=['pident_num', 'evalue_num'], errors='ignore')
            
            data_dict[label] = self._format_dataframe_for_table(filtered_df[available_cols])
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_evalue_distribution_plot(self, df: pd.DataFrame) -> tuple:
        """Create e-value distribution histogram with click interactivity
        Returns: (plot_html, data_json)"""
        # Convert evalue to numeric and take log10
        df_copy = df.copy()
        def _neg_log(x):
            if pd.isna(x) or x < 0: return np.nan
            if x == 0: return 180.0  # BLAST e=0 → extremely significant
            return min(-np.log10(x), 180.0)
        df_copy['log_evalue'] = pd.to_numeric(df_copy['evalue'], errors='coerce').apply(_neg_log)

        # Determine sensible upper range (99th percentile of non-capped hits)
        _valid = df_copy['log_evalue'].dropna()
        _non_cap = _valid[_valid < 179]
        _upper = float(_non_cap.quantile(0.99)) if len(_non_cap) > 0 else 50.0
        _upper = max(_upper, 5.0)  # show at least 0–5
        df_copy['log_evalue'] = df_copy['log_evalue'].clip(upper=_upper)

        # Create bins first - this ensures consistency between plot and data
        df_copy['bin'] = pd.cut(df_copy['log_evalue'], bins=30, include_lowest=True)
        
        # Get bin edges and centers for the bar plot
        bin_info = []
        for bin_range in df_copy['bin'].cat.categories:
            bin_center = (bin_range.left + bin_range.right) / 2
            bin_count = len(df_copy[df_copy['bin'] == bin_range])
            bin_info.append({
                'center': bin_center,
                'left': bin_range.left,
                'right': bin_range.right,
                'count': bin_count
            })
        
        # Create bar plot instead of histogram to have exact control over bins
        fig = go.Figure()
        
        fig.add_trace(go.Bar(
            x=[b['center'] for b in bin_info],
            y=[b['count'] for b in bin_info],
            width=[(b['right'] - b['left']) * 0.9 for b in bin_info],  # 90% of bin width to show gaps
            marker=dict(
                color='rgb(99, 110, 250)',
                line=dict(color='white', width=1)
            ),
            hovertemplate='-log10(E-value): %{x:.1f}<br>Count: %{y}<extra></extra>'
        ))
        
        fig.update_layout(
            title='E-value Distribution (log10)',
            xaxis=dict(title='-log10(E-value)', range=[0, _upper * 1.05]),
            yaxis_title='Number of Hits',
            height=400,
            plot_bgcolor='white',
            hovermode='closest',
            bargap=0
        )
        
        # Prepare data for table - bin the data
        table_cols = ['qseqid', 'sseqid', 'evalue', 'pident', 'qcovs', 'bitscore']
        if 'Gene Function' in df_copy.columns:
            table_cols.append('Gene Function')
        if 'Product type' in df_copy.columns:
            table_cols.append('Product type')
        if 'Stress' in df_copy.columns:
            table_cols.append('Stress')
        available_cols = [col for col in table_cols if col in df_copy.columns]
        
        # Create data dictionary using the same bins
        data_dict = {}
        for bin_range, group in df_copy.groupby('bin'):
            if len(group) > 0:
                bin_label = f"{bin_range.left:.1f} to {bin_range.right:.1f}"
                grp = group[available_cols]
                if 'bitscore' in grp.columns and len(grp) > 500:
                    grp = grp.nlargest(500, 'bitscore')
                data_dict[bin_label] = self._format_dataframe_for_table(grp)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_qcovs_distribution_plot(self, df: pd.DataFrame) -> tuple:
        """Create query coverage distribution histogram with click interactivity
        Returns: (plot_html, data_json)"""
        df_copy = df.copy()
        df_copy['qcovs'] = pd.to_numeric(df_copy['qcovs'], errors='coerce')
        
        # Create bins first - this ensures consistency between plot and data
        df_copy['bin'] = pd.cut(df_copy['qcovs'], bins=20, include_lowest=True)
        
        # Get bin edges and centers for the bar plot
        bin_info = []
        for bin_range in df_copy['bin'].cat.categories:
            bin_center = (bin_range.left + bin_range.right) / 2
            bin_count = len(df_copy[df_copy['bin'] == bin_range])
            bin_info.append({
                'center': bin_center,
                'left': bin_range.left,
                'right': bin_range.right,
                'count': bin_count
            })
        
        # Create bar plot instead of histogram to have exact control over bins
        fig = go.Figure()
        
        fig.add_trace(go.Bar(
            x=[b['center'] for b in bin_info],
            y=[b['count'] for b in bin_info],
            width=[(b['right'] - b['left']) * 0.9 for b in bin_info],  # 90% of bin width to show gaps
            marker=dict(
                color='rgb(239, 85, 59)',
                line=dict(color='white', width=1)
            ),
            hovertemplate='Query Coverage: %{x:.0f}%<br>Count: %{y}<extra></extra>'
        ))
        
        fig.update_layout(
            title='Query Coverage Distribution',
            xaxis_title='Query Coverage (%)',
            yaxis_title='Number of Hits',
            height=400,
            plot_bgcolor='white',
            hovermode='closest',
            bargap=0
        )
        
        # Prepare data for table - bin the data
        table_cols = ['qseqid', 'sseqid', 'qcovs', 'pident', 'evalue', 'bitscore']
        if 'Gene Function' in df_copy.columns:
            table_cols.append('Gene Function')
        if 'Product type' in df_copy.columns:
            table_cols.append('Product type')
        if 'Stress' in df_copy.columns:
            table_cols.append('Stress')
        available_cols = [col for col in table_cols if col in df_copy.columns]
        
        # Create data dictionary using the same bins
        data_dict = {}
        for bin_range, group in df_copy.groupby('bin'):
            if len(group) > 0:
                bin_label = f"{bin_range.left:.0f} to {bin_range.right:.0f}"
                grp = group[available_cols]
                if 'bitscore' in grp.columns and len(grp) > 500:
                    grp = grp.nlargest(500, 'bitscore')
                data_dict[bin_label] = self._format_dataframe_for_table(grp)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_stress_heatmap(self, df: pd.DataFrame) -> tuple:
        """Create stress category vs gene function heatmap with click interactivity
        Returns: (plot_html, data_json)"""
        if 'Stress' not in df.columns or 'Gene Function' not in df.columns:
            fig = go.Figure()
            fig.add_annotation(text="Required columns not found for heatmap",
                             xref="paper", yref="paper", x=0.5, y=0.5)
            fig.update_layout(title="Stress Category vs Gene Function Heatmap")
            return pio.to_html(fig, full_html=False, include_plotlyjs=False), '{}'
        
        # Create pivot table
        pivot_table = df.groupby(['Stress', 'Gene Function']).size().unstack(fill_value=0)
        
        # Select top functions to avoid overcrowding
        top_functions = df['Gene Function'].value_counts().head(20).index
        pivot_table = pivot_table[top_functions]
        
        # Calculate appropriate dimensions
        n_rows = len(pivot_table.index)
        n_cols = len(pivot_table.columns)
        height = max(600, n_rows * 40)  # At least 40px per row
        width = max(1000, n_cols * 60)  # At least 60px per column
        
        # Calculate Z-scores for normalization (column-wise)
        from scipy import stats
        z_scores = stats.zscore(pivot_table.values, axis=0, nan_policy='omit')
        
        # Convert to lists for proper serialization
        z_values = [row.tolist() for row in z_scores]
        raw_values = [row.tolist() for row in pivot_table.values]
        x_labels = pivot_table.columns.tolist()
        y_labels = pivot_table.index.tolist()
        
        fig = go.Figure()
        
        fig.add_trace(go.Heatmap(
            z=z_values,
            x=x_labels,
            y=y_labels,
            colorscale='Reds',
            hovertemplate='<b>Stress:</b> %{y}<br><b>Function:</b> %{x}<br><b>Z-score:</b> %{z:.2f}<br><b>Count:</b> %{customdata}<extra></extra>',
            customdata=raw_values,
            colorbar=dict(title='Z-score')
        ))
        
        fig.update_layout(
            title='Stress Category vs Gene Function Heatmap (Z-score normalized)',
            xaxis_title='Gene Function',
            yaxis_title='Stress Category',
            height=height,
            width=width,
            margin=dict(l=150, r=50, t=100, b=200),
            xaxis={'tickangle': -45, 'side': 'bottom'},
            yaxis={'side': 'left'},
            plot_bgcolor='white'
        )
        
        fig.update_xaxes(tickfont=dict(size=10))
        fig.update_yaxes(tickfont=dict(size=10))
        
        # Prepare data for table - grouped by stress and function combinations
        table_cols = ['qseqid', 'sseqid', 'Gene Function', 'Product type', 'Stress', 'pident', 'qcovs', 'evalue', 'bitscore']
        available_cols = [col for col in table_cols if col in df.columns]
        
        # Create data dictionary grouped by stress-function combination (cap to top 500 by bitscore)
        data_dict = {}
        for stress in y_labels:
            for function in x_labels:
                key = f"{stress}|{function}"
                filtered_df = df[(df['Stress'] == stress) & (df['Gene Function'] == function)][available_cols]
                if len(filtered_df) > 0:
                    if 'bitscore' in filtered_df.columns and len(filtered_df) > 500:
                        filtered_df = filtered_df.nlargest(500, 'bitscore')
                    data_dict[key] = self._format_dataframe_for_table(filtered_df)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_evalue_heatmap(self, df: pd.DataFrame, df_pathway: pd.DataFrame) -> tuple:
        """Create heatmap showing best E-values for each stress+function combination.
        For pathways: use worst gene's best E-value
        Returns: (plot_html, data_json)"""
        if 'Stress' not in df.columns or 'Gene Function' not in df.columns:
            fig = go.Figure()
            fig.add_annotation(text="Required columns not found for heatmap",
                             xref="paper", yref="paper", x=0.5, y=0.5)
            fig.update_layout(title="Best E-values Heatmap")
            return pio.to_html(fig, full_html=False, include_plotlyjs=False), '{}'
        
        # Use df_pathway for aggregated data (includes pathway logic)
        # Get best (minimum) e-value for each stress+function combination
        result_dict = {}
        for (stress, function), group in df_pathway.groupby(['Stress', 'Gene Function']):
            best_evalue = group['evalue'].min()
            result_dict[(stress, function)] = best_evalue
        
        # Create a list of all unique stresses and functions (filter out NaN values)
        all_stresses = sorted([s for s in df_pathway['Stress'].unique() if pd.notna(s)])
        all_functions = df_pathway['Gene Function'].value_counts().head(20).index.tolist()
        
        # Build the matrix
        z_values = []
        for stress in all_stresses:
            row = []
            for function in all_functions:
                evalue = result_dict.get((stress, function), None)
                if evalue is not None and pd.notna(evalue):
                    # Use -log10(e-value) for better visualization
                    # Handle very small e-values
                    if evalue > 0:
                        row.append(-np.log10(float(evalue)))
                    else:
                        row.append(300)  # Cap at 300 for e-values of 0
                else:
                    row.append(None)
            z_values.append(row)
        
        # Calculate appropriate dimensions
        n_rows = len(all_stresses)
        n_cols = len(all_functions)
        height = max(600, n_rows * 40)
        width = max(1000, n_cols * 60)
        
        fig = go.Figure()
        
        fig.add_trace(go.Heatmap(
            z=z_values,
            x=all_functions,
            y=all_stresses,
            colorscale='Reds',
            hovertemplate='<b>Stress:</b> %{y}<br><b>Function:</b> %{x}<br><b>-log10(E-value):</b> %{z:.1f}<extra></extra>',
            colorbar=dict(title='-log10(E-value)')
        ))
        
        fig.update_layout(
            title='Best E-values Heatmap (Higher = More Significant)',
            xaxis_title='Gene Function',
            yaxis_title='Stress Category',
            height=height,
            width=width,
            margin=dict(l=150, r=50, t=100, b=200),
            xaxis={'tickangle': -45, 'side': 'bottom'},
            yaxis={'side': 'left'},
            plot_bgcolor='white'
        )
        
        fig.update_xaxes(tickfont=dict(size=10))
        fig.update_yaxes(tickfont=dict(size=10))
        
        # Prepare data for table - show genes for each stress-function combination
        table_cols = ['qseqid', 'sseqid', 'Gene Function', 'Product type', 'Stress', 'pident', 'qcovs', 'evalue', 'bitscore']
        available_cols = [col for col in table_cols if col in df.columns]
        
        data_dict = {}
        for stress in all_stresses:
            for function in all_functions:
                key = f"{stress}|{function}"
                filtered_df = df[(df['Stress'] == stress) & (df['Gene Function'] == function)][available_cols]
                if len(filtered_df) > 0:
                    if 'bitscore' in filtered_df.columns and len(filtered_df) > 500:
                        filtered_df = filtered_df.nlargest(500, 'bitscore')
                    data_dict[key] = self._format_dataframe_for_table(filtered_df)
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _compute_spi(self, df: pd.DataFrame, df_meta: pd.DataFrame) -> Dict[str, Any]:
        """Compute the Stress Potential Index (SPI).

        SPI = (identity_score + coverage_score + bitscore_score + function_score) / 4 * 100

        identity_score : mean pident of best hit per DB gene (sseqid) / 100
        coverage_score : mean qcovs  of best hit per DB gene (sseqid) / 100
        function_score : N_covered_pathways / N_total_pathways_in_DB
            A pathway is covered when every step index defined in the DB for
            that pathway_name has ≥1 BLAST hit (single-step = any hit).
        """
        result = {
            'spi': 0.0,
            'spi_identity': 0.0,
            'spi_coverage': 0.0,
            'spi_bitscore': 0.0,
            'spi_function': 0.0,
        }

        if df.empty:
            return result

        df = df.copy()
        for col in ('pident', 'qcovs', 'bitscore'):
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors='coerce')

        # ── identity & coverage: best hit per DB gene ─────────────────────
        if 'sseqid' in df.columns and 'pident' in df.columns:
            best = (df.sort_values('pident', ascending=False)
                      .drop_duplicates(subset='sseqid'))
            result['spi_identity'] = round(float(best['pident'].mean()) / 100.0, 4)
            if 'qcovs' in best.columns:
                cov_mean = best['qcovs'].dropna()
                if len(cov_mean):
                    result['spi_coverage'] = round(float(cov_mean.mean()) / 100.0, 4)

        # ── bitscore (normalised to dataset maximum) ─────────────────────
        if 'sseqid' in df.columns and 'bitscore' in df.columns and 'pident' in df.columns:
            _best_b = (df.sort_values('pident', ascending=False)
                        .drop_duplicates(subset='sseqid'))['bitscore'].dropna()
            if len(_best_b):
                _max_b = float(_best_b.max())
                if _max_b > 0:
                    result['spi_bitscore'] = round(float((_best_b / _max_b).mean()), 4)

        # ── function score: pathway-based ─────────────────────────────────
        # Determine which column name is used in this df
        pw_col   = next((c for c in ['pathway_name', 'Pathway'] if c in df.columns), None)
        step_col = next((c for c in ['pathway_step', 'Gene number in pathway'] if c in df.columns), None)

        # Build DB universe from df_meta
        meta_pw_col   = next((c for c in ['pathway_name', 'Pathway'] if c in df_meta.columns), None)
        meta_step_col = next((c for c in ['pathway_step', 'Gene number in pathway'] if c in df_meta.columns), None)

        if pw_col and meta_pw_col:
            # All pathways that exist in the DB (non-empty names)
            all_pathways = [str(p).strip() for p in df_meta[meta_pw_col].dropna().unique()
                            if str(p).strip()]
            n_total = len(all_pathways)

            if n_total > 0:
                n_covered = 0
                for pname in all_pathways:
                    # Required steps for this pathway from the DB metadata
                    if meta_step_col:
                        db_steps = set(
                            pd.to_numeric(
                                df_meta[df_meta[meta_pw_col].astype(str).str.strip() == pname][meta_step_col],
                                errors='coerce'
                            ).dropna().apply(float).unique()
                        )
                    else:
                        db_steps = set()

                    # Hits in this sample that belong to this pathway
                    sub = df[df[pw_col].astype(str).str.strip() == pname]
                    if sub.empty:
                        continue

                    if len(db_steps) <= 1:
                        # Single-gene / no-step pathway: any hit = covered
                        n_covered += 1
                    else:
                        # Multi-step: all defined steps must have a hit
                        if step_col:
                            found_steps = set(
                                pd.to_numeric(sub[step_col], errors='coerce')
                                  .dropna().apply(float).unique()
                            )
                        else:
                            found_steps = set()
                        if db_steps.issubset(found_steps):
                            n_covered += 1

                result['spi_function'] = round(n_covered / n_total, 4)

        # ── composite SPI ─────────────────────────────────────────────────
        spi_raw = (
            result['spi_identity'] +
            result['spi_coverage'] +
            result['spi_bitscore'] +
            result['spi_function']
        ) / 4.0 * 100.0
        result['spi'] = round(min(max(spi_raw, 0.0), 100.0), 2)

        return result
    def _calculate_summary_statistics(self, df: pd.DataFrame, df_meta: pd.DataFrame) -> Dict[str, Any]:
        """Calculate summary statistics for the report"""
        stats = {
            'total_hits': len(df),
            'unique_query_genes': df['qseqid'].nunique() if 'qseqid' in df.columns else 0,
            'unique_stress_genes': df['sseqid'].nunique() if 'sseqid' in df.columns else 0,
            'stress_categories': df['Stress'].nunique() if 'Stress' in df.columns else 0,
            'avg_identity': df['pident'].astype(float).mean() if 'pident' in df.columns else 0,
            'avg_coverage': df['qcovs'].astype(float).mean() if 'qcovs' in df.columns else 0,
            'best_hit_identity': df['pident'].astype(float).max() if 'pident' in df.columns else 0,
            'best_hit_coverage': df['qcovs'].astype(float).max() if 'qcovs' in df.columns else 0,
            'unique_functions': df['Gene Function'].nunique() if 'Gene Function' in df.columns else 0,
        }
        
        # Calculate coverage per stress category
        if 'Stress' in df.columns:
            df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
            total_genes = df_meta.drop_duplicates(subset=['Name', 'Stress']).groupby('Stress')['Name'].count()
            matched_genes = df_unique.groupby('Stress')['sseqid'].nunique()
            coverage_stats = (matched_genes / total_genes * 100).fillna(0)
            stats['stress_coverage'] = coverage_stats.to_dict()
            stats['max_stress_coverage'] = coverage_stats.max()
            stats['avg_stress_coverage'] = coverage_stats.mean()

        # Compute Stress Potential Index
        spi_data = self._compute_spi(df, df_meta)
        stats.update(spi_data)
        
        return stats
    
    @staticmethod
    def _doi_to_link(value) -> str:
        """Convert DOI text to clickable doi.org link(s)"""
        import re
        text = str(value).strip()
        if not text or text.lower() == 'nan':
            return ""
        links = []
        for part in re.split(r'[;,\s]+', text):
            part = part.strip().rstrip('.')
            if not part:
                continue
            if part.lower().startswith(('http://', 'https://')):
                links.append(f'<a href="{part}" target="_blank" rel="noopener">{part}</a>')
            elif part.startswith('10.'):
                links.append(f'<a href="https://doi.org/{part}" target="_blank" rel="noopener">{part}</a>')
            else:
                links.append(part)
        return '; '.join(links)

    def _create_data_table(self, df: pd.DataFrame) -> str:
        """Create formatted HTML data table"""
        # Deduplicate to best hit per (qseqid, sseqid) to keep table size manageable
        df_dedup = df.copy()
        if 'bitscore' in df_dedup.columns and 'qseqid' in df_dedup.columns and 'sseqid' in df_dedup.columns:
            df_dedup['_bs'] = pd.to_numeric(df_dedup['bitscore'], errors='coerce').fillna(0)
            df_dedup = (df_dedup.sort_values('_bs', ascending=False)
                               .drop(columns=['_bs'])
                               .drop_duplicates(subset=['qseqid', 'sseqid']))
        df = df_dedup

        # Select and order important columns
        important_cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
        if 'Pathway' in df.columns:
            important_cols.append('Pathway')
        if 'Stress' in df.columns:
            important_cols.append('Stress')
        if 'Gene Function' in df.columns:
            important_cols.append('Gene Function')
        if 'Product type' in df.columns:
            important_cols.append('Product type')
        if 'Doi evidence' in df.columns:
            important_cols.append('Doi evidence')
        
        # Select existing columns
        display_cols = [col for col in important_cols if col in df.columns]
        df_display = df[display_cols].copy()
        
        # Format numeric columns
        for col in ['pident', 'qcovs']:
            if col in df_display.columns:
                df_display[col] = pd.to_numeric(df_display[col], errors='coerce').round(2)
        
        if 'evalue' in df_display.columns:
            df_display['evalue'] = pd.to_numeric(df_display['evalue'], errors='coerce').apply(
                lambda x: f"{x:.2e}" if pd.notnull(x) else ""
            )
        
        # Replace all NaN values with empty strings
        df_display = df_display.fillna("")

        # Render DOI evidence as clickable links
        if 'Doi evidence' in df_display.columns:
            df_display['Doi evidence'] = df_display['Doi evidence'].apply(self._doi_to_link)
        
        # Create HTML table with classes for DataTables
        table_html = df_display.to_html(
            classes='display nowrap compact dataframe',
            table_id='blast-results-table',
            index=False,
            escape=False,
            border=0,
            na_rep=""
        )
        
        return table_html
    
    def _create_pathway_identity_bitscore_plot(self, df: pd.DataFrame) -> tuple:
        """Create identity vs bitscore plot for complete pathways with clustering
        Shows individual genes as dots with transparent circles around pathway groups.
        Returns: (plot_html, data_json)"""
        
        # Filter for genes that belong to complete pathways
        if 'pathway_completeness' not in df.columns:
            # No pathway data available
            return "<p>No pathway data available for visualization.</p>", json.dumps({})
        
        # Only include rows where pathway is complete (100%)
        df_complete = df[df['pathway_completeness'] == 100.0].copy()
        
        if df_complete.empty:
            return "<p>No complete pathways found in this sample.</p>", json.dumps({})
        
        # Get unique pathways for coloring
        pathways = df_complete['pathway_name'].dropna().unique()
        
        # Generate distinct colors for each pathway
        import plotly.colors as pc
        color_palette = pc.qualitative.Plotly + pc.qualitative.Dark24 + pc.qualitative.Light24
        pathway_colors = {pathway: color_palette[i % len(color_palette)] 
                         for i, pathway in enumerate(pathways)}
        
        fig = go.Figure()
        
        # First, add clustering circles (background layer) with transparency
        for pathway in pathways:
            df_pathway = df_complete[df_complete['pathway_name'] == pathway]
            
            if len(df_pathway) > 1:
                # Calculate centroid and spread
                x_center = df_pathway['pident'].mean()
                y_center = df_pathway['bitscore'].mean()
                x_std = df_pathway['pident'].std() * 2.5  # 2.5 std covers ~98% of points
                y_std = df_pathway['bitscore'].std() * 2.5
                
                # Create ellipse for clustering (filled with transparency)
                theta = np.linspace(0, 2*np.pi, 100)
                x_ellipse = x_center + x_std * np.cos(theta)
                y_ellipse = y_center + y_std * np.sin(theta)
                
                # Convert color to rgba for transparency
                color_rgb = pathway_colors[pathway]
                # Extract RGB values if in hex format
                if color_rgb.startswith('#'):
                    r = int(color_rgb[1:3], 16)
                    g = int(color_rgb[3:5], 16)
                    b = int(color_rgb[5:7], 16)
                    fill_color = f'rgba({r},{g},{b},0.15)'  # 15% opacity for fill
                    line_color = f'rgba({r},{g},{b},0.5)'   # 50% opacity for border
                else:
                    fill_color = color_rgb
                    line_color = color_rgb
                
                fig.add_trace(go.Scatter(
                    x=x_ellipse.tolist(),
                    y=y_ellipse.tolist(),
                    mode='lines',
                    name=f'{pathway} cluster',
                    line=dict(
                        color=line_color,
                        width=2
                    ),
                    fill='toself',
                    fillcolor=fill_color,
                    showlegend=False,
                    hoverinfo='skip'
                ))
        
        # Then add individual gene scatter points on top
        for pathway in pathways:
            df_pathway = df_complete[df_complete['pathway_name'] == pathway]
            
            # Prepare customdata
            customdata_list = list(zip(
                df_pathway['Gene'].fillna('Unknown').tolist(),
                df_pathway['sseqid'].fillna('Unknown').tolist(),
                df_pathway['pathway_step'].fillna(0).tolist(),
                df_pathway['pathway_total_steps'].fillna(0).tolist(),
                df_pathway['evalue'].tolist(),
                df_pathway['is_orthologue'].tolist(),
                df_pathway['qseqid'].fillna('Unknown').tolist(),
                df_pathway['qcovs'].fillna(0).tolist()
            ))
            
            fig.add_trace(go.Scattergl(
                x=df_pathway['pident'].tolist(),
                y=df_pathway['bitscore'].tolist(),
                mode='markers',
                name=pathway,
                marker=dict(
                    color=pathway_colors[pathway],
                    size=10,
                    opacity=0.8,
                    line=dict(width=1.5, color='white')
                ),
                customdata=customdata_list,
                hovertemplate='<b>Pathway:</b> ' + pathway + '<br>' +
                             '<b>Gene:</b> %{customdata[0]}<br>' +
                             '<b>Accession:</b> %{customdata[1]}<br>' +
                             '<b>Query ID:</b> %{customdata[6]}<br>' +
                             '<b>Step:</b> %{customdata[2]:.0f} of %{customdata[3]:.0f}<br>' +
                             '<b>Identity:</b> %{x:.1f}%<br>' +
                             '<b>Bitscore:</b> %{y:.1f}<br>' +
                             '<b>Coverage:</b> %{customdata[7]:.1f}%<br>' +
                             '<b>E-value:</b> %{customdata[4]:.2e}<br>' +
                             '<b>Has Orthologues:</b> %{customdata[5]}<br>' +
                             '<extra></extra>'
            ))
        
        fig.update_layout(
            title='Complete Pathways: Individual Genes with Pathway Clusters',
            xaxis=dict(
                title='% Identity',
                range=[max(0, df_complete['pident'].min() - 5), 100]
            ),
            yaxis=dict(
                title='Bitscore',
                range=[max(0, df_complete['bitscore'].min() - 50), df_complete['bitscore'].max() + 50]
            ),
            height=700,
            width=1200,
            margin=dict(l=50, r=50, t=100, b=80),
            showlegend=True,
            legend=dict(
                orientation="v",
                yanchor="top",
                y=1,
                xanchor="left",
                x=1.02,
                bgcolor="rgba(255, 255, 255, 0.9)",
                bordercolor="#E2E2E2",
                borderwidth=1
            ),
            hovermode='closest'
        )
        
        # Prepare data table grouped by pathway
        data_dict = {}
        for pathway in pathways:
            df_pathway = df_complete[df_complete['pathway_name'] == pathway]
            table_cols = ['Gene', 'sseqid', 'qseqid', 'pident', 'bitscore', 'evalue', 'qcovs', 
                         'pathway_step', 'pathway_total_steps', 'is_orthologue']
            available_cols = [col for col in table_cols if col in df_pathway.columns]
            data_dict[pathway] = self._format_dataframe_for_table(df_pathway[available_cols])
        
        plot_html = pio.to_html(fig, full_html=False, include_plotlyjs=False)
        data_json = json.dumps(data_dict)
        
        return plot_html, data_json
    
    def _create_html_report(self, sample_name: str, plots: Dict[str, str], 
                          stats: Dict[str, Any], data_table: str, plot_data: Dict[str, str], 
                          df_merged: Optional[pd.DataFrame] = None) -> str:
        """Create complete HTML report with interactive tables"""
        
        # Create summary statistics HTML
        stats_html = self._create_stats_html(stats)
        
        # Prepare raw BLAST data for filtering (if available)
        raw_data_json = '{}'
        if df_merged is not None and not df_merged.empty:
            required_cols = ['qseqid', 'sseqid', 'pident', 'bitscore', 'qcovs', 'evalue', 'Stress']
            available_cols = [col for col in required_cols if col in df_merged.columns]
            if 'Gene' in df_merged.columns:
                available_cols.append('Gene')
            if 'Gene Function' in df_merged.columns:
                available_cols.append('Gene Function')
            if 'Product type' in df_merged.columns:
                available_cols.append('Product type')
            if 'Doi evidence' in df_merged.columns:
                available_cols.append('Doi evidence')
            if 'start' in df_merged.columns:
                available_cols.append('start')
            if 'end' in df_merged.columns:
                available_cols.append('end')
            # Add pathway analysis columns
            pathway_cols = ['pathway_completeness', 'pathway_name', 'pathway_step', 
                          'pathway_total_steps', 'is_pathway', 'pathway_steps_complete',
                          'pathway_hit_count', 'pathway_genes', 'Pathway', 'Gene number in pathway']
            for col in pathway_cols:
                if col in df_merged.columns:
                    available_cols.append(col)
            # Deduplicate: best hit per (qseqid, sseqid) to keep JSON small
            _df_j = df_merged[available_cols].copy()
            if 'bitscore' in _df_j.columns and 'qseqid' in _df_j.columns and 'sseqid' in _df_j.columns:
                _df_j['_bs'] = pd.to_numeric(_df_j['bitscore'], errors='coerce').fillna(0)
                _df_j = (_df_j.sort_values('_bs', ascending=False)
                              .drop(columns=['_bs'])
                              .drop_duplicates(subset=['qseqid', 'sseqid']))
            for _fc in ['pident', 'qcovs', 'bitscore']:
                if _fc in _df_j.columns:
                    _df_j[_fc] = pd.to_numeric(_df_j[_fc], errors='coerce').round(1)
            # Fill missing gene annotations with sseqid as fallback for orthologue hits
            if 'sseqid' in _df_j.columns:
                for _fill_col in ['Gene', 'Name']:
                    if _fill_col in _df_j.columns:
                        _df_j[_fill_col] = _df_j[_fill_col].fillna(_df_j['sseqid'])
            raw_data_json = json.dumps(_df_j.to_dict('records'))
        stress_colors_json = json.dumps(self.stress_colors)
        # Same presets as the -m option of blast2STRESS.py; 'custom' leaves the sliders free
        _blast_config = BlastConfig()
        filter_presets = {'custom': None}
        for _name in ('relaxed', 'moderate', 'strict'):
            _preset = getattr(_blast_config, _name)
            filter_presets[_name] = {
                'pident': _preset.pident, 'coverage': _preset.qcovs, 'bitscore': _preset.bitscore
            }
        filter_presets_json = json.dumps(filter_presets)
        _db_fasta = Path('db/microSTRESSdb_named.fasta')
        db_version = datetime.fromtimestamp(_db_fasta.stat().st_mtime).strftime('%Y-%m-%d') if _db_fasta.exists() else '2025-04-29'
        
        # HTML template
        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>blast2STRESS Report - {sample_name}</title>
    
    <!-- External libraries -->
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <link rel="stylesheet" type="text/css" href="https://cdn.datatables.net/1.11.5/css/jquery.dataTables.css">
    <script type="text/javascript" charset="utf8" src="https://code.jquery.com/jquery-3.6.0.min.js"></script>
    <script type="text/javascript" charset="utf8" src="https://cdn.datatables.net/1.11.5/js/jquery.dataTables.js"></script>
    
    <style>
        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            margin: 0;
            padding: 0;
            background-color: #f5f5f5;
        }}
        .main-wrapper {{
            display: flex;
            min-height: 100vh;
        }}
        .container {{
            flex: 1;
            margin-left: 320px;
            max-width: 1400px;
            margin-right: auto;
            background-color: white;
            padding: 40px;
            box-shadow: -2px 0 10px rgba(0,0,0,0.05);
        }}
        h1 {{
            color: #2c3e50;
            text-align: center;
            padding-bottom: 10px;
            margin-bottom: 0;
        }}
        .title-underline {{
            border-bottom: 3px solid #3498db;
            margin: 10px auto 30px auto;
            width: 100%;
        }}
        .tab {{
            overflow: hidden;
            border-bottom: 2px solid #3498db;
            background-color: #ecf0f1;
            border-radius: 10px 10px 0 0;
            display: flex;
            justify-content: center;
            flex-wrap: wrap;
        }}
        .tab button {{
            background-color: inherit;
            border: none;
            outline: none;
            cursor: pointer;
            padding: 14px 20px;
            transition: 0.3s;
            font-size: 16px;
            font-weight: 500;
            border-radius: 10px 10px 0 0;
        }}
        .tab button:hover {{
            background-color: #bdc3c7;
        }}
        .tab button.active {{
            background-color: #3498db;
            color: white;
        }}
        .tabcontent {{
            display: none;
            padding: 20px;
            border: 1px solid #3498db;
            border-top: none;
            background-color: white;
            min-height: 500px;
        }}
        .tabcontent.active {{
            display: block;
        }}
        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 15px;
            margin-bottom: 20px;
        }}
        .stat-card {{
            background: linear-gradient(135deg, #3498db, #2980b9);
            color: white;
            padding: 15px;
            border-radius: 8px;
            text-align: center;
        }}
        .stat-value {{
            font-size: 24px;
            font-weight: bold;
            margin-bottom: 5px;
        }}
        .stat-label {{
            font-size: 14px;
            opacity: 0.9;
        }}
        #blast-results-table {{
            font-size: 12px;
            width: 100% !important;
        }}
        #blast-results-table thead th {{
            background-color: #3498db;
            color: white;
            padding: 10px;
            text-align: left;
            font-weight: bold;
            border: 1px solid #2980b9;
        }}
        #blast-results-table tbody td {{
            padding: 8px;
            border: 1px solid #ddd;
            text-align: left;
        }}
        #blast-results-table tbody tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        #blast-results-table tbody tr:hover {{
            background-color: #e8f4f8;
        }}
        .dataTables_wrapper {{
            width: 100%;
        }}
        .dataTables_wrapper table {{
            width: 100% !important;
            border-collapse: collapse !important;
            table-layout: auto !important;
        }}
        .plot-container {{
            margin-bottom: 30px;
        }}
        .timestamp {{
            text-align: center;
            color: #7f8c8d;
            font-style: italic;
            margin-top: 20px;
        }}
        /* Interactive table styling */
        .interactive-table {{
            margin-top: 20px;
            overflow-x: auto;
            max-width: 100%;
        }}
        .interactive-table table {{
            width: 100%;
            border-collapse: collapse;
            font-size: 12px;
            background-color: white;
            table-layout: fixed;
        }}
        .interactive-table th {{
            background-color: #3498db;
            color: white;
            padding: 10px;
            text-align: left;
            font-weight: bold;
            border: 1px solid #2980b9;
            position: sticky;
            top: 0;
        }}
        .interactive-table td {{
            padding: 8px;
            border: 1px solid #ddd;
            text-align: left;
            max-width: 300px;
            overflow: hidden;
            text-overflow: ellipsis;
            white-space: nowrap;
        }}
        .interactive-table td:hover {{
            overflow: visible;
            white-space: normal;
            word-wrap: break-word;
        }}
        .interactive-table tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        .interactive-table tr:hover {{
            background-color: #e8f4f8;
        }}
        .interactive-table h4 {{
            margin-top: 0;
            margin-bottom: 10px;
            color: #2c3e50;
        }}
        .header-container {{
            display: flex;
            justify-content: center;
            align-items: center;
            margin-bottom: 10px;
            position: relative;
        }}
        .header-text {{
            text-align: center;
            flex: 1;
        }}
        .header-logo {{
            position: absolute;
            right: 20px;
            height: 80px;
        }}
        .footer-logo {{
            text-align: center;
            margin-top: 40px;
            margin-bottom: 20px;
        }}
        .footer-logo img {{
            height: 60px;
            opacity: 0.8;
        }}
        .filter-panel {{
            position: fixed;
            left: 0;
            top: 0;
            width: 300px;
            height: 100vh;
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            padding: 20px;
            box-shadow: 2px 0 10px rgba(0,0,0,0.1);
            overflow-y: auto;
            z-index: 1000;
        }}
        .filter-panel::-webkit-scrollbar {{
            width: 8px;
        }}
        .filter-panel::-webkit-scrollbar-track {{
            background: rgba(255, 255, 255, 0.1);
        }}
        .filter-panel::-webkit-scrollbar-thumb {{
            background: rgba(255, 255, 255, 0.3);
            border-radius: 4px;
        }}
        .filter-panel::-webkit-scrollbar-thumb:hover {{
            background: rgba(255, 255, 255, 0.5);
        }}
        .filter-panel::-webkit-scrollbar {{
            width: 8px;
        }}
        .filter-panel::-webkit-scrollbar-track {{
            background: rgba(255, 255, 255, 0.1);
        }}
        .filter-panel::-webkit-scrollbar-thumb {{
            background: rgba(255, 255, 255, 0.3);
            border-radius: 4px;
        }}
        .filter-panel::-webkit-scrollbar-thumb:hover {{
            background: rgba(255, 255, 255, 0.5);
        }}
        .filter-panel h3 {{
            color: white;
            margin-top: 0;
            margin-bottom: 20px;
            font-size: 16px;
            line-height: 1.4;
        }}
        .filter-controls {{
            display: flex;
            flex-direction: column;
            gap: 25px;
        }}
        .filter-control {{
            background: rgba(255, 255, 255, 0.95);
            padding: 15px;
            border-radius: 8px;
            display: flex;
            flex-direction: column;
            align-items: stretch;
        }}
        .filter-control label {{
            display: flex;
            justify-content: space-between;
            align-items: center;
            font-weight: bold;
            color: #2c3e50;
            margin-bottom: 10px;
            font-size: 13px;
        }}
        .filter-control input[type="range"] {{
            width: 100%;
            margin-top: 8px;
            margin-bottom: 8px;
        }}
        .filter-control input[type="number"] {{
            width: 100%;
            padding: 10px;
            border: 2px solid #3498db;
            border-radius: 4px;
            font-size: 14px;
            font-weight: bold;
            text-align: center;
            margin-top: 5px;
            box-sizing: border-box;
        }}
        .filter-control input[type="number"]:focus {{
            outline: none;
            border-color: #2980b9;
            box-shadow: 0 0 5px rgba(52, 152, 219, 0.5);
        }}
        .filter-value {{
            display: inline-block;
            background: #3498db;
            color: white;
            padding: 4px 12px;
            border-radius: 4px;
            font-weight: bold;
            margin-left: 8px;
            min-width: 50px;
            text-align: center;
            font-size: 12px;
        }}
        .filter-reset {{
            background: #e74c3c;
            color: white;
            border: none;
            padding: 12px 20px;
            border-radius: 6px;
            cursor: pointer;
            font-size: 13px;
            font-weight: bold;
            transition: background 0.3s;
            width: 100%;
            margin-top: 10px;
        }}
        .filter-reset:hover {{
            background: #c0392b;
        }}
        .filter-info {{
            background: rgba(255, 255, 255, 0.95);
            padding: 12px;
            border-radius: 6px;
            color: #2c3e50;
            font-size: 12px;
            margin-top: 20px;
            line-height: 1.6;
        }}
        .filter-info strong {{
            color: #3498db;
        }}
        .preset-label {{
            font-size: 9px;
            font-weight: 700;
            letter-spacing: 1.8px;
            text-transform: uppercase;
            color: rgba(255,255,255,0.70);
            margin: 0 0 9px 0;
            padding-bottom: 6px;
            border-bottom: 1px solid rgba(255,255,255,0.18);
        }}
        .preset-grid {{
            display: grid;
            grid-template-columns: 1fr 1fr;
            gap: 6px;
        }}
        .preset-btn {{
            background: rgba(255,255,255,0.08);
            color: rgba(255,255,255,0.85);
            border: 1px solid rgba(255,255,255,0.22);
            padding: 7px 6px;
            border-radius: 6px;
            cursor: pointer;
            font-size: 11px;
            font-weight: 600;
            text-align: center;
            transition: all 0.15s;
            line-height: 1.35;
        }}
        .preset-btn:hover {{
            background: rgba(255,255,255,0.18);
            color: white;
            border-color: rgba(255,255,255,0.5);
        }}
        .preset-btn.active {{
            background: rgba(255,255,255,0.92);
            color: #5a3d8c;
            border-color: white;
            font-weight: 700;
        }}
        .preset-btn-custom {{
            grid-column: span 2;
        }}
        #preset-relaxed {{
            background: linear-gradient(135deg, rgba(39,174,96,0.18), rgba(39,174,96,0.32));
            border-color: rgba(39,174,96,0.60);
            color: #a8e6bc;
        }}
        #preset-relaxed:hover, #preset-relaxed.active {{
            background: linear-gradient(135deg, rgba(39,174,96,0.50), rgba(39,174,96,0.72));
            color: #fff; border-color: #27ae60;
            box-shadow: 0 0 10px rgba(39,174,96,0.50);
        }}
        #preset-moderate {{
            background: linear-gradient(135deg, rgba(230,168,12,0.18), rgba(230,168,12,0.32));
            border-color: rgba(230,168,12,0.60);
            color: #fde68a;
        }}
        #preset-moderate:hover, #preset-moderate.active {{
            background: linear-gradient(135deg, rgba(230,168,12,0.50), rgba(230,168,12,0.72));
            color: #fff; border-color: #e6a800;
            box-shadow: 0 0 10px rgba(230,168,12,0.50);
        }}
        #preset-strict {{
            background: linear-gradient(135deg, rgba(231,76,60,0.18), rgba(231,76,60,0.32));
            border-color: rgba(231,76,60,0.60);
            color: #fca5a5;
        }}
        #preset-strict:hover, #preset-strict.active {{
            background: linear-gradient(135deg, rgba(231,76,60,0.50), rgba(231,76,60,0.72));
            color: #fff; border-color: #e74c3c;
            box-shadow: 0 0 10px rgba(231,76,60,0.50);
        }}
        #preset-custom {{
            background: linear-gradient(135deg, rgba(52,152,219,0.18), rgba(52,152,219,0.32));
            border-color: rgba(52,152,219,0.60);
            color: #93c5fd;
        }}
        #preset-custom:hover, #preset-custom.active {{
            background: linear-gradient(135deg, rgba(52,152,219,0.50), rgba(52,152,219,0.72));
            color: #fff; border-color: #3498db;
            box-shadow: 0 0 10px rgba(52,152,219,0.50);
        }}
        .nav-card {{
            text-align: center;
            padding: 20px 16px;
            border-radius: 10px;
            cursor: pointer;
            transition: transform 0.2s, box-shadow 0.2s, filter 0.2s;
            box-shadow: 0 2px 6px rgba(0,0,0,0.07);
        }}
        .nav-card:hover {{
            transform: translateY(-3px);
            box-shadow: 0 8px 20px rgba(0,0,0,0.14);
            filter: brightness(0.93);
        }}
        .nav-card h4 {{ margin: 0 0 8px; font-size: 1em; font-weight: 700; }}
        .nav-card p  {{ margin: 0; font-size: 0.82em; color: #445; line-height: 1.45; }}
        .section-divider {{
            display: flex; align-items: center; gap: 12px;
            margin: 28px 0 16px;
        }}
        .section-divider h3 {{ margin: 0; white-space: nowrap; }}
        .section-divider::after {{
            content: ''; flex: 1; height: 1px;
            background: linear-gradient(to right, #ccc, transparent);
        }}
        .func-chip {{
            display: inline-block;
            padding: 4px 12px;
            border-radius: 20px;
            font-size: 0.82em;
            font-weight: 600;
            white-space: nowrap;
            cursor: default;
            transition: opacity 0.15s;
        }}
        .func-chip:hover {{ opacity: 0.75; }}
        .filter-controls.locked input[type="range"],
        .filter-controls.locked input[type="number"] {{
            opacity: 0.38;
            pointer-events: none;
        }}
    </style>
</head>
<body>
    <div class="main-wrapper">
        <!-- Sticky Sidebar Filter Panel -->
        <div class="filter-panel">
            <h3>🔍 Dynamic BLAST Filters</h3>
            <p style="color: white; font-size: 12px; margin-top: -10px; margin-bottom: 10px; line-height: 1.4;">Adjust thresholds to filter all visualizations in real-time</p>
            <div class="preset-buttons">
                <p class="preset-label">Filter Preset</p>
                <div class="preset-grid">
                    <button class="preset-btn" id="preset-relaxed" onclick="applyPreset('relaxed')">&#x1F7E2; Relaxed</button>
                    <button class="preset-btn" id="preset-moderate" onclick="applyPreset('moderate')">&#x1F7E1; Moderate</button>
                    <button class="preset-btn" id="preset-strict" onclick="applyPreset('strict')">&#x1F534; Strict</button>
                    <button class="preset-btn active preset-btn-custom" id="preset-custom" onclick="applyPreset('custom')">&#x2699;&#xFE0F; Custom</button>
                </div>
            </div>
            <div class="filter-controls" id="filterControlsDiv">
                <div class="filter-control">
                    <label>
                        Identity (%)
                        <span class="filter-value" id="pidentValue">0</span>
                    </label>
                    <input type="range" id="pidentFilter" min="0" max="100" value="0" step="1">
                    <input type="number" id="pidentInput" min="0" max="100" value="0" placeholder="Enter value">
                </div>
                <div class="filter-control">
                    <label>
                        Bitscore
                        <span class="filter-value" id="bitscoreValue">0</span>
                    </label>
                    <input type="range" id="bitscoreFilter" min="0" max="500" value="0" step="10">
                    <input type="number" id="bitscoreInput" min="0" max="500" value="0" placeholder="Enter value">
                </div>
                <div class="filter-control">
                    <label>
                        Coverage (%)
                        <span class="filter-value" id="coverageValue">0</span>
                    </label>
                    <input type="range" id="coverageFilter" min="0" max="100" value="0" step="1">
                    <input type="number" id="coverageInput" min="0" max="100" value="0" placeholder="Enter value">
                </div>
                <div class="filter-control">
                    <label style="display: block; margin-bottom: 10px;">
                        Stress Categories
                        <button onclick="toggleAllStresses(true)" style="margin-left: 10px; padding: 2px 8px; font-size: 11px;">All</button>
                        <button onclick="toggleAllStresses(false)" style="padding: 2px 8px; font-size: 11px;">None</button>
                    </label>
                    <div id="stressCheckboxes" style="max-height: 200px; overflow-y: auto; border: 1px solid #ddd; padding: 10px; border-radius: 4px; background: white;">
                        <!-- Checkboxes will be populated dynamically -->
                    </div>
                </div>
            </div>
            <div class="filter-info">
                <strong>Filtered Results:</strong><br>
                <span id="filteredHitsCount">Loading...</span> / <span id="totalHitsCount">Loading...</span> hits
                <button class="filter-reset" onclick="resetFilters()">Reset Filters</button>
            </div>
        </div>
        
        <div class="container">
            <div class="header-container">
                <div class="header-text">
                    <h1>MicroStressDB Analysis Report</h1>
                </div>
                <img src="https://carrionlab.com/wp-content/uploads/2021/05/final_logo-removebg.png" alt="Carrion Lab Logo" class="header-logo">
            </div>
            <div class="title-underline"></div>
            <h2 style="text-align: center; color: #34495e;">Sample: {sample_name}</h2>
        
        <div class="tab">
            <button class="tablinks active" onclick="openTab(event, 'Overview')" id="defaultOpen">Overview</button>
            <button class="tablinks" onclick="openTab(event, 'GenomeMap')">Genome Map</button>
            <button class="tablinks" onclick="openTab(event, 'StressCoverage')">Stress Coverage</button>
            <button class="tablinks" onclick="openTab(event, 'IdentityBitscore')">Identity vs Bitscore</button>
            <button class="tablinks" onclick="openTab(event, 'GeneFunctions')">Gene Functions</button>
            <button class="tablinks" onclick="openTab(event, 'ProductTypes')">Product Types</button>
            <button class="tablinks" onclick="openTab(event, 'Distributions')">Distributions</button>
            <button class="tablinks" onclick="openTab(event, 'PathwayAnalysis')">Pathway Analysis</button>
            <button class="tablinks" onclick="openTab(event, 'DataTable')">All Hits</button>
        </div>
        
        <div id="Overview" class="tabcontent active">
            <div class="section-divider"><h3>&#x1F4CA; Analysis Summary</h3></div>
            {stats_html}
            <div class="section-divider" style="margin-top:32px;"><h3>&#x1F5FA;&#xFE0F; Available Visualizations</h3></div>
            <p style="color:#7f8c8d;font-size:0.9em;margin:-6px 0 14px;">
                Click any card to jump directly to that analysis.
            </p>
            <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:14px;">
                <div class="nav-card" onclick="openTab(event, 'GenomeMap')" style="background:#e3f2fd;border-left:5px solid #1565c0;">
                    <h4>&#x1F9EC; Genome Map</h4>
                    <p>Interactive visualization of BLAST hits coloured by stress category and individual gene across the genome.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'StressCoverage')" style="background:#fce4ec;border-left:5px solid #c62828;">
                    <h4>&#x1F4CA; Stress Coverage</h4>
                    <p>Percentage of reference genes matched per stress category â shows which stress responses are well-represented.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'IdentityBitscore')" style="background:#fffde7;border-left:5px solid #f57f17;">
                    <h4>&#x1F3AF; Identity vs Bitscore</h4>
                    <p>Scatter plot of % identity against bitscore, coloured by stress category or gene function â assess hit quality.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'GeneFunctions')" style="background:#e8f5e9;border-left:5px solid #2e7d32;">
                    <h4>&#x1F52C; Gene Functions</h4>
                    <p>Bar chart of top predicted stress-alleviating gene functions ranked by hit count.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'ProductTypes')" style="background:#f3e5f5;border-left:5px solid #6a1b9a;">
                    <h4>&#x1F3F7;&#xFE0F; Product Types</h4>
                    <p>Distribution of product type annotations (enzyme, transporter, regulator) among matched genes.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'Distributions')" style="background:#e0f2f1;border-left:5px solid #00695c;">
                    <h4>&#x1F4C8; Distributions</h4>
                    <p>E-value, identity and coverage distribution plots â useful for threshold tuning and quality assessment.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'PathwayAnalysis')" style="background:#fff3e0;border-left:5px solid #e65100;">
                    <h4>&#x1F517; Pathway Analysis</h4>
                    <p>Pathway completeness view showing which multi-step stress pathways have all required genes matched.</p>
                </div>
                <div class="nav-card" onclick="openTab(event, 'DataTable')" style="background:#ede7f6;border-left:5px solid #4527a0;">
                    <h4>&#x1F4CB; All Hits</h4>
                    <p>Searchable, sortable table of every BLAST hit with full alignment statistics and stress annotation.</p>
                </div>
            </div>
            <div class="section-divider" style="margin-top:32px;"><h3>&#x1F9EC; Active Gene Functions</h3></div>
            <p style="color:#7f8c8d;font-size:0.9em;margin:-6px 0 14px;">
                Gene functions detected in hits matching the current filter settings.
                Adjust the sliders on the left to see coverage change in real-time.
            </p>
            <div id="functionsListDiv" style="display:flex;flex-wrap:wrap;gap:8px;padding:6px 0 16px;min-height:36px;">
                <span style="color:#999;font-style:italic;font-size:0.9em;">Loading...</span>
            </div>
        </div>
        
        <div id="GenomeMap" class="tabcontent">
            <!-- Shared contig selector -->
            <div style="padding:10px;background:#e8f4f8;border-radius:6px;margin-bottom:15px;display:flex;align-items:center;gap:20px;flex-wrap:wrap;">
                <span style="font-weight:bold;color:#2c3e50;">&#128205; Contig / Chromosome:</span>
                <select id="contigSelector" style="padding:5px;min-width:220px;font-size:0.95em;">
                    <option value="all">All contigs</option>
                </select>
                <span style="font-size:0.82em;color:#666;">(applies to both maps below)</span>
            </div>

            <h3>Genome Map by Stress Category</h3>
            <div style="margin-bottom: 15px; padding: 10px; background: #f8f9fa; border-radius: 5px;">
                <label for="genomeMapFunctionFilter" style="margin-right: 10px; font-weight: bold;">Filter by Gene Function:</label>
                <select id="genomeMapFunctionFilter" style="padding: 5px; min-width: 200px;">
                    <option value="all">All Gene Functions</option>
                </select>
            </div>
            <div class="plot-container" id="genomeMapPlot">
                {plots.get('genome_map', '<p>Genome map not available</p>')}
            </div>

            <h3 style="margin-top: 40px;">Genome Map by Gene Function</h3>
            <div style="margin-bottom: 10px; padding: 10px; background: #f8f9fa; border-radius: 5px; display:flex; align-items:center; gap:20px; flex-wrap:wrap;">
                <div>
                    <label for="genomeMapFunctionFilter2" style="margin-right: 10px; font-weight: bold;">Filter by Gene Function:</label>
                    <select id="genomeMapFunctionFilter2" style="padding: 5px; min-width: 200px;">
                        <option value="all">All Gene Functions</option>
                    </select>
                </div>
                <div style="display:flex;align-items:center;gap:8px;background:#fff3cd;padding:8px 14px;border-radius:6px;border:1px solid #ffc107;">
                    <input type="checkbox" id="showIncompletePathways" style="width:16px;height:16px;cursor:pointer;">
                    <label for="showIncompletePathways" style="cursor:pointer;font-weight:bold;color:#856404;margin:0;">
                        Show incomplete pathways
                    </label>
                    <span style="font-size:0.8em;color:#856404;">(includes genes whose pathway is not fully matched)</span>
                </div>
            </div>
            <div class="plot-container" id="genomeMapByGenePlot">
                {plots.get('genome_map_by_gene', '<p>Genome map by gene not available</p>')}
            </div>
        </div>
        
        <div id="StressCoverage" class="tabcontent">
            <div class="plot-container" id="stressCoveragePlot">
                {plots.get('stress_coverage', '<p>Stress coverage plot not available</p>')}
            </div>
            <div id="stressCoverageTable" class="interactive-table" style="display: none;">
                <h4>Genes in selected stress category:</h4>
                <div id="stressCoverageTableContent"></div>
            </div>
        </div>
        
        <div id="IdentityBitscore" class="tabcontent">
            <h3>Identity vs Bitscore by Stress Category</h3>
            <div style="margin-bottom: 15px; padding: 10px; background: #f8f9fa; border-radius: 5px;">
                <label for="identityFunctionFilter" style="margin-right: 10px; font-weight: bold;">Filter by Stress Category:</label>
                <select id="identityFunctionFilter" style="padding: 5px; min-width: 200px;">
                    <option value="all">All Stress Categories</option>
                </select>
            </div>
            <div class="plot-container" id="identityBitscorePlot">
                {plots.get('identity_bitscore', '<p>Identity vs bitscore plot not available</p>')}
            </div>
            
            <h3 style="margin-top: 40px;">Identity vs Bitscore by Gene Function</h3>
            <div style="margin-bottom: 15px; padding: 10px; background: #f8f9fa; border-radius: 5px;">
                <label for="identityFunctionFilter2" style="margin-right: 10px; font-weight: bold;">Filter by Gene Function:</label>
                <select id="identityFunctionFilter2" style="padding: 5px; min-width: 200px;">
                    <option value="all">All Gene Functions</option>
                </select>
            </div>
            <div class="plot-container" id="identityBitscoreByGenePlot">
                {plots.get('identity_bitscore_by_gene', '<p>Identity vs bitscore by gene not available</p>')}
            </div>
        </div>
        
        <div id="GeneFunctions" class="tabcontent">
            <div class="plot-container" id="geneFunctionsPlot">
                {plots.get('gene_functions', '<p>Gene functions plot not available</p>')}
            </div>
            <div id="geneFunctionsTable" class="interactive-table" style="display: none;">
                <h4>Genes with selected function:</h4>
                <div id="geneFunctionsTableContent"></div>
            </div>
        </div>
        
        <div id="ProductTypes" class="tabcontent">
            <div class="plot-container" id="productTypesPlot">
                {plots.get('product_types', '<p>Product types plot not available</p>')}
            </div>
            <div id="productTypesTable" class="interactive-table" style="display: none;">
                <h4>Genes with selected product type:</h4>
                <div id="productTypesTableContent"></div>
            </div>
        </div>
        
        <div id="Distributions" class="tabcontent">
            <h3>E-value Distribution</h3>
            <div class="plot-container" id="evalueDistPlot">
                {plots.get('evalue_dist', '<p>E-value distribution plot not available</p>')}
            </div>
            <div id="evalueDistTable" class="interactive-table" style="display: none;">
                <h4>Genes in selected E-value range:</h4>
                <div id="evalueDistTableContent"></div>
            </div>
            <h3>Query Coverage Distribution</h3>
            <div class="plot-container" id="qcovsDistPlot">
                {plots.get('qcovs_dist', '<p>Query coverage distribution plot not available</p>')}
            </div>
            <div id="qcovsDistTable" class="interactive-table" style="display: none;">
                <h4>Genes in selected coverage range:</h4>
                <div id="qcovsDistTableContent"></div>
            </div>
        </div>
        
        <div id="PathwayAnalysis" class="tabcontent">
            <!-- Pathway Gene Quality Heatmap -->
            <div style="margin-bottom:24px; padding:16px; background:#f8f9fa; border-radius:8px; border:1px solid #dee2e6;">
                <div style="display:flex; align-items:center; gap:14px; margin-bottom:10px; flex-wrap:wrap;">
                    <span style="font-weight:700; font-size:15px; color:#2c3e50;">&#x1F9EC; Pathway Gene Quality Heatmap</span>
                    <label for="pathwayHeatmapSelect" style="font-weight:600; white-space:nowrap; font-size:13px;">Choose pathway:</label>
                    <select id="pathwayHeatmapSelect" onchange="updatePathwayHeatmap()" style="flex:1; padding:6px 10px; border:1px solid #ced4da; border-radius:4px; font-size:13px;">
                        <option value="">-- select --</option>
                    </select>
                </div>
                <div id="pathwayHeatmapPlot" style="width:100%; min-height:80px;"></div>
            </div>
            <h3>Complete Pathways: Identity vs Bitscore Clusters</h3>
            <p style="color: #666; font-size: 14px; margin-bottom: 10px;">
                This plot shows genes from complete pathways. Dotted circles represent pathway clusters (2.5 standard deviations).
                Each color represents a different complete pathway. Click on legend items to show/hide specific pathways.
                Click on data points to view detailed gene information in the table below.
            </p>
            
            <!-- Toggle Controls -->
            <div style="margin-bottom: 15px; padding: 10px; background-color: #f8f9fa; border-radius: 5px; border: 1px solid #dee2e6;">
                <label style="margin-right: 20px; cursor: pointer;">
                    <input type="checkbox" id="showBestOrthologOnly" onchange="updatePathwayClusterPlot()">
                    <span style="font-weight: 500;">Show only best ortholog hits</span>
                    <span style="color: #666; font-size: 12px; margin-left: 5px;">(Keep highest bitscore per ortholog group)</span>
                </label>
                <label style="cursor: pointer;">
                    <input type="checkbox" id="showSingleGenes" onchange="updatePathwayClusterPlot()">
                    <span style="font-weight: 500;">Show single genes</span>
                    <span style="color: #666; font-size: 12px; margin-left: 5px;">(Include genes not part of any pathway)</span>
                </label>
            </div>
            
            <!-- Pathway Identity Bar Chart -->
            <div id="pathwayStatsDisplay" style="margin-bottom: 10px; background-color: #ffffff; border-radius: 5px; border: 1px solid #dee2e6; min-height: 50px;">
                <div style="display:flex; align-items:center; flex-wrap:wrap; gap:16px; padding: 12px 15px 0;">
                    <span style="font-weight: 600; font-size: 14px; color: #495057;">Pathway Identity Statistics <span style="font-weight: 400; font-size: 12px; color: #868e96;">(avg of best hit per gene &bull; whiskers = best/worst gene)</span></span>
                    <span style="font-size: 12px; color: #495057; margin-left: auto;">Sort by:
                        <label style="margin-left:8px; cursor:pointer;"><input type="radio" name="statsSortMode" value="avg" checked onchange="redrawPathwayStats()"> Average</label>
                        <label style="margin-left:8px; cursor:pointer;"><input type="radio" name="statsSortMode" value="best" onchange="redrawPathwayStats()"> Best hit</label>
                        <label style="margin-left:8px; cursor:pointer;"><input type="radio" name="statsSortMode" value="worst" onchange="redrawPathwayStats()"> Worst hit</label>
                    </span>
                </div>
                <div id="pathwayStatsChart" style="width: 100%; height: 500px;"><div style="display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;">No pathways to display</div></div>
            </div>
            <!-- Pathway Bitscore Bar Chart -->
            <div id="pathwayBitscoreDisplay" style="margin-bottom: 15px; background-color: #ffffff; border-radius: 5px; border: 1px solid #dee2e6; min-height: 50px;">
                <div style="font-weight: 600; font-size: 14px; padding: 12px 15px 0; color: #495057;">Pathway Bitscore Statistics <span style="font-weight: 400; font-size: 12px; color: #868e96;">(avg of best bitscore per gene &bull; whiskers = best/worst gene &bull; sort follows Identity chart)</span>:</div>
                <div id="pathwayBitscoreChart" style="width: 100%; height: 500px;"><div style="display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;">No pathways to display</div></div>
            </div>
            
            <div class="plot-container" id="pathwayClusterPlot">
                {plots.get('pathway_clusters', '<p>No complete pathways found</p>')}
            </div>
            <div id="pathwayClusterTable" class="interactive-table" style="display: none;">
                <h4>Genes in selected pathway:</h4>
                <div id="pathwayClusterTableContent"></div>
            </div>
        </div>
        
        <div id="DataTable" class="tabcontent">
            <h3>All BLAST Hits</h3>
            {data_table}
            </div>
            
            <div class="footer-logo">
                <img src="https://carrionlab.com/wp-content/uploads/2021/05/final_logo-removebg.png" alt="Carrion Lab Logo">
            </div>
            
            <div class="timestamp">
                Report generated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}<br>
                Database version: {db_version}
            </div>
        </div>
    </div>
    
    <script>
        function openTab(evt, tabName) {{
            var i, tabcontent, tablinks;
            tabcontent = document.getElementsByClassName("tabcontent");
            for (i = 0; i < tabcontent.length; i++) {{
                tabcontent[i].classList.remove("active");
            }}
            tablinks = document.getElementsByClassName("tablinks");
            for (i = 0; i < tablinks.length; i++) {{
                tablinks[i].classList.remove("active");
            }}
            document.getElementById(tabName).classList.add("active");
            // Find the matching tab button by onclick attribute and activate it
            var matched = false;
            for (var j = 0; j < tablinks.length; j++) {{
                if ((tablinks[j].getAttribute('onclick') || '').indexOf("'" + tabName + "'") !== -1) {{
                    tablinks[j].classList.add("active");
                    matched = true;
                    break;
                }}
            }}
            if (!matched) {{ evt.currentTarget.classList.add("active"); }}
            
            // Adjust DataTable columns when DataTable tab is opened
            if (tabName === 'DataTable' && $.fn.DataTable.isDataTable('#blast-results-table')) {{
                setTimeout(function() {{
                    $('#blast-results-table').DataTable().columns.adjust().responsive.recalc();
                }}, 150);
            }}
        }}
        
        // Initialize DataTable
        $(document).ready(function() {{
            if (!$.fn.DataTable.isDataTable('#blast-results-table')) {{
                var table = $('#blast-results-table').DataTable({{
                    "pageLength": 25,
                    "order": [[ 2, "desc" ]],  // Sort by identity
                    "scrollX": false,
                    "dom": 'Bfrtip',
                    "buttons": ['copy', 'csv', 'excel'],
                    "autoWidth": true,
                    "responsive": true,
                    "deferRender": true,
                    "initComplete": function(settings, json) {{
                        // Force column width recalculation after initialization
                        var api = this.api();
                        api.columns.adjust().draw(false);
                    }}
                }});
            }}
            
            // Initialize Genus Analysis plots on page load
            console.log('Initializing Genus Analysis plots...');
            if (window.genusAnalysisPlotData) {{
                console.log('Found genusAnalysisPlotData');
                
                // Initialize individual sample plot
                if (window.genusAnalysisPlotData.individual && document.getElementById('individual_samples_plot')) {{
                    console.log('Creating individual samples plot');
                    Plotly.newPlot(
                        'individual_samples_plot',
                        window.genusAnalysisPlotData.individual.data,
                        window.genusAnalysisPlotData.individual.layout,
                        window.genusAnalysisPlotData.individual.config
                    );
                }}
                
                // Initialize genus-specific plots
                ['flavobacterium', 'paraburkholderia', 'pseudomonas'].forEach(function(genus) {{
                    if (window.genusAnalysisPlotData[genus] && document.getElementById('genus_' + genus + '_plot')) {{
                        console.log('Creating', genus, 'plot');
                        Plotly.newPlot(
                            'genus_' + genus + '_plot',
                            window.genusAnalysisPlotData[genus].data,
                            window.genusAnalysisPlotData[genus].layout,
                            window.genusAnalysisPlotData[genus].config
                        );
                    }}
                }});
                
                console.log('Genus Analysis plots initialized');
            }} else {{
                console.error('genusAnalysisPlotData not found!');
            }}
        }});
        
        // Plot data for interactive tables
        var plotData = {{
            geneFunctions: {plot_data.get('gene_functions', '{{}}')},
            productTypes: {plot_data.get('product_types', '{{}}')},
            evalDist: {plot_data.get('evalue_dist', '{{}}')},
            qcovsDist: {plot_data.get('qcovs_dist', '{{}}')},
            genomeMap: {plot_data.get('genome_map', '{{}}')},
            stressCoverage: {plot_data.get('stress_coverage', '{{}}')},
            identityBitscore: {plot_data.get('identity_bitscore', '{{}}')},
            pathwayClusters: {plot_data.get('pathway_clusters', '{{}}')},
        }};
        
        // Raw BLAST data for filtering
        var rawBlastData = {raw_data_json};
        var filteredData = rawBlastData.slice(); // Create a copy
        var stressColorMap = {stress_colors_json};
        
        // Filter state
        var filterState = {{
            pident: 0,
            bitscore: 0,
            coverage: 0,
            stresses: []  // Empty array means all stresses selected
        }};
        
        // Get unique stress categories from data (exclude rows with no Stress annotation)
        var allStressCategories = Array.from(new Set(
            rawBlastData.filter(row => row.Stress).map(row => row.Stress)
        )).sort();
        
        // Apply filters to data
        function applyFilters() {{
            filteredData = rawBlastData.filter(function(row) {{
                var pident = parseFloat(row.pident) || 0;
                var bitscore = parseFloat(row.bitscore) || 0;
                var coverage = parseFloat(row.qcovs) || 0;
                // Check numeric filters
                var passesNumeric = pident >= filterState.pident &&
                                   bitscore >= filterState.bitscore &&
                                   coverage >= filterState.coverage;
                
                // Check stress filter (empty array means all selected; null-Stress rows always pass)
                var passesStress = filterState.stresses.length === 0 ||
                                  !row.Stress ||
                                  filterState.stresses.includes(row.Stress);
                
                return passesNumeric && passesStress;
            }});
            
            // Update counts
            document.getElementById('filteredHitsCount').textContent = filteredData.length;
            document.getElementById('totalHitsCount').textContent = rawBlastData.length;
            
            // Save to localStorage
            localStorage.setItem('microSTRESSdb_filters', JSON.stringify(filterState));
            
            // Update all visualizations
            updateAllVisualizations();
        }}
        
        // Reset filters
        function resetFilters() {{
            filterState = {{ pident: 0, bitscore: 0, coverage: 0, stresses: [] }};
            document.getElementById('pidentFilter').value = 0;
            document.getElementById('bitscoreFilter').value = 0;
            document.getElementById('coverageFilter').value = 0;
            document.getElementById('pidentInput').value = 0;
            document.getElementById('bitscoreInput').value = 0;
            document.getElementById('coverageInput').value = 0;
            document.getElementById('pidentValue').textContent = 0;
            document.getElementById('bitscoreValue').textContent = 0;
            document.getElementById('coverageValue').textContent = 0;
            // Reset stress checkboxes
            allStressCategories.forEach(function(stress) {{
                var checkbox = document.getElementById('stress_' + stress.replace(/[^a-zA-Z0-9]/g, '_'));
                if (checkbox) checkbox.checked = true;
            }});
            setPresetActive('custom');
            applyFilters();
        }}
        
        // Update all visualizations with filtered data
        function updateAllVisualizations() {{
            updateStatCards();
            updateStressCoveragePlot();
            updateIdentityBitscorePlot();
            updateGenomePlot();
            updateGeneFunctionsPlot();
            updateProductTypesPlot();
            updateDistributionPlots();
            updatePathwayClusterPlot();
            updatePathwayHeatmap();
            updateDataTable();
            updateFunctionsList();
        }}
        
        // ── Filter presets ──────────────────────────────────────────────
        var FILTER_PRESETS = {filter_presets_json};

        function setPresetActive(name) {{
            ['relaxed','moderate','strict','custom'].forEach(function(p) {{
                var btn = document.getElementById('preset-' + p);
                if (btn) btn.classList.toggle('active', p === name);
            }});
            var ctrl = document.getElementById('filterControlsDiv');
            if (ctrl) ctrl.classList.toggle('locked', name !== 'custom');
        }}

        function applyPreset(name) {{
            setPresetActive(name);
            var preset = FILTER_PRESETS[name];
            if (!preset) return; // custom - sliders free
            var keys = [{{'k':'pident','s':'pidentFilter','i':'pidentInput','l':'pidentValue'}},
                        {{'k':'coverage','s':'coverageFilter','i':'coverageInput','l':'coverageValue'}},
                        {{'k':'bitscore','s':'bitscoreFilter','i':'bitscoreInput','l':'bitscoreValue'}}];
            keys.forEach(function(m) {{
                var v = preset[m.k];
                var slider = document.getElementById(m.s);
                var input  = document.getElementById(m.i);
                var label  = document.getElementById(m.l);
                if (slider) slider.value = v;
                if (input)  input.value  = v;
                if (label)  label.textContent = v;
            }});
            filterState.pident   = preset.pident;
            filterState.coverage = preset.coverage;
            filterState.bitscore = preset.bitscore;
            applyFilters();
        }}

        // ── Pathway Gene Quality Heatmap ───────────────────────────────
        function initPathwayHeatmapDropdown() {{
            var select = document.getElementById('pathwayHeatmapSelect');
            if (!select) return;
            var pathways = new Set();
            rawBlastData.forEach(function(r) {{ if (r.Pathway) pathways.add(r.Pathway); }});
            pathways.forEach(function(p) {{
                var opt = document.createElement('option');
                opt.value = opt.textContent = p;
                select.appendChild(opt);
            }});
            if (pathways.size > 0) {{
                select.value = pathways.values().next().value;
                updatePathwayHeatmap();
            }}
        }}

        function updatePathwayHeatmap() {{
            var select  = document.getElementById('pathwayHeatmapSelect');
            var plotDiv = document.getElementById('pathwayHeatmapPlot');
            if (!select || !plotDiv) return;
            var pathway = select.value;
            if (!pathway) {{
                try {{ Plotly.purge(plotDiv); }} catch(e) {{}}
                plotDiv.innerHTML = '<p style="color:#888;text-align:center;padding:20px;">Select a pathway above to view the gene quality heatmap.</p>';
                return;
            }}

            // Build step map: gene name → pathway step number (from full rawBlastData)
            var geneStepMap = {{}};
            rawBlastData.forEach(function(r) {{
                if (r.Pathway !== pathway) return;
                var g = r.Gene || r.sseqid || 'Unknown';
                var step = r['Gene number in pathway'];
                if (step !== undefined && step !== null && !isNaN(parseFloat(step))) {{
                    geneStepMap[g] = parseFloat(step);
                }}
            }});

            // All genes in pathway (from raw data - to show gaps)
            var allGenes = new Set();
            rawBlastData.forEach(function(r) {{ if (r.Pathway === pathway) allGenes.add(r.Gene || r.sseqid || 'Unknown'); }});
            var genes = Array.from(allGenes);
            // Sort by step number so orthologue genes appear adjacent
            genes.sort(function(a, b) {{ return (geneStepMap[a] || 0) - (geneStepMap[b] || 0); }});
            if (genes.length === 0) {{ plotDiv.innerHTML = '<p style="color:#888;">No genes found for this pathway.</p>'; return; }}

            // Count DB genes per step: > 1 means interchangeable / orthologues
            var stepCounts = {{}};
            genes.forEach(function(g) {{
                var s = geneStepMap[g];
                if (s != null && !isNaN(s)) stepCounts[s] = (stepCounts[s] || 0) + 1;
            }});

            // Collect metric scores from filteredData
            var geneMap = {{}};
            filteredData.forEach(function(r) {{
                if (r.Pathway !== pathway) return;
                var g = r.Gene || r.sseqid || 'Unknown';
                if (!geneMap[g]) geneMap[g] = {{pident:[], qcovs:[], bitscore:[]}};
                if (r.pident   != null) geneMap[g].pident.push(parseFloat(r.pident));
                if (r.qcovs    != null) geneMap[g].qcovs.push(parseFloat(r.qcovs));
                if (r.bitscore != null) geneMap[g].bitscore.push(parseFloat(r.bitscore));
            }});

            var avg = function(arr) {{ return arr.length ? arr.reduce(function(a,b){{return a+b;}},0)/arr.length : null; }};

            // --- Interchangeable-gene background column shapes ---
            var _orthoClrs  = ['#dbeafe','#dcfce7','#fef3c7','#fce7f3','#ede9fe','#ffedd5'];
            var _orthoBrdr  = ['#93c5fd','#86efac','#fde68a','#f9a8d4','#c4b5fd','#fdba74'];
            var _stepRanges = {{}};
            genes.forEach(function(g, idx) {{
                var s = geneStepMap[g];
                if (s != null && !isNaN(s) && stepCounts[s] > 1) {{
                    if (!_stepRanges[s]) {{ _stepRanges[s] = {{ min: idx, max: idx }}; }}
                    else {{ _stepRanges[s].min = Math.min(_stepRanges[s].min, idx); _stepRanges[s].max = Math.max(_stepRanges[s].max, idx); }}
                }}
            }});
            var shapes = [];
            Object.keys(_stepRanges).forEach(function(s, gi) {{
                var rng = _stepRanges[s];
                var ci  = gi % _orthoClrs.length;
                shapes.push({{
                    type: 'rect', xref: 'x', yref: 'paper',
                    x0: rng.min - 0.5, x1: rng.max + 0.5, y0: 0, y1: 1,
                    fillcolor: _orthoClrs[ci], opacity: 0.35,
                    line: {{ width: 1.5, color: _orthoBrdr[ci], dash: 'dot' }},
                    layer: 'below'
                }});
            }});

            // --- Score metric rows ---
            var rows = ['% Identity','Coverage (%)','Bitscore (scaled 0-500)'];
            var zData = [[],[],[]];
            var textData = [[],[],[]];
            var colorscale = [
                [0,   'rgb(255,255,255)'],
                [0.01,'rgb(255,190,80)'],
                [0.35,'rgb(255,190,80)'],
                [0.36,'rgb(120,210,120)'],
                [1,   'rgb(0,120,40)']
            ];

            genes.forEach(function(g) {{
                var d = geneMap[g];
                if (!d || d.pident.length === 0) {{
                    zData[0].push(null); zData[1].push(null); zData[2].push(null);
                    textData[0].push('no hit'); textData[1].push(''); textData[2].push('');
                }} else {{
                    var pid = avg(d.pident);
                    var cov = avg(d.qcovs);
                    var bs  = avg(d.bitscore);
                    zData[0].push(pid);
                    zData[1].push(cov);
                    zData[2].push(bs != null ? Math.min(100, bs / 5) : null);
                    textData[0].push(pid != null ? pid.toFixed(1)+'%' : '');
                    textData[1].push(cov != null ? cov.toFixed(1)+'%' : '');
                    textData[2].push(bs  != null ? bs.toFixed(0)      : '');
                }}
            }});

            var trace = {{
                type: 'heatmap',
                x: genes,
                y: rows,
                z: zData,
                text: textData,
                texttemplate: '%{{text}}',
                colorscale: colorscale,
                zmin: 0, zmax: 100,
                xgap: 2, ygap: 2,
                showscale: true,
                colorbar: {{ title: 'Score', thickness: 14, len: 0.6 }}
            }};
            var layout = {{
                title: {{ text: 'Gene Quality: ' + pathway, font: {{size:14}} }},
                margin: {{l:150, r:60, t:50, b:140}},
                xaxis: {{tickangle:-40, automargin:true}},
                yaxis: {{automargin:true}},
                height: 300,
                paper_bgcolor: '#fff',
                shapes: shapes
            }};
            Plotly.react(plotDiv, [trace], layout, {{responsive:true, displayModeBar:false}});
        }}

        // Update functions list for Overview tab
        function updateFunctionsList() {{
            var listDiv = document.getElementById('functionsListDiv');
            if (!listDiv) return;
            var funcCounts = {{}};
            filteredData.forEach(function(r) {{
                var fn = r['Gene Function'] || r.Pathway || r.Gene || 'Unknown';
                funcCounts[fn] = (funcCounts[fn] || 0) + 1;
            }});
            var sorted = Object.keys(funcCounts).sort(function(a, b) {{ return funcCounts[b] - funcCounts[a]; }});
            if (sorted.length === 0) {{
                listDiv.innerHTML = '<span style="color:#999;font-style:italic;font-size:0.9em;">No hits with current filters.</span>';
                return;
            }}
            var _chipBg  = ['#e3f2fd','#fce4ec','#e8f5e9','#fffde7','#f3e5f5','#e0f2f1','#fff3e0','#ede7f6'];
            var _chipFg  = ['#1565c0','#c62828','#2e7d32','#f57f17','#6a1b9a','#00695c','#e65100','#4527a0'];
            function _esc(s) {{ return String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;'); }}
            listDiv.innerHTML = sorted.map(function(fn, i) {{
                var ci = i % _chipBg.length;
                return '<span class="func-chip" style="background:'+_chipBg[ci]+';border:1px solid '+_chipFg[ci]+';color:'+_chipFg[ci]+';"'
                     + ' title="'+funcCounts[fn]+' hits">'
                     + _esc(fn) + ' <span style="font-weight:400;opacity:0.70;">('+funcCounts[fn]+')</span></span>';
            }}).join('');
        }}

        // Update stat cards with filtered data
        function updateStatCards() {{
            // Calculate statistics from filtered data
            var uniqueQueryGenes = new Set();
            var uniqueStressGenes = new Set();
            var stressCategories = new Set();
            var identities = [];
            var coverages = [];
            
            filteredData.forEach(function(row) {{
                if (row.qseqid) uniqueQueryGenes.add(row.qseqid);
                if (row.sseqid) uniqueStressGenes.add(row.sseqid);
                if (row.Stress) stressCategories.add(row.Stress);
                if (row.pident) identities.push(parseFloat(row.pident));
                if (row.qcovs) coverages.push(parseFloat(row.qcovs));
            }});
            
            // Calculate averages
            var avgIdentity = identities.length > 0 ? identities.reduce((a,b) => a+b, 0) / identities.length : 0;
            var avgCoverage = coverages.length > 0 ? coverages.reduce((a,b) => a+b, 0) / coverages.length : 0;
            var bestHitIdentity = identities.length > 0 ? Math.max(...identities) : 0;
            
            // Calculate max stress coverage
            var stressCounts = {{}};
            var totalByStress = {{}};
            filteredData.forEach(function(row) {{
                var stress = row.Stress || 'Unknown';
                if (!stressCounts[stress]) {{
                    stressCounts[stress] = new Set();
                    totalByStress[stress] = 0;
                }}
                stressCounts[stress].add(row.sseqid);
            }});
            
            // Get total genes per stress from raw data
            rawBlastData.forEach(function(row) {{
                var stress = row.Stress || 'Unknown';
                if (!totalByStress[stress]) totalByStress[stress] = 0;
                if (!stressCounts[stress]) stressCounts[stress] = new Set();
            }});
            
            var maxCoverage = 0;
            Object.keys(stressCounts).forEach(function(stress) {{
                var coverage = (stressCounts[stress].size / Math.max(1, rawBlastData.filter(r => r.Stress === stress).length)) * 100;
                maxCoverage = Math.max(maxCoverage, coverage);
            }});
            
            // Update cards
            document.getElementById('totalHitsCard').textContent = filteredData.length.toLocaleString();
            document.getElementById('uniqueQueryGenesCard').textContent = uniqueQueryGenes.size.toLocaleString();
            document.getElementById('uniqueStressGenesCard').textContent = uniqueStressGenes.size.toLocaleString();
            document.getElementById('stressCategoriesCard').textContent = stressCategories.size;
            document.getElementById('avgIdentityCard').textContent = avgIdentity.toFixed(1) + '%';
            document.getElementById('avgCoverageCard').textContent = avgCoverage.toFixed(1) + '%';
            document.getElementById('bestHitIdentityCard').textContent = bestHitIdentity.toFixed(1) + '%';
            document.getElementById('maxStressCoverageCard').textContent = maxCoverage.toFixed(1) + '%';
        }}
        
        // Individual plot update functions
        function updateStressCoveragePlot() {{
            // Group by stress category
            var stressCounts = {{}};
            filteredData.forEach(function(row) {{
                var stress = row.Stress || 'Unknown';
                stressCounts[stress] = (stressCounts[stress] || 0) + 1;
            }});
            
            var stresses = Object.keys(stressCounts);
            var counts = stresses.map(function(s) {{ return stressCounts[s]; }});
            
            var data = [{{
                x: stresses,
                y: counts,
                type: 'bar',
                marker: {{ color: '#3498db' }}
            }}];
            
            var layout = {{
                title: 'Stress Category Coverage (Filtered)',
                xaxis: {{ title: 'Stress Category' }},
                yaxis: {{ title: 'Number of Hits' }}
            }};
            
            var plotDiv = document.getElementById('stressCoveragePlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, data, layout);
            }}
        }}
        
        function updateIdentityBitscorePlot() {{
            // Apply stress filter for graph 1 (traces are grouped by stress)
            var stressFilter = document.getElementById('identityFunctionFilter') ? document.getElementById('identityFunctionFilter').value : 'all';
            var dataToPlot = filteredData;
            
            if (stressFilter && stressFilter !== 'all') {{
                dataToPlot = filteredData.filter(function(r) {{
                    return r.Stress === stressFilter;
                }});
            }}
            
            // Rebuild graph 1 grouped by stress category with colors
            var stressGroups1 = {{}};
            dataToPlot.forEach(function(r) {{
                var stress = r.Stress || 'Unknown';
                if (!stressGroups1[stress]) stressGroups1[stress] = [];
                stressGroups1[stress].push(r);
            }});
            var fallbackColors = ['#636EFA','#EF553B','#00CC96','#AB63FA','#FFA15A','#19D3F3','#FF6692','#B6E880','#FF97FF','#FECB52'];
            var fallbackIdx = 0;
            var traces1 = [];
            Object.keys(stressGroups1).sort().forEach(function(stress) {{
                var pts = stressGroups1[stress];
                var color = (typeof stressColorMap !== 'undefined' && stressColorMap[stress]) ? stressColorMap[stress] : fallbackColors[fallbackIdx++ % fallbackColors.length];
                traces1.push({{
                    x: pts.map(function(r) {{ return r.pident; }}),
                    y: pts.map(function(r) {{ return r.bitscore; }}),
                    mode: 'markers',
                    type: 'scattergl',
                    name: stress,
                    marker: {{ size: 6, color: color, opacity: 0.6 }},
                    customdata: pts.map(function(r) {{
                        return [r['Gene Function'] || 'Unknown', r.Gene || r.sseqid || 'Unknown', r.qseqid || '', r.evalue || 0, stress];
                    }}),
                    hovertemplate: '<b>Stress:</b> %{{customdata[4]}}<br>' +
                                   '<b>Function:</b> %{{customdata[0]}}<br>' +
                                   '<b>Gene:</b> %{{customdata[1]}}<br>' +
                                   '<b>Query ID:</b> %{{customdata[2]}}<br>' +
                                   '<b>Identity:</b> %{{x:.1f}}%<br>' +
                                   '<b>Bitscore:</b> %{{y:.1f}}<br>' +
                                   '<b>E-value:</b> %{{customdata[3]:.2e}}<br>' +
                                   '<extra></extra>'
                }});
            }});
            
            var layout = {{
                title: 'Identity vs Bitscore by Stress Category (Filtered)',
                xaxis: {{ title: '% Identity' }},
                yaxis: {{ title: 'Bitscore' }},
                showlegend: true
            }};
            
            var plotDiv = document.getElementById('identityBitscorePlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, traces1, layout);
            }}
            
            // Also update the second plot (by gene function)
            var plotDiv2 = document.getElementById('identityBitscoreByGenePlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv2) {{
                // Apply gene function filter if selected
                var functionFilter2 = document.getElementById('identityFunctionFilter2') ? document.getElementById('identityFunctionFilter2').value : 'all';
                var dataToPlot2 = filteredData;
                
                if (functionFilter2 && functionFilter2 !== 'all') {{
                    dataToPlot2 = filteredData.filter(function(r) {{
                        return r['Gene Function'] === functionFilter2;
                    }});
                }}
                
                // Group filtered data by Gene Function
                var funcGroups = {{}};
                dataToPlot2.forEach(function(row) {{
                    var func = row['Gene Function'] || 'Unknown function';
                    if (!funcGroups[func]) funcGroups[func] = [];
                    funcGroups[func].push(row);
                }});
                
                // Create traces for each gene function
                var traces2 = [];
                var funcNames = Object.keys(funcGroups).sort();
                var funcColorIdx = 0;
                
                funcNames.forEach(function(func) {{
                    var funcData = funcGroups[func];
                    var fColor = fallbackColors[funcColorIdx++ % fallbackColors.length];
                    traces2.push({{
                        x: funcData.map(function(r) {{ return r.pident; }}),
                        y: funcData.map(function(r) {{ return r.bitscore; }}),
                        mode: 'markers',
                        type: 'scattergl',
                        name: func,
                        marker: {{ size: 8, color: fColor, opacity: 0.6 }},
                        customdata: funcData.map(function(r) {{
                            return [r['Gene Function'] || 'Unknown', r.Gene || r.sseqid || 'Unknown', r.qseqid || '', r.evalue || 0, r.Stress || 'Unknown', r.sseqid || ''];
                        }}),
                        hovertemplate: '<b>Function:</b> %{{customdata[0]}}<br>' +
                                       '<b>Gene:</b> %{{customdata[1]}}<br>' +
                                       '<b>Gene ID:</b> %{{customdata[5]}}<br>' +
                                       '<b>Query ID:</b> %{{customdata[2]}}<br>' +
                                       '<b>Identity:</b> %{{x:.1f}}%<br>' +
                                       '<b>Bitscore:</b> %{{y:.1f}}<br>' +
                                       '<b>E-value:</b> %{{customdata[3]:.2e}}<br>' +
                                       '<b>Stress:</b> %{{customdata[4]}}<br>' +
                                       '<extra></extra>'
                    }});
                }});
                
                var layout2 = {{
                    title: 'Percent Identity vs Bitscore (Colored by Function) - Filtered',
                    xaxis: {{ title: '% Identity' }},
                    yaxis: {{ title: 'Bitscore' }},
                    showlegend: true,
                    legend: {{ title: {{ text: 'Gene Function' }}, x: 1.01, y: 0.99 }}
                }};
                
                Plotly.react(plotDiv2, traces2, layout2);
            }}
        }}
        
        function updateGenomePlot() {{
            refreshGenomePlot1();
            refreshGenomePlot2();
        }}

        function _getGenomePlotDiv(containerId) {{
            var c = document.getElementById(containerId);
            return c ? c.getElementsByClassName('plotly-graph-div')[0] : null;
        }}

        function _storeOrigData(trace) {{
            if (!trace._origData) {{
                trace._origData = {{
                    x: trace.x ? trace.x.slice() : [],
                    y: trace.y ? trace.y.slice() : [],
                    customdata: trace.customdata ? trace.customdata.slice() : [],
                    markerSize: (trace.marker && Array.isArray(trace.marker.size))
                                ? trace.marker.size.slice() : (trace.marker ? trace.marker.size : [])
                }};
            }}
        }}

        function _applyGenomePointFilter(genomeDiv, minPident, minBitscore, contigFilter, funcFilter, showIncomplete) {{
            if (!genomeDiv || !genomeDiv.data) return;
            genomeDiv.data.forEach(function(trace) {{
                _storeOrigData(trace);
                var isBg = (trace.name === 'All Genes (Background)');
                var idx = [];
                for (var j = 0; j < trace._origData.customdata.length; j++) {{
                    var cd = trace._origData.customdata[j];
                    if (isBg) {{
                        // bg: [4]=contig
                        if (contigFilter === 'all' || (cd[4] && cd[4] === contigFilter)) idx.push(j);
                    }} else {{
                        // blast: [5]=pident [6]=function [10]=bitscore [12]=contig [13]=is_pathway_complete
                        var mc    = (contigFilter === 'all' || (cd[12] && cd[12] === contigFilter));
                        var mf    = (funcFilter === 'all' || cd[6] === funcFilter);
                        var mp    = (parseFloat(cd[5] || 0) >= minPident);
                        var mb    = (parseFloat(cd[10] || 0) >= minBitscore);
                        var mpath = (showIncomplete === undefined || showIncomplete || cd[13] === 1);
                        if (mc && mf && mp && mb && mpath) idx.push(j);
                    }}
                }}
                trace.x = idx.map(function(j) {{ return trace._origData.x[j]; }});
                trace.y = idx.map(function() {{ return 1; }});
                trace.customdata = idx.map(function(j) {{ return trace._origData.customdata[j]; }});
                if (!isBg && Array.isArray(trace._origData.markerSize)) {{
                    trace.marker = Object.assign({{}}, trace.marker, {{
                        size: idx.map(function(j) {{ return trace._origData.markerSize[j]; }})
                    }});
                }}
            }});
            Plotly.redraw(genomeDiv);
            _updateGenomeXAxis(genomeDiv, contigFilter);
        }}

        function _updateGenomeXAxis(genomeDiv, contigFilter) {{
            if (contigFilter !== 'all') {{
                var xVals = [];
                genomeDiv.data.forEach(function(t) {{
                    if (t.x) t.x.forEach(function(v) {{ if (v !== null && v !== undefined) xVals.push(v); }});
                }});
                if (xVals.length) {{
                    var mn = Math.min.apply(null, xVals), mx = Math.max.apply(null, xVals);
                    var pad = Math.max((mx - mn) * 0.05, 5000);
                    Plotly.relayout(genomeDiv, {{'xaxis.range': [mn - pad, mx + pad]}});
                }}
            }} else {{
                Plotly.relayout(genomeDiv, {{'xaxis.autorange': true}});
            }}
        }}

        function refreshGenomePlot1() {{
            var minPident   = parseFloat(document.getElementById('pidentFilter').value) || 0;
            var minBitscore = parseFloat(document.getElementById('bitscoreFilter').value) || 0;
            var cSel = document.getElementById('contigSelector');
            var contigFilter = cSel ? cSel.value : 'all';
            var funcFilter  = document.getElementById('genomeMapFunctionFilter').value;
            _applyGenomePointFilter(_getGenomePlotDiv('genomeMapPlot'), minPident, minBitscore, contigFilter, funcFilter, undefined);
        }}

        function refreshGenomePlot2() {{
            var minPident   = parseFloat(document.getElementById('pidentFilter').value) || 0;
            var minBitscore = parseFloat(document.getElementById('bitscoreFilter').value) || 0;
            var cSel = document.getElementById('contigSelector');
            var contigFilter = cSel ? cSel.value : 'all';
            var funcFilter  = document.getElementById('genomeMapFunctionFilter2').value;
            var incEl = document.getElementById('showIncompletePathways');
            var showIncomplete = incEl ? incEl.checked : false;
            _applyGenomePointFilter(_getGenomePlotDiv('genomeMapByGenePlot'), minPident, minBitscore, contigFilter, funcFilter, showIncomplete);
        }}

        function _OLD_updateGenomePlotBody_placeholder() {{
            // body replaced by refreshGenomePlot1/2 above
            var genomeDiv1 = _getGenomePlotDiv('genomeMapPlot');
            var genomeDiv2 = _getGenomePlotDiv('genomeMapByGenePlot');
            
            // Update first genome map (by stress category)
            // This map groups genes by stress, so we need to filter individual points within traces
            if (genomeDiv1 && genomeDiv1.data) {{
                genomeDiv1.data.forEach(function(trace, i) {{
                    // Skip background genes layer - always visible
                    if (trace.name === 'All Genes (Background)') {{
                        return;
                    }}
                    
                    // Store original data on first filter call
                    if (!trace._origData) {{
                        trace._origData = {{
                            x: trace.x.slice(),
                            y: trace.y.slice(),
                            'marker.size': trace.marker.size.slice(),
                            customdata: trace.customdata.slice()
                        }};
                    }}
                    
                    // Filter points based on thresholds
                    var filteredIndices = [];
                    for (var j = 0; j < trace._origData.customdata.length; j++) {{
                        var pident = trace._origData.customdata[j][5];
                        var bitscore = trace._origData.customdata[j][10];
                        if (pident >= minPident && bitscore >= minBitscore) {{
                            filteredIndices.push(j);
                        }}
                    }}
                    
                    // Update trace with filtered data
                    trace.x = filteredIndices.map(j => trace._origData.x[j]);
                    trace.y = filteredIndices.map(j => trace._origData.y[j]);
                    trace.marker.size = filteredIndices.map(j => trace._origData['marker.size'][j]);
                    trace.customdata = filteredIndices.map(j => trace._origData.customdata[j]);
                }});
                
                // Redraw the plot
                Plotly.redraw(genomeDiv1);
            }}
            
            // Update second genome map (by gene)
            // Same per-point filtering strategy as first map
            if (genomeDiv2 && genomeDiv2.data) {{
                genomeDiv2.data.forEach(function(trace, i) {{
                    // Skip background genes layer - always visible
                    if (trace.name === 'All Genes (Background)') {{
                        return;
                    }}
                    
                    // Store original data on first filter call
                    if (!trace._origData) {{
                        trace._origData = {{
                            x: trace.x.slice(),
                            y: trace.y.slice(),
                            'marker.size': trace.marker.size.slice(),
                            customdata: trace.customdata.slice()
                        }};
                    }}
                    
                    // Filter points based on thresholds
                    var filteredIndices = [];
                    for (var j = 0; j < trace._origData.customdata.length; j++) {{
                        var pident = trace._origData.customdata[j][5];
                        var bitscore = trace._origData.customdata[j][10];
                        if (pident >= minPident && bitscore >= minBitscore) {{
                            filteredIndices.push(j);
                        }}
                    }}
                    
                    // Update trace with filtered data
                    trace.x = filteredIndices.map(j => trace._origData.x[j]);
                    trace.y = filteredIndices.map(j => trace._origData.y[j]);
                    trace.marker.size = filteredIndices.map(j => trace._origData['marker.size'][j]);
                    trace.customdata = filteredIndices.map(j => trace._origData.customdata[j]);
                }});
                
                // Redraw the plot
                Plotly.redraw(genomeDiv2);
            }}
            
            console.log('Genome maps updated with filters: pident >=', minPident);
        }}
        
        function updateGeneFunctionsPlot() {{
            var functionCounts = {{}};
            filteredData.forEach(function(row) {{
                var func = row['Gene Function'] || 'Unknown';
                functionCounts[func] = (functionCounts[func] || 0) + 1;
            }});
            
            var functions = Object.keys(functionCounts).sort(function(a, b) {{
                return functionCounts[b] - functionCounts[a];
            }}).slice(0, 10);
            var counts = functions.map(function(f) {{ return functionCounts[f]; }});
            
            var data = [{{
                y: functions,
                x: counts,
                type: 'bar',
                orientation: 'h',
                marker: {{ color: '#3498db' }}
            }}];
            
            var layout = {{
                title: 'Top Gene Functions (Filtered)',
                xaxis: {{ title: 'Count' }},
                yaxis: {{ 
                    title: 'Gene Function',
                    automargin: true
                }},
                margin: {{ l: 200 }}
            }};
            
            var plotDiv = document.getElementById('geneFunctionsPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, data, layout);
            }}
        }}
        
        function updateProductTypesPlot() {{
            var productCounts = {{}};
            filteredData.forEach(function(row) {{
                var product = row['Product type'] || 'Unknown';
                productCounts[product] = (productCounts[product] || 0) + 1;
            }});
            
            var products = Object.keys(productCounts).sort(function(a, b) {{
                return productCounts[b] - productCounts[a];
            }}).slice(0, 10);
            var counts = products.map(function(p) {{ return productCounts[p]; }});
            
            var data = [{{
                y: products,
                x: counts,
                type: 'bar',
                orientation: 'h',
                marker: {{ color: '#3498db' }}
            }}];
            
            var layout = {{
                title: 'Top Product Types (Filtered)',
                xaxis: {{ title: 'Count' }},
                yaxis: {{ 
                    title: 'Product Type',
                    automargin: true
                }},
                margin: {{ l: 200 }}
            }};
            
            var plotDiv = document.getElementById('productTypesPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, data, layout);
            }}
        }}
        
        function updateDistributionPlots() {{
            // Update E-value distribution
            var evalues = filteredData.map(function(row) {{
                var evalue = parseFloat(row.evalue);
                if (evalue > 0) {{
                    return -Math.log10(evalue);
                }}
                return 0;
            }}).filter(function(v) {{ return !isNaN(v); }});
            
            var trace1 = {{
                x: evalues,
                type: 'histogram',
                nbinsx: 30,
                marker: {{ color: 'rgb(99, 110, 250)' }},
                name: 'E-value'
            }};
            
            var layout1 = {{
                title: 'E-value Distribution (log10) - Filtered',
                xaxis: {{ title: '-log10(E-value)' }},
                yaxis: {{ title: 'Number of Hits' }},
                height: 400
            }};
            
            var plotDiv1 = document.getElementById('evalueDistPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv1) {{
                Plotly.react(plotDiv1, [trace1], layout1);
            }}
            
            // Update query coverage distribution
            var coverages = filteredData.map(function(row) {{
                return parseFloat(row.qcovs);
            }}).filter(function(v) {{ return !isNaN(v); }});
            
            var trace2 = {{
                x: coverages,
                type: 'histogram',
                nbinsx: 30,
                marker: {{ color: 'rgb(99, 250, 110)' }},
                name: 'Coverage'
            }};
            
            var layout2 = {{
                title: 'Query Coverage Distribution - Filtered',
                xaxis: {{ title: 'Query Coverage (%)' }},
                yaxis: {{ title: 'Number of Hits' }},
                height: 400
            }};
            
            var plotDiv2 = document.getElementById('qcovsDistPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv2) {{
                Plotly.react(plotDiv2, [trace2], layout2);
            }}
        }}
        
        // updateHeatmap removed (Heatmap tab removed)
        function _noop_updateHeatmap() {{
            // Create stress vs gene function matrix
            var matrix = {{}};
            var stressCategories = new Set();
            var geneFunctions = {{}};
            
            filteredData.forEach(function(row) {{
                var stress = row.Stress || 'Unknown';
                var func = row['Gene Function'] || 'Unknown';
                
                stressCategories.add(stress);
                
                if (!matrix[stress]) {{
                    matrix[stress] = {{}};
                }}
                if (!matrix[stress][func]) {{
                    matrix[stress][func] = 0;
                }}
                matrix[stress][func]++;
                
                if (!geneFunctions[func]) {{
                    geneFunctions[func] = 0;
                }}
                geneFunctions[func]++;
            }});
            
            // Get top 20 functions
            var topFunctions = Object.keys(geneFunctions)
                .sort(function(a, b) {{ return geneFunctions[b] - geneFunctions[a]; }})
                .slice(0, 20);
            
            var stressList = Array.from(stressCategories).sort();
            
            // Build Z matrix
            var zValues = [];
            var rawValues = [];
            stressList.forEach(function(stress) {{
                var row = [];
                var rawRow = [];
                topFunctions.forEach(function(func) {{
                    var count = (matrix[stress] && matrix[stress][func]) || 0;
                    row.push(count);
                    rawRow.push(count);
                }});
                zValues.push(row);
                rawValues.push(rawRow);
            }});
            
            // Calculate Z-scores column-wise
            for (var col = 0; col < topFunctions.length; col++) {{
                var values = [];
                for (var row = 0; row < stressList.length; row++) {{
                    values.push(zValues[row][col]);
                }}
                var mean = values.reduce(function(a, b) {{ return a + b; }}, 0) / values.length;
                var variance = values.reduce(function(a, b) {{ return a + Math.pow(b - mean, 2); }}, 0) / values.length;
                var std = Math.sqrt(variance);
                
                if (std > 0) {{
                    for (var row = 0; row < stressList.length; row++) {{
                        zValues[row][col] = (zValues[row][col] - mean) / std;
                    }}
                }}
            }}
            
            var data = [{{
                z: zValues,
                x: topFunctions,
                y: stressList,
                type: 'heatmap',
                colorscale: 'Reds',
                customdata: rawValues,
                hovertemplate: '<b>Stress:</b> %{{y}}<br><b>Function:</b> %{{x}}<br><b>Z-score:</b> %{{z:.2f}}<br><b>Count:</b> %{{customdata}}<extra></extra>',
                colorbar: {{ title: 'Z-score' }}
            }}];
            
            var layout = {{
                title: 'Stress Category vs Gene Function Heatmap (Z-score normalized) - Filtered',
                xaxis: {{ 
                    title: 'Gene Function',
                    tickangle: -45,
                    side: 'bottom'
                }},
                yaxis: {{ 
                    title: 'Stress Category',
                    side: 'left'
                }},
                height: Math.max(600, stressList.length * 40),
                width: Math.max(1000, topFunctions.length * 60),
                margin: {{ l: 150, r: 50, t: 100, b: 200 }}
            }};
            
            var plotDiv = document.getElementById('heatmapPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, data, layout);
            }}
            
            // Update E-value heatmap (second heatmap)
            var evalueMatrix = {{}};
            var evalueStressCategories = new Set();
            var evalueGeneFunctions = {{}};
            
            filteredData.forEach(function(row) {{
                var stress = row.Stress || 'Unknown';
                var func = row['Gene Function'] || 'Unknown';
                var evalue = parseFloat(row.evalue);
                
                evalueStressCategories.add(stress);
                
                if (!evalueMatrix[stress]) {{
                    evalueMatrix[stress] = {{}};
                }}
                
                // Keep the minimum (best) e-value for each stress-function combination
                if (!evalueMatrix[stress][func] || evalue < evalueMatrix[stress][func]) {{
                    evalueMatrix[stress][func] = evalue;
                }}
                
                if (!evalueGeneFunctions[func]) {{
                    evalueGeneFunctions[func] = 0;
                }}
                evalueGeneFunctions[func]++;
            }});
            
            // Get top 20 functions
            var evalueTopFunctions = Object.keys(evalueGeneFunctions)
                .sort(function(a, b) {{ return evalueGeneFunctions[b] - evalueGeneFunctions[a]; }})
                .slice(0, 20);
            
            var evalueStressList = Array.from(evalueStressCategories).sort();
            
            // Build Z matrix with -log10(evalue)
            var evalueZValues = [];
            evalueStressList.forEach(function(stress) {{
                var row = [];
                evalueTopFunctions.forEach(function(func) {{
                    var evalue = (evalueMatrix[stress] && evalueMatrix[stress][func]);
                    if (evalue !== undefined && evalue > 0) {{
                        row.push(-Math.log10(evalue));
                    }} else if (evalue === 0) {{
                        row.push(300); // Cap at 300 for very small e-values
                    }} else {{
                        row.push(null);
                    }}
                }});
                evalueZValues.push(row);
            }});
            
            var evalueData = [{{
                z: evalueZValues,
                x: evalueTopFunctions,
                y: evalueStressList,
                type: 'heatmap',
                colorscale: 'Reds',
                hovertemplate: '<b>Stress:</b> %{{y}}<br><b>Function:</b> %{{x}}<br><b>-log10(E-value):</b> %{{z:.1f}}<extra></extra>',
                colorbar: {{ title: '-log10(E-value)' }}
            }}];
            
            var evalueLayout = {{
                title: 'Best E-values Heatmap (Higher = More Significant) - Filtered',
                xaxis: {{ 
                    title: 'Gene Function',
                    tickangle: -45,
                    side: 'bottom'
                }},
                yaxis: {{ 
                    title: 'Stress Category',
                    side: 'left'
                }},
                height: Math.max(600, evalueStressList.length * 40),
                width: Math.max(1000, evalueTopFunctions.length * 60),
                margin: {{ l: 150, r: 50, t: 100, b: 200 }}
            }};
            
            var evaluePlotDiv = document.getElementById('evalueHeatmapPlot').getElementsByClassName('plotly-graph-div')[0];
            if (evaluePlotDiv) {{
                Plotly.react(evaluePlotDiv, evalueData, evalueLayout);
            }}
        }}
        
        function updatePathwayClusterPlot() {{
            // Get toggle states
            var showBestOrthologOnly = document.getElementById('showBestOrthologOnly').checked;
            var showSingleGenes = document.getElementById('showSingleGenes').checked;
            
            // Pre-filter: remove incomplete pathways AND single-step "pathways" (pathway_total_steps <= 1).
            // A pathway with only 1 step is effectively a single gene and should not appear
            // in the Pathway Analysis tab (it would show "Gene evaluated: 1" confusingly).
            var pathwayTabData = filteredData.filter(function(row) {{
                if (row.is_pathway === true) {{
                    var completeness = parseFloat(row.pathway_completeness || 0);
                    var totalSteps = parseFloat(row.pathway_total_steps || 0);
                    return completeness >= 100.0 && totalSteps > 1;
                }}
                return true; // True single genes (not part of any pathway) pass through
            }});
            
            // Filter data based on showSingleGenes toggle
            var pathwayData;
            if (showSingleGenes) {{
                // Include complete-pathway genes plus true single genes
                pathwayData = pathwayTabData.slice();
            }} else {{
                // Only genes from complete pathways
                pathwayData = pathwayTabData.filter(function(row) {{
                    return row.is_pathway === true && row.pathway_name;
                }});
            }}
            
            // Apply best ortholog filter if enabled
            if (showBestOrthologOnly) {{
                // Group by ortholog group and keep only the best hit (highest bitscore)
                var orthologGroups = {{}};
                
                pathwayData.forEach(function(row) {{
                    // Create unique key for each ortholog group
                    // For pathway genes: pathway_name + pathway_step
                    // For single genes: use sseqid as unique identifier
                    var groupKey;
                    if (row.is_pathway && row.pathway_name) {{
                        groupKey = row.pathway_name + '_step_' + row.pathway_step;
                    }} else {{
                        groupKey = 'single_' + row.sseqid;
                    }}
                    
                    var bitscore = parseFloat(row.bitscore) || 0;
                    
                    if (!orthologGroups[groupKey] || bitscore > parseFloat(orthologGroups[groupKey].bitscore)) {{
                        orthologGroups[groupKey] = row;
                    }}
                }});
                
                // Convert back to array
                pathwayData = Object.values(orthologGroups);
            }}
            
            if (pathwayData.length === 0) {{
                var plotDiv = document.getElementById('pathwayClusterPlot').getElementsByClassName('plotly-graph-div')[0];
                if (plotDiv) {{
                    Plotly.react(plotDiv, [], {{
                        title: 'Complete Pathways: Individual Genes with Pathway Clusters (Filtered)',
                        annotations: [{{
                            text: 'No genes pass current filters',
                            xref: 'paper',
                            yref: 'paper',
                            x: 0.5,
                            y: 0.5,
                            showarrow: false,
                            font: {{ size: 16 }}
                        }}]
                    }});
                }}
                // Clear pathway stats chart
                var statsChartDiv = document.getElementById('pathwayStatsChart');
                if (statsChartDiv) {{
                    if (statsChartDiv._fullLayout) {{ Plotly.purge('pathwayStatsChart'); }}
                    statsChartDiv.innerHTML = '<div style=\"display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;\">No pathways to display</div>';
                }}
                var bsChartDiv = document.getElementById('pathwayBitscoreChart');
                if (bsChartDiv) {{
                    if (bsChartDiv._fullLayout) {{ Plotly.purge('pathwayBitscoreChart'); }}
                    bsChartDiv.innerHTML = '<div style=\"display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;\">No pathways to display</div>';
                }}
                return;
            }}
            
            // Get unique pathways from filtered data (exclude undefined/null)
            var uniquePathways = [...new Set(pathwayData.filter(r => r.pathway_name).map(r => r.pathway_name))];
            
            // Separate single genes (genes without pathway)
            var singleGenes = pathwayData.filter(r => !r.pathway_name || !r.is_pathway);
            
            // For each pathway, check if ALL required gene numbers are present in filtered data
            // A pathway is complete if the number of unique gene numbers equals the total expected steps
            var completePathways = [];
            uniquePathways.forEach(function(pathway) {{
                var genesInPathway = pathwayData.filter(r => r.pathway_name === pathway);
                
                // Get all unique gene numbers for this pathway in the filtered data
                var geneNumbers = [...new Set(genesInPathway.map(r => r.pathway_step))];
                
                // Get the total number of steps this pathway should have (from metadata)
                var totalSteps = genesInPathway[0].pathway_total_steps;
                
                // Pathway is complete if number of unique gene numbers equals total expected steps
                var isComplete = geneNumbers.length === totalSteps;
                
                if (isComplete) {{
                    completePathways.push(pathway);
                }}
            }});
            
            if (completePathways.length === 0 && (!showSingleGenes || singleGenes.length === 0)) {{
                var plotDiv = document.getElementById('pathwayClusterPlot').getElementsByClassName('plotly-graph-div')[0];
                if (plotDiv) {{
                    Plotly.react(plotDiv, [], {{
                        title: 'Complete Pathways: Individual Genes with Pathway Clusters (Filtered)',
                        annotations: [{{
                            text: 'No genes pass current filters',
                            xref: 'paper',
                            yref: 'paper',
                            x: 0.5,
                            y: 0.5,
                            showarrow: false,
                            font: {{ size: 16 }}
                        }}]
                    }});
                }}
                // Clear pathway stats chart
                var statsChartDiv = document.getElementById('pathwayStatsChart');
                if (statsChartDiv) {{
                    if (statsChartDiv._fullLayout) {{ Plotly.purge('pathwayStatsChart'); }}
                    statsChartDiv.innerHTML = '<div style=\"display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;\">No pathways to display</div>';
                }}
                var bsChartDiv = document.getElementById('pathwayBitscoreChart');
                if (bsChartDiv) {{
                    if (bsChartDiv._fullLayout) {{ Plotly.purge('pathwayBitscoreChart'); }}
                    bsChartDiv.innerHTML = '<div style=\"display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;\">No pathways to display</div>';
                }}
                return;
            }}
            
            // Color palette
            var colorPalette = [
                '#636EFA', '#EF553B', '#00CC96', '#AB63FA', '#FFA15A',
                '#19D3F3', '#FF6692', '#B6E880', '#FF97FF', '#FECB52',
                '#1F77B4', '#FF7F0E', '#2CA02C', '#D62728', '#9467BD',
                '#8C564B', '#E377C2', '#7F7F7F', '#BCBD22', '#17BECF'
            ];
            
            var traces = [];
            
            // If showing single genes, group them by function and add separate traces
            if (showSingleGenes && singleGenes.length > 0) {{
                // Group single genes by Gene Function
                var singleGenesByFunction = {{}};
                singleGenes.forEach(function(gene) {{
                    var funcName = gene['Gene Function'] || gene.Function || 'Unknown function';
                    if (!singleGenesByFunction[funcName]) {{
                        singleGenesByFunction[funcName] = [];
                    }}
                    singleGenesByFunction[funcName].push(gene);
                }});
                
                // Add a trace for each function
                Object.keys(singleGenesByFunction).forEach(function(funcName) {{
                    var genes = singleGenesByFunction[funcName];
                    traces.push({{
                        x: genes.map(r => parseFloat(r.pident)),
                        y: genes.map(r => parseFloat(r.bitscore)),
                        mode: 'markers',
                        name: funcName,
                        legendgroup: 'single_' + funcName,
                        marker: {{
                            color: '#999999',
                            size: 8,
                            opacity: 0.6,
                            line: {{ width: 1, color: 'white' }}
                        }},
                        customdata: genes.map(r => [
                            r.Gene || 'Unknown',
                            r.sseqid || 'Unknown',
                            '',
                            '',
                            r.evalue || 0,
                            r.is_orthologue || false,
                            r.qseqid || 'Unknown',
                            r.qcovs || 0,
                            r['Gene Function'] || r.Function || 'Unknown'
                        ]),
                        hovertemplate: '<b>Gene:</b> %{{customdata[0]}}<br>' +
                                     '<b>Function:</b> %{{customdata[8]}}<br>' +
                                     '<b>Accession:</b> %{{customdata[1]}}<br>' +
                                     '<b>Query ID:</b> %{{customdata[6]}}<br>' +
                                     '<b>Identity:</b> %{{x:.1f}}%<br>' +
                                     '<b>Bitscore:</b> %{{y:.1f}}<br>' +
                                     '<b>Coverage:</b> %{{customdata[7]:.1f}}%<br>' +
                                     '<b>E-value:</b> %{{customdata[4]:.2e}}<br>' +
                                     '<extra></extra>',
                        type: 'scattergl'
                    }});
                }});
            }}
            
            // Add individual gene points AND cluster circles for complete pathways
            // Link them with legendgroup so they toggle together
            completePathways.forEach(function(pathway, idx) {{
                var pathwayGenes = pathwayData.filter(r => r.pathway_name === pathway);
                var color = colorPalette[idx % colorPalette.length];
                var rgb = hexToRgb(color);
                
                // Add cluster ellipse first (if multiple genes)
                if (pathwayGenes.length > 1) {{
                    // Calculate stats for ellipse
                    var pidents = pathwayGenes.map(r => parseFloat(r.pident));
                    var bitscores = pathwayGenes.map(r => parseFloat(r.bitscore));
                    
                    var xMean = pidents.reduce((a,b) => a+b, 0) / pidents.length;
                    var yMean = bitscores.reduce((a,b) => a+b, 0) / bitscores.length;
                    
                    var xStd = Math.sqrt(pidents.reduce((sum, val) => sum + Math.pow(val - xMean, 2), 0) / pidents.length) * 2.5;
                    var yStd = Math.sqrt(bitscores.reduce((sum, val) => sum + Math.pow(val - yMean, 2), 0) / bitscores.length) * 2.5;
                    
                    // Create ellipse points
                    var ellipseX = [];
                    var ellipseY = [];
                    for (var i = 0; i <= 100; i++) {{
                        var theta = (i / 100) * 2 * Math.PI;
                        ellipseX.push(xMean + xStd * Math.cos(theta));
                        ellipseY.push(yMean + yStd * Math.sin(theta));
                    }}
                    
                    traces.push({{
                        x: ellipseX,
                        y: ellipseY,
                        mode: 'lines',
                        name: pathway,
                        legendgroup: pathway,
                        line: {{
                            color: 'rgba(' + rgb.r + ',' + rgb.g + ',' + rgb.b + ',0.5)',
                            width: 2
                        }},
                        fill: 'toself',
                        fillcolor: 'rgba(' + rgb.r + ',' + rgb.g + ',' + rgb.b + ',0.15)',
                        showlegend: false,
                        hoverinfo: 'skip'
                    }});
                }}
                
                // Add gene scatter points
                traces.push({{
                    x: pathwayGenes.map(r => parseFloat(r.pident)),
                    y: pathwayGenes.map(r => parseFloat(r.bitscore)),
                    mode: 'markers+text',
                    name: pathway,
                    legendgroup: pathway,
                    marker: {{
                        color: color,
                        size: 10,
                        opacity: 0.8,
                        line: {{
                            color: 'white',
                            width: 1.5
                        }}
                    }},
                    text: pathwayGenes.map(r => r.Gene || r.sseqid || ''),
                    textposition: 'top center',
                    textfont: {{size: 9}},
                    customdata: pathwayGenes.map(function(r) {{
                        return [
                            (r.Gene || 'Unknown') + ' (' + (r.sseqid || '') + ')',
                            r.qseqid || 'Unknown',
                            'Step ' + (r.pathway_step || 0) + ' of ' + (r.pathway_total_steps || 0),
                            (r.qcovs ? r.qcovs.toFixed(1) : '0') + '% coverage',
                            r.evalue ? r.evalue.toExponential(2) : 'N/A'
                        ];
                    }}),
                    hovertemplate: '<b>Pathway:</b> ' + pathway + '<br>' +
                                  '<b>Gene:</b> %{{customdata[0]}}<br>' +
                                  '<b>Query:</b> %{{customdata[1]}}<br>' +
                                  '%{{customdata[2]}}<br>' +
                                  '%{{customdata[3]}}<br>' +
                                  '<b>E-value:</b> %{{customdata[4]}}<br>' +
                                  '<b>Identity:</b> %{{x:.1f}}%<br>' +
                                  '<b>Bitscore:</b> %{{y:.1f}}<br>' +
                                  '<extra></extra>'
                }});
            }});
            
            // Get all complete pathway data for axis ranges
            var completePathwayData = [];
            completePathways.forEach(function(pathway) {{
                var genes = pathwayData.filter(r => r.pathway_name === pathway);
                completePathwayData = completePathwayData.concat(genes);
            }});
            
            var layout = {{
                title: 'Complete Pathways: Individual Genes with Pathway Clusters (Filtered)',
                xaxis: {{
                    title: '% Identity',
                    range: completePathwayData.length > 0
                        ? [Math.max(0, Math.min(...completePathwayData.map(r => parseFloat(r.pident))) - 5), 100]
                        : [0, 100]
                }},
                yaxis: {{
                    title: 'Bitscore',
                    range: completePathwayData.length > 0 ? [
                        Math.max(0, Math.min(...completePathwayData.map(r => parseFloat(r.bitscore))) - 50),
                        Math.max(...completePathwayData.map(r => parseFloat(r.bitscore))) + 50
                    ] : [0, 500]
                }},
                height: 700,
                showlegend: true,
                legend: {{
                    orientation: 'v',
                    yanchor: 'top',
                    y: 1,
                    xanchor: 'left',
                    x: 1.02,
                    bgcolor: 'rgba(255, 255, 255, 0.9)',
                    bordercolor: '#E2E2E2',
                    borderwidth: 1
                }},
                hovermode: 'closest'
            }};
            
            var plotDiv = document.getElementById('pathwayClusterPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, traces, layout);
            }}
            
            // Update pathway statistics display
            updatePathwayStats(completePathways, pathwayData, colorPalette, showSingleGenes, singleGenes);
        }}
        
        // Helper function to convert hex to RGB
        function hexToRgb(hex) {{
            var result = /^#?([a-f\\d]{{2}})([a-f\\d]{{2}})([a-f\\d]{{2}})$/i.exec(hex);
            return result ? {{
                r: parseInt(result[1], 16),
                g: parseInt(result[2], 16),
                b: parseInt(result[3], 16)
            }} : {{ r: 0, g: 0, b: 0 }};
        }}
        
        // Function to update pathway identity statistics bar chart
        // Bar height = avg % identity of best hit per gene in pathway
        // Whiskers: top T = best gene, bottom T = worst gene
        
        // Store last args so sort radio can re-render without re-running BLAST filters
        var _lastStatsArgs = null;
        function redrawPathwayStats() {{
            if (_lastStatsArgs) {{
                updatePathwayStats.apply(null, _lastStatsArgs);
            }}
        }}
        
        function updatePathwayStats(completePathways, pathwayData, colorPalette, showSingleGenes, singleGenes) {{
            _lastStatsArgs = [completePathways, pathwayData, colorPalette, showSingleGenes, singleGenes];
            
            // Read sort mode from radio buttons
            var sortRadio = document.querySelector('input[name="statsSortMode"]:checked');
            var sortMode = sortRadio ? sortRadio.value : 'avg'; // 'avg' | 'best' | 'worst'
            
            var chartDiv = document.getElementById('pathwayStatsChart');
            if (!chartDiv) return;
            
            if (completePathways.length === 0) {{
                if (chartDiv._fullLayout) {{ Plotly.purge('pathwayStatsChart'); }}
                chartDiv.innerHTML = '<div style=\"display:flex;align-items:center;height:100%;justify-content:center;color:#868e96;font-size:14px;padding:20px;\">No complete pathways to display</div>';
                return;
            }}
            
            var pathwayNames = [];
            var avgPidents = [];
            var errorPlus = [];
            var errorMinus = [];
            var barColors = [];
            var hoverTexts = [];
            
            completePathways.forEach(function(pathway, idx) {{
                var pathwayGenes = pathwayData.filter(r => r.pathway_name === pathway);
                
                // Get best hit (highest pident) per gene step
                var bestPerStep = {{}};
                var bestGeneName = {{}};
                pathwayGenes.forEach(function(gene) {{
                    var step = gene.pathway_step;
                    var pident = parseFloat(gene.pident);
                    if (bestPerStep[step] === undefined || pident > bestPerStep[step]) {{
                        bestPerStep[step] = pident;
                        bestGeneName[step] = gene['Gene Function'] || gene.Gene || ('Gene ' + step);
                    }}
                }});
                
                var steps = Object.keys(bestPerStep);
                var bestHits = steps.map(function(s) {{ return bestPerStep[s]; }});
                
                var avgPident = bestHits.reduce(function(a, b) {{ return a + b; }}, 0) / bestHits.length;
                var maxPident = Math.max.apply(null, bestHits);
                var minPident = Math.min.apply(null, bestHits);
                
                var maxStep = steps[bestHits.indexOf(maxPident)];
                var minStep = steps[bestHits.indexOf(minPident)];
                
                var color = colorPalette[idx % colorPalette.length];
                
                pathwayNames.push(pathway);
                avgPidents.push(parseFloat(avgPident.toFixed(2)));
                errorPlus.push(parseFloat((maxPident - avgPident).toFixed(2)));
                errorMinus.push(parseFloat((avgPident - minPident).toFixed(2)));
                barColors.push(color);
                hoverTexts.push(
                    '<b>' + pathway + '</b><br>' +
                    'Avg identity: ' + avgPident.toFixed(1) + '%<br>' +
                    'Best gene: ' + bestGeneName[maxStep] + ' (' + maxPident.toFixed(1) + '%)<br>' +
                    'Worst gene: ' + bestGeneName[minStep] + ' (' + minPident.toFixed(1) + '%)<br>' +
                    'Genes evaluated: ' + bestHits.length
                );
            }});
            
            // Sort all arrays — key depends on user-selected sort mode
            // best hit = avg + errorPlus (= maxPident), worst hit = avg - errorMinus (= minPident)
            var sortIndices = avgPidents.map(function(v, i) {{ return i; }});
            sortIndices.sort(function(a, b) {{
                var ka, kb;
                if (sortMode === 'best') {{
                    ka = avgPidents[a] + errorPlus[a];  // maxPident
                    kb = avgPidents[b] + errorPlus[b];
                }} else if (sortMode === 'worst') {{
                    ka = avgPidents[a] - errorMinus[a]; // minPident
                    kb = avgPidents[b] - errorMinus[b];
                }} else {{
                    ka = avgPidents[a];
                    kb = avgPidents[b];
                }}
                return kb - ka; // descending
            }});
            pathwayNames  = sortIndices.map(function(i) {{ return pathwayNames[i]; }});
            avgPidents    = sortIndices.map(function(i) {{ return avgPidents[i]; }});
            errorPlus     = sortIndices.map(function(i) {{ return errorPlus[i]; }});
            errorMinus    = sortIndices.map(function(i) {{ return errorMinus[i]; }});
            barColors     = sortIndices.map(function(i) {{ return barColors[i]; }});
            hoverTexts    = sortIndices.map(function(i) {{ return hoverTexts[i]; }});
            
            var trace = {{
                type: 'bar',
                x: pathwayNames,
                y: avgPidents,
                marker: {{ color: barColors }},
                error_y: {{
                    type: 'data',
                    symmetric: false,
                    array: errorPlus,
                    arrayminus: errorMinus,
                    visible: true,
                    color: '#444444',
                    thickness: 2,
                    width: 10
                }},
                hovertemplate: '%{{customdata}}<extra></extra>',
                customdata: hoverTexts
            }};
            
            var layout = {{
                height: 500,
                margin: {{ t: 10, b: 150, l: 65, r: 20 }},
                yaxis: {{
                    title: '% Identity (avg of best hit per gene)',
                    range: [0, 105],
                    showgrid: true,
                    gridcolor: '#f0f0f0',
                    zeroline: false
                }},
                xaxis: {{
                    tickangle: -35,
                    automargin: true
                }},
                plot_bgcolor: '#ffffff',
                paper_bgcolor: '#ffffff',
                showlegend: false,
                bargap: 0.35
            }};
            
            // Clear any innerHTML placeholder before Plotly renders into the div
            if (!chartDiv._fullLayout) {{ chartDiv.innerHTML = ''; }}
            Plotly.react('pathwayStatsChart', [trace], layout, {{responsive: true, displayModeBar: false}});
            
            // ---- Bitscore chart ----
            var bsChartDiv = document.getElementById('pathwayBitscoreChart');
            if (!bsChartDiv) return;
            
            var bsNames = [];
            var avgBitscores = [];
            var bsErrorPlus = [];
            var bsErrorMinus = [];
            var bsColors = [];
            var bsHoverTexts = [];
            
            completePathways.forEach(function(pathway, idx) {{
                var pathwayGenes = pathwayData.filter(r => r.pathway_name === pathway);
                
                // Get best bitscore per gene step (independently of pident)
                var bestBsPerStep = {{}};
                var bestBsGeneName = {{}};
                pathwayGenes.forEach(function(gene) {{
                    var step = gene.pathway_step;
                    var bs = parseFloat(gene.bitscore);
                    if (bestBsPerStep[step] === undefined || bs > bestBsPerStep[step]) {{
                        bestBsPerStep[step] = bs;
                        bestBsGeneName[step] = gene['Gene Function'] || gene.Gene || ('Gene ' + step);
                    }}
                }});
                
                var bsSteps = Object.keys(bestBsPerStep);
                var bsHits = bsSteps.map(function(s) {{ return bestBsPerStep[s]; }});
                
                var avgBs = bsHits.reduce(function(a, b) {{ return a + b; }}, 0) / bsHits.length;
                var maxBs = Math.max.apply(null, bsHits);
                var minBs = Math.min.apply(null, bsHits);
                
                var maxBsStep = bsSteps[bsHits.indexOf(maxBs)];
                var minBsStep = bsSteps[bsHits.indexOf(minBs)];
                
                var color = colorPalette[idx % colorPalette.length];
                
                bsNames.push(pathway);
                avgBitscores.push(parseFloat(avgBs.toFixed(1)));
                bsErrorPlus.push(parseFloat((maxBs - avgBs).toFixed(1)));
                bsErrorMinus.push(parseFloat((avgBs - minBs).toFixed(1)));
                bsColors.push(color);
                bsHoverTexts.push(
                    '<b>' + pathway + '</b><br>' +
                    'Avg bitscore: ' + avgBs.toFixed(1) + '<br>' +
                    'Best gene: ' + bestBsGeneName[maxBsStep] + ' (' + maxBs.toFixed(1) + ')<br>' +
                    'Worst gene: ' + bestBsGeneName[minBsStep] + ' (' + minBs.toFixed(1) + ')<br>' +
                    'Genes evaluated: ' + bsHits.length
                );
            }});
            
            // Sort bitscore arrays — same sort mode as identity chart for consistency
            var bsSortIdx = avgBitscores.map(function(v, i) {{ return i; }});
            bsSortIdx.sort(function(a, b) {{
                var ka, kb;
                if (sortMode === 'best') {{
                    ka = avgBitscores[a] + bsErrorPlus[a];
                    kb = avgBitscores[b] + bsErrorPlus[b];
                }} else if (sortMode === 'worst') {{
                    ka = avgBitscores[a] - bsErrorMinus[a];
                    kb = avgBitscores[b] - bsErrorMinus[b];
                }} else {{
                    ka = avgBitscores[a];
                    kb = avgBitscores[b];
                }}
                return kb - ka;
            }});
            bsNames        = bsSortIdx.map(function(i) {{ return bsNames[i]; }});
            avgBitscores   = bsSortIdx.map(function(i) {{ return avgBitscores[i]; }});
            bsErrorPlus    = bsSortIdx.map(function(i) {{ return bsErrorPlus[i]; }});
            bsErrorMinus   = bsSortIdx.map(function(i) {{ return bsErrorMinus[i]; }});
            bsColors       = bsSortIdx.map(function(i) {{ return bsColors[i]; }});
            bsHoverTexts   = bsSortIdx.map(function(i) {{ return bsHoverTexts[i]; }});
            
            var bsTrace = {{
                type: 'bar',
                x: bsNames,
                y: avgBitscores,
                marker: {{ color: bsColors }},
                error_y: {{
                    type: 'data',
                    symmetric: false,
                    array: bsErrorPlus,
                    arrayminus: bsErrorMinus,
                    visible: true,
                    color: '#444444',
                    thickness: 2,
                    width: 10
                }},
                hovertemplate: '%{{customdata}}<extra></extra>',
                customdata: bsHoverTexts
            }};
            
            var bsLayout = {{
                height: 500,
                margin: {{ t: 10, b: 150, l: 75, r: 20 }},
                yaxis: {{
                    title: 'Bitscore (avg of best hit per gene)',
                    showgrid: true,
                    gridcolor: '#f0f0f0',
                    zeroline: false
                }},
                xaxis: {{
                    tickangle: -35,
                    automargin: true
                }},
                plot_bgcolor: '#ffffff',
                paper_bgcolor: '#ffffff',
                showlegend: false,
                bargap: 0.35
            }};
            
            if (!bsChartDiv._fullLayout) {{ bsChartDiv.innerHTML = ''; }}
            Plotly.react('pathwayBitscoreChart', [bsTrace], bsLayout, {{responsive: true, displayModeBar: false}});
        }}
        
        function doiLinks(text) {{
            text = String(text).trim();
            if (!text) return '';
            return text.split(/[;,\s]+/).map(function(p) {{
                p = p.replace(/\.+$/, '');
                if (!p) return '';
                if (/^https?:\/\//i.test(p)) return '<a href="' + p + '" target="_blank" rel="noopener">' + p + '</a>';
                if (p.indexOf('10.') === 0) return '<a href="https://doi.org/' + p + '" target="_blank" rel="noopener">' + p + '</a>';
                return p;
            }}).filter(function(s) {{ return s; }}).join('; ');
        }}

        function updateDataTable() {{
            // Instead of trying to update rows, rebuild the entire table HTML
            var tableHtml = '<table id="blast-results-table" class="display nowrap compact dataframe"><thead><tr>';
            
            // Determine columns from first row of data
            if (filteredData.length === 0) {{
                console.log('No filtered data to display in table');
                return;
            }}
            
            var firstRow = filteredData[0];
            var columns = [];
            
            // Standard columns
            if (firstRow.hasOwnProperty('qseqid')) columns.push('qseqid');
            if (firstRow.hasOwnProperty('sseqid')) columns.push('sseqid');
            if (firstRow.hasOwnProperty('pident')) columns.push('pident');
            if (firstRow.hasOwnProperty('qcovs')) columns.push('qcovs');
            if (firstRow.hasOwnProperty('evalue')) columns.push('evalue');
            if (firstRow.hasOwnProperty('bitscore')) columns.push('bitscore');
            if (firstRow.hasOwnProperty('Pathway')) columns.push('Pathway');
            if (firstRow.hasOwnProperty('Stress')) columns.push('Stress');
            if (firstRow.hasOwnProperty('Gene Function')) columns.push('Gene Function');
            if (firstRow.hasOwnProperty('Product type')) columns.push('Product type');
            if (firstRow.hasOwnProperty('Doi evidence')) columns.push('Doi evidence');
            
            // Create header
            columns.forEach(function(col) {{
                tableHtml += '<th>' + col + '</th>';
            }});
            tableHtml += '</tr></thead><tbody>';
            
            // Create rows
            filteredData.forEach(function(row) {{
                tableHtml += '<tr>';
                columns.forEach(function(col) {{
                    var value = row[col];
                    if (value === null || value === undefined) value = '';
                    if (col === 'Doi evidence') value = doiLinks(value);
                    tableHtml += '<td>' + value + '</td>';
                }});
                tableHtml += '</tr>';
            }});
            tableHtml += '</tbody></table>';
            
            // Destroy existing DataTable
            if ($.fn.DataTable.isDataTable('#blast-results-table')) {{
                $('#blast-results-table').DataTable().destroy();
            }}
            
            // Replace table HTML
            $('#blast-results-table').replaceWith(tableHtml);
            
            // Reinitialize DataTable
            $('#blast-results-table').DataTable({{
                "pageLength": 25,
                "order": [[ 2, "desc" ]],
                "scrollX": false,
                "dom": 'Bfrtip',
                "buttons": ['copy', 'csv', 'excel'],
                "autoWidth": true,
                "responsive": true,
                "deferRender": true
            }});
        }}
        
        // Initialize filter event listeners - sync slider and number input
        document.getElementById('pidentFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.pident = value;
            document.getElementById('pidentValue').textContent = value;
            document.getElementById('pidentInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('pidentInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(100, parseFloat(e.target.value) || 0));
            filterState.pident = value;
            document.getElementById('pidentValue').textContent = value;
            document.getElementById('pidentFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        document.getElementById('bitscoreFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.bitscore = value;
            document.getElementById('bitscoreValue').textContent = value;
            document.getElementById('bitscoreInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('bitscoreInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(500, parseFloat(e.target.value) || 0));
            filterState.bitscore = value;
            document.getElementById('bitscoreValue').textContent = value;
            document.getElementById('bitscoreFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        document.getElementById('coverageFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.coverage = value;
            document.getElementById('coverageValue').textContent = value;
            document.getElementById('coverageInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('coverageInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(100, parseFloat(e.target.value) || 0));
            filterState.coverage = value;
            document.getElementById('coverageValue').textContent = value;
            document.getElementById('coverageFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        // Stress category filter functions
        function updateStressFilter() {{
            // Get all checked stress categories
            var selected = [];
            allStressCategories.forEach(function(stress) {{
                var checkbox = document.getElementById('stress_' + stress.replace(/[^a-zA-Z0-9]/g, '_'));
                if (checkbox && checkbox.checked) {{
                    selected.push(stress);
                }}
            }});
            
            // If all are selected, use empty array (meaning show all)
            if (selected.length === allStressCategories.length) {{
                filterState.stresses = [];
            }} else {{
                filterState.stresses = selected;
            }}
            
            applyFilters();
        }}
        
        function toggleAllStresses() {{
            var checkboxes = document.querySelectorAll('#stressCheckboxes input[type=\"checkbox\"]');
            var allChecked = Array.from(checkboxes).every(cb => cb.checked);
            
            // If all checked, uncheck all; otherwise check all
            checkboxes.forEach(function(cb) {{
                cb.checked = !allChecked;
            }});
            
            updateStressFilter();
        }}
        
        function initializeStressCheckboxes() {{
            var container = document.getElementById('stressCheckboxes');
            if (!container) return;
            
            container.innerHTML = '';
            allStressCategories.forEach(function(stress) {{
                var checkboxId = 'stress_' + stress.replace(/[^a-zA-Z0-9]/g, '_');
                
                var wrapper = document.createElement('div');
                wrapper.style.marginBottom = '8px';
                wrapper.style.display = 'flex';
                wrapper.style.alignItems = 'center';
                
                var checkbox = document.createElement('input');
                checkbox.type = 'checkbox';
                checkbox.id = checkboxId;
                checkbox.checked = true;  // All selected by default
                checkbox.style.marginRight = '8px';
                checkbox.style.flexShrink = '0';
                checkbox.addEventListener('change', updateStressFilter);
                
                var label = document.createElement('label');
                label.setAttribute('for', checkboxId);
                label.style.color = '#333';
                label.style.cursor = 'pointer';
                label.style.fontSize = '13px';
                label.style.userSelect = 'none';
                label.textContent = stress;
                
                wrapper.appendChild(checkbox);
                wrapper.appendChild(label);
                container.appendChild(wrapper);
            }});
        }}
        
        // Load saved filters from localStorage on page load
        window.addEventListener('DOMContentLoaded', function() {{
            // Initialize stress checkboxes first
            initializeStressCheckboxes();
            initPathwayHeatmapDropdown();
            
            var saved = localStorage.getItem('microSTRESSdb_filters');
            if (saved) {{
                try {{
                    var savedState = JSON.parse(saved);
                    filterState.pident = savedState.pident || 0;
                    filterState.bitscore = savedState.bitscore || 0;
                    filterState.coverage = savedState.coverage || 0;
                    filterState.stresses = savedState.stresses || [];
                    
                    document.getElementById('pidentFilter').value = filterState.pident;
                    document.getElementById('bitscoreFilter').value = filterState.bitscore;
                    document.getElementById('coverageFilter').value = filterState.coverage;
                    document.getElementById('pidentInput').value = filterState.pident;
                    document.getElementById('bitscoreInput').value = filterState.bitscore;
                    document.getElementById('coverageInput').value = filterState.coverage;
                    document.getElementById('pidentValue').textContent = filterState.pident;
                    document.getElementById('bitscoreValue').textContent = filterState.bitscore;
                    document.getElementById('coverageValue').textContent = filterState.coverage;
                    
                    // Restore stress checkbox states
                    if (filterState.stresses.length > 0) {{
                        // Uncheck all first
                        allStressCategories.forEach(function(stress) {{
                            var checkbox = document.getElementById('stress_' + stress.replace(/[^a-zA-Z0-9]/g, '_'));
                            if (checkbox) checkbox.checked = false;
                        }});
                        // Then check only the saved ones
                        filterState.stresses.forEach(function(stress) {{
                            var checkbox = document.getElementById('stress_' + stress.replace(/[^a-zA-Z0-9]/g, '_'));
                            if (checkbox) checkbox.checked = true;
                        }});
                    }}
                    
                    applyFilters();
                }} catch(e) {{
                    console.error('Error loading saved filters:', e);
                }}
            }} else {{
                // Initialize counts on first load
                document.getElementById('filteredHitsCount').textContent = rawBlastData.length;
                document.getElementById('totalHitsCount').textContent = rawBlastData.length;
                // Always run on first load so all charts populate (not just when saved filters exist)
                applyFilters();
            }}
        }});
        
        // Function to create an HTML table from data
        function createTable(data, title) {{
            if (!data || data.length === 0) {{
                return '<p>No data available</p>';
            }}
            
            // Generate unique table ID based on timestamp
            var tableId = 'dynamicTable_' + Date.now();
            
            var html = '<table id="' + tableId + '" class="display">';
            html += '<thead><tr>';
            
            // Get headers from first row
            var headers = Object.keys(data[0]);
            headers.forEach(function(header) {{
                html += '<th>' + header + '</th>';
            }});
            html += '</tr></thead><tbody>';
            
            // Add data rows
            data.forEach(function(row) {{
                html += '<tr>';
                headers.forEach(function(header) {{
                    var value = row[header];
                    if (typeof value === 'number') {{
                        value = value.toFixed(2);
                    }}
                    html += '<td>' + value + '</td>';
                }});
                html += '</tr>';
            }});
            html += '</tbody></table>';
            
            // Initialize DataTable after a short delay to ensure DOM is ready
            setTimeout(function() {{
                $('#' + tableId).DataTable({{
                    pageLength: 10,
                    order: [[2, 'desc']], // Sort by 3rd column (pident) descending by default
                    scrollX: true,
                    autoWidth: false
                }});
            }}, 100);
            
            return html;
        }}
        
        // Add click handlers for Gene Functions plot
        var geneFunctionsDiv = document.getElementById('geneFunctionsPlot').getElementsByClassName('plotly-graph-div')[0];
        if (geneFunctionsDiv) {{
            geneFunctionsDiv.on('plotly_click', function(data) {{
                var label = data.points[0].y;
                // Filter from current filteredData
                var tableData = filteredData.filter(function(row) {{
                    return row['Gene Function'] === label;
                }});
                if (tableData && tableData.length > 0) {{
                    document.getElementById('geneFunctionsTableContent').innerHTML = createTable(tableData, label);
                    document.getElementById('geneFunctionsTable').style.display = 'block';
                }}
            }});
        }}
        
        // Add click handlers for Product Types plot
        var productTypesDiv = document.getElementById('productTypesPlot').getElementsByClassName('plotly-graph-div')[0];
        if (productTypesDiv) {{
            productTypesDiv.on('plotly_click', function(data) {{
                var label = data.points[0].y;
                // Filter from current filteredData
                var tableData = filteredData.filter(function(row) {{
                    return row['Product type'] === label;
                }});
                if (tableData && tableData.length > 0) {{
                    document.getElementById('productTypesTableContent').innerHTML = createTable(tableData, label);
                    document.getElementById('productTypesTable').style.display = 'block';
                }}
            }});
        }}
        
        // Add click handlers for E-value Distribution plot
        var evalueDistDiv = document.getElementById('evalueDistPlot').getElementsByClassName('plotly-graph-div')[0];
        if (evalueDistDiv) {{
            evalueDistDiv.on('plotly_click', function(data) {{
                // Get the clicked bar's x value (this is the bin center)
                var clickedValue = data.points[0].x;
                
                // Filter data from filteredData based on -log10(evalue) within a reasonable range
                // The histogram bins the data, so we need to find items close to this bin
                var tableData = filteredData.filter(function(row) {{
                    var evalue = parseFloat(row.evalue);
                    if (evalue > 0) {{
                        var logEvalue = -Math.log10(evalue);
                        // Use a range around the clicked bin (approximately bin width)
                        return Math.abs(logEvalue - clickedValue) < 5;  // Adjust tolerance as needed
                    }}
                    return false;
                }});
                
                if (tableData && tableData.length > 0) {{
                    document.getElementById('evalueDistTableContent').innerHTML = createTable(tableData, 'E-values near -log10 = ' + clickedValue.toFixed(1));
                    document.getElementById('evalueDistTable').style.display = 'block';
                }}
            }});
        }}
        
        // Add click handlers for Query Coverage Distribution plot
        var qcovsDistDiv = document.getElementById('qcovsDistPlot').getElementsByClassName('plotly-graph-div')[0];
        if (qcovsDistDiv) {{
            qcovsDistDiv.on('plotly_click', function(data) {{
                // Get the clicked bar's x value (this is the bin center)
                var clickedValue = data.points[0].x;
                
                // Filter data from filteredData based on qcovs within a reasonable range
                var tableData = filteredData.filter(function(row) {{
                    var qcovs = parseFloat(row.qcovs);
                    if (!isNaN(qcovs)) {{
                        // Use a range around the clicked bin (approximately bin width)
                        return Math.abs(qcovs - clickedValue) < 5;  // Adjust tolerance as needed
                    }}
                    return false;
                }});
                
                if (tableData && tableData.length > 0) {{
                    document.getElementById('qcovsDistTableContent').innerHTML = createTable(tableData, 'Coverage near ' + clickedValue.toFixed(1) + '%');
                    document.getElementById('qcovsDistTable').style.display = 'block';
                }}
            }});
        }}
        
        // Pathway Clusters click handler
        var pathwayClusterDiv = document.getElementById('pathwayClusterPlot').getElementsByClassName('plotly-graph-div')[0];
        if (pathwayClusterDiv) {{
            pathwayClusterDiv.on('plotly_click', function(data) {{
                var pathway = data.points[0].data.name;
                // Get data for this pathway from plotData.pathwayClusters
                if (plotData.pathwayClusters && plotData.pathwayClusters[pathway]) {{
                    var tableData = plotData.pathwayClusters[pathway];
                    if (tableData && tableData.length > 0) {{
                        document.getElementById('pathwayClusterTableContent').innerHTML = createTable(tableData, 'Pathway: ' + pathway);
                        document.getElementById('pathwayClusterTable').style.display = 'block';
                    }}
                }}
            }});
        }}
        
        // Stress Coverage click handler
        var stressCoverageDiv = document.getElementById('stressCoveragePlot').getElementsByClassName('plotly-graph-div')[0];
        if (stressCoverageDiv) {{
            stressCoverageDiv.on('plotly_click', function(data) {{
                var stress = data.points[0].x;
                // Filter from current filteredData, not original plotData
                var tableData = filteredData.filter(function(row) {{
                    return row.Stress === stress;
                }});
                if (tableData && tableData.length > 0) {{
                    document.getElementById('stressCoverageTableContent').innerHTML = createTable(tableData, stress);
                    document.getElementById('stressCoverageTable').style.display = 'block';
                }}
            }});
        }}
        
        // Populate filter dropdowns and set up filtering
        function setupFilters() {{
            // Get unique gene functions from identity data
            var functions = new Set();
            
            if (plotData.identityBitscore) {{
                for (var key in plotData.identityBitscore) {{
                    plotData.identityBitscore[key].forEach(function(item) {{
                        if (item['Gene Function']) functions.add(item['Gene Function']);
                    }});
                }}
            }}
            
            // Populate function filters for all 4 dropdowns
            var functionOptions = Array.from(functions).sort();
            var genomeFunctionSelect = document.getElementById('genomeMapFunctionFilter');
            var genomeFunctionSelect2 = document.getElementById('genomeMapFunctionFilter2');
            var identityFunctionSelect = document.getElementById('identityFunctionFilter');
            var identityFunctionSelect2 = document.getElementById('identityFunctionFilter2');
            
            functionOptions.forEach(function(func) {{
                var opt1 = document.createElement('option');
                opt1.value = func;
                opt1.textContent = func;
                genomeFunctionSelect.appendChild(opt1);
                
                var opt2 = document.createElement('option');
                opt2.value = func;
                opt2.textContent = func;
                genomeFunctionSelect2.appendChild(opt2);
                
                var opt4 = document.createElement('option');
                opt4.value = func;
                opt4.textContent = func;
                identityFunctionSelect2.appendChild(opt4);
            }});

            // Populate stress filter for graph 1 (traces are grouped by stress)
            allStressCategories.forEach(function(stress) {{
                var opt = document.createElement('option');
                opt.value = stress;
                opt.textContent = stress;
                identityFunctionSelect.appendChild(opt);
            }});
            
            // Add change listeners for filtering
            identityFunctionSelect.addEventListener('change', function() {{
                updateIdentityBitscorePlot();
            }});
            identityFunctionSelect2.addEventListener('change', function() {{
                updateIdentityBitscorePlot();
            }});
            genomeFunctionSelect.addEventListener('change', refreshGenomePlot1);
            genomeFunctionSelect2.addEventListener('change', refreshGenomePlot2);

            // Populate contig selector from genome map data
            var contigSel = document.getElementById('contigSelector');
            if (contigSel && plotData.genomeMap && plotData.genomeMap.__contigs__) {{
                var contigs = plotData.genomeMap.__contigs__;
                contigs.forEach(function(c) {{
                    var opt = document.createElement('option');
                    opt.value = c; opt.textContent = c;
                    contigSel.appendChild(opt);
                }});
                contigSel.addEventListener('change', function() {{
                    refreshGenomePlot1(); refreshGenomePlot2();
                }});
            }}

            // Incomplete pathway toggle (map 2 only)
            var incToggle = document.getElementById('showIncompletePathways');
            if (incToggle) {{
                incToggle.addEventListener('change', refreshGenomePlot2);
            }}
        }}
        
        function filterIdentityPlot() {{
            var functionFilter = document.getElementById('identityFunctionFilter').value;
            
            var identityDiv = document.getElementById('identityBitscorePlot').getElementsByClassName('plotly-graph-div')[0];
            if (!identityDiv) return;
            
            var data = identityDiv.data;
            var updates = {{}};
            
            data.forEach(function(trace, i) {{
                var visible = true;
                
                // Filter by function if needed
                if (functionFilter !== 'all') {{
                    var hasFunction = false;
                    if (trace.customdata) {{
                        for (var j = 0; j < trace.customdata.length; j++) {{
                            if (trace.customdata[j][0] === functionFilter) {{
                                hasFunction = true;
                                break;
                            }}
                        }}
                    }}
                    if (!hasFunction) visible = false;
                }}
                
                if (!updates.visible) updates.visible = [];
                updates.visible.push(visible);
            }});
            
            Plotly.restyle(identityDiv, updates);
        }}
        
        function filterIdentityByGenePlot() {{
            var functionFilter = document.getElementById('identityFunctionFilter2').value;
            
            var identityDiv = document.getElementById('identityBitscoreByGenePlot').getElementsByClassName('plotly-graph-div')[0];
            if (!identityDiv) return;
            
            var data = identityDiv.data;
            var updates = {{}};
            
            data.forEach(function(trace, i) {{
                var visible = true;
                
                // Filter by function if needed
                if (functionFilter !== 'all') {{
                    var hasFunction = false;
                    if (trace.customdata) {{
                        for (var j = 0; j < trace.customdata.length; j++) {{
                            if (trace.customdata[j][0] === functionFilter) {{
                                hasFunction = true;
                                break;
                            }}
                        }}
                    }}
                    if (!hasFunction) visible = false;
                }}
                
                if (!updates.visible) updates.visible = [];
                updates.visible.push(visible);
            }});
            
            Plotly.restyle(identityDiv, updates);
        }}
        
        function filterGenomePlot() {{
            // Replaced by refreshGenomePlot1
            refreshGenomePlot1();
        }}
        
        function filterGenomeByGenePlot() {{
            // Replaced by refreshGenomePlot2
            refreshGenomePlot2();
        }}
        
        // Initialize filters after page loads
        setupFilters();
        // Apply default incomplete-pathway filter for the second genome map
        setTimeout(function() {{ refreshGenomePlot2(); }}, 150);
    </script>
</body>
</html>"""
        
        return html_content
    
    def _create_stats_html(self, stats: Dict[str, Any]) -> str:
        """Create HTML for summary statistics"""
        spi           = stats.get('spi', 0.0)
        spi_identity  = stats.get('spi_identity', 0.0) * 100
        spi_coverage  = stats.get('spi_coverage', 0.0) * 100
        spi_bitscore  = stats.get('spi_bitscore', 0.0) * 100
        spi_function  = stats.get('spi_function', 0.0) * 100

        # Colour the SPI card: green ≥ 60, amber ≥ 35, red < 35
        if spi >= 60:
            spi_bg, spi_fg = '#1a7a4a', '#ffffff'
        elif spi >= 35:
            spi_bg, spi_fg = '#e67e22', '#ffffff'
        else:
            spi_bg, spi_fg = '#c0392b', '#ffffff'

        spi_card_html = f"""
        <div class="stat-card" id="spiCard"
             style="background:{spi_bg};color:{spi_fg};grid-column:span 2;
                    cursor:help;position:relative;"
             title="Stress Potential Index = (Identity + Coverage + Bitscore + Function) / 4 × 100">
            <div class="stat-value" style="color:{spi_fg};font-size:2.2em">{spi:.1f}</div>
            <div class="stat-label" style="color:{spi_fg};font-weight:700">Stress Potential Index</div>
            <div style="font-size:0.72em;margin-top:4px;color:{spi_fg};opacity:0.85">
                Identity&nbsp;{spi_identity:.0f}%&nbsp;&nbsp;·&nbsp;&nbsp;
                Coverage&nbsp;{spi_coverage:.0f}%&nbsp;&nbsp;·&nbsp;&nbsp;
                Bitscore&nbsp;{spi_bitscore:.0f}%&nbsp;&nbsp;·&nbsp;&nbsp;
                Functions&nbsp;{spi_function:.0f}%
            </div>
        </div>
        """

        stats_cards = [
            ("Total Hits", f"{stats.get('total_hits', 0):,}", "totalHitsCard"),
            ("Unique Query Genes", f"{stats.get('unique_query_genes', 0):,}", "uniqueQueryGenesCard"),
            ("Unique Stress Genes", f"{stats.get('unique_stress_genes', 0):,}", "uniqueStressGenesCard"),
            ("Stress Categories", f"{stats.get('stress_categories', 0)}", "stressCategoriesCard"),
            ("Avg Identity", f"{stats.get('avg_identity', 0):.1f}%", "avgIdentityCard"),
            ("Avg Coverage", f"{stats.get('avg_coverage', 0):.1f}%", "avgCoverageCard"),
            ("Best Hit Identity", f"{stats.get('best_hit_identity', 0):.1f}%", "bestHitIdentityCard"),
            ("Max Stress Coverage", f"{stats.get('max_stress_coverage', 0):.1f}%", "maxStressCoverageCard"),
            ("Unique Functions", f"{stats.get('unique_functions', 0):,}", "uniqueFunctionsCard"),
        ]
        
        cards_html = spi_card_html
        for label, value, card_id in stats_cards:
            cards_html += f"""
            <div class="stat-card">
                <div class="stat-value" id="{card_id}">{value}</div>
                <div class="stat-label">{label}</div>
            </div>
            """
        
        return f'<div class="stats-grid">{cards_html}</div>'
    
    def _create_empty_report(self, sample_name: str, output_file: Path) -> None:
        """Create report for samples with no hits"""
        html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <title>blast2STRESS Report - {sample_name}</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; text-align: center; }}
        .empty-report {{ background-color: #f8f9fa; padding: 40px; border-radius: 10px; }}
        h1 {{ color: #495057; }}
        .no-data {{ color: #6c757d; font-size: 18px; }}
    </style>
</head>
<body>
    <div class="empty-report">
        <h1>blast2STRESS Report - {sample_name}</h1>
        <div class="no-data">
            <p>No stress-alleviating genes found in this sample.</p>
            <p>This could indicate:</p>
            <ul style="text-align: left; display: inline-block;">
                <li>The organism lacks stress-alleviating capabilities</li>
                <li>Genes are present but below significance thresholds</li>
                <li>Novel stress mechanisms not in the database</li>
            </ul>
        </div>
        <p style="color: #6c757d; font-style: italic; margin-top: 30px;">
            Report generated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
        </p>
    </div>
</body>
</html>"""
        
        with open(output_file, 'w', encoding='utf-8') as f:
            f.write(html_content)


def create_gene_overlap_bubble_plot(all_samples_data: List[Dict]) -> tuple[str, Dict]:
    """
    Create an interactive visualization showing gene overlap between genome species.
    
    For 2-3 samples: Creates Venn-style overlapping circles
    For 4+ samples: Creates network graph with connection strength showing overlap
    
    Args:
        all_samples_data: List of dicts with 'sample_name', 'df_genes' for each sample
        
    Returns:
        tuple: (HTML string of plot, dict of overlap data for interactivity)
    """
    logger = logging.getLogger(__name__)
    
    # Extract unique stress genes (sseqid) for each sample
    sample_genes = {}
    for sample in all_samples_data:
        sample_name = sample['sample_name']
        df = sample.get('df_genes', sample['df'])
        
        # Get unique stress genes that had matches
        if 'sseqid' in df.columns:
            unique_genes = set(df['sseqid'].dropna().unique())
            sample_genes[sample_name] = unique_genes
            logger.info(f"{sample_name}: {len(unique_genes)} unique stress genes")
    
    if len(sample_genes) < 2:
        logger.warning("Need at least 2 samples for overlap analysis")
        return '<p>Need at least 2 samples for gene overlap analysis</p>', {}
    
    samples = list(sample_genes.keys())
    num_samples = len(samples)
    
    # Store gene lists for interactivity
    overlap_genes = {}
    
    # Calculate all pairwise overlaps AND unique genes for data export
    for i, sample1 in enumerate(samples):
        for j, sample2 in enumerate(samples):
            if i < j:
                genes1 = sample_genes[sample1]
                genes2 = sample_genes[sample2]
                shared = genes1 & genes2
                unique1 = genes1 - genes2
                unique2 = genes2 - genes1
                
                # Store shared genes
                key_shared = f"{sample1}|{sample2}"
                overlap_genes[key_shared] = sorted(list(shared))
                
                # Store unique genes for each sample (relative to this comparison)
                key_unique1 = f"unique|{sample1}|{sample2}"
                overlap_genes[key_unique1] = sorted(list(unique1))
                
                key_unique2 = f"unique|{sample2}|{sample1}"
                overlap_genes[key_unique2] = sorted(list(unique2))
    
    # For 3 samples, also calculate 3-way overlaps
    if num_samples == 3:
        s0, s1, s2 = samples[0], samples[1], samples[2]
        genes0, genes1, genes2 = sample_genes[s0], sample_genes[s1], sample_genes[s2]
        
        # All three samples
        all_three = genes0 & genes1 & genes2
        overlap_genes[f"all|{s0}|{s1}|{s2}"] = sorted(list(all_three))
        
        # Only two samples (excluding the third)
        only_01 = (genes0 & genes1) - genes2
        overlap_genes[f"only|{s0}|{s1}"] = sorted(list(only_01))
        
        only_02 = (genes0 & genes2) - genes1
        overlap_genes[f"only|{s0}|{s2}"] = sorted(list(only_02))
        
        only_12 = (genes1 & genes2) - genes0
        overlap_genes[f"only|{s1}|{s2}"] = sorted(list(only_12))
        
        # Unique to each sample (not in any other)
        only_0 = genes0 - genes1 - genes2
        overlap_genes[f"only|{s0}"] = sorted(list(only_0))
        
        only_1 = genes1 - genes0 - genes2
        overlap_genes[f"only|{s1}"] = sorted(list(only_1))
        
        only_2 = genes2 - genes0 - genes1
        overlap_genes[f"only|{s2}"] = sorted(list(only_2))
    
    # Choose visualization based on number of samples
    if num_samples <= 3:
        plot_html = _create_venn_diagram(sample_genes, samples, logger)
    else:
        plot_html = _create_network_graph(sample_genes, samples, logger)
    
    logger.info(f"Created gene overlap visualization for {num_samples} samples")
    
    return plot_html, overlap_genes


def _create_venn_diagram(sample_genes: Dict, samples: List[str], logger) -> str:
    """Create Venn-style overlapping circles for 2-3 samples"""
    import math
    
    fig = go.Figure()
    
    if len(samples) == 2:
        # Two-circle Venn diagram
        sample1, sample2 = samples[0], samples[1]
        genes1 = sample_genes[sample1]
        genes2 = sample_genes[sample2]
        
        shared = genes1 & genes2
        unique1 = genes1 - genes2
        unique2 = genes2 - genes1
        
        # Calculate circle sizes based on gene counts
        total1 = len(genes1)
        total2 = len(genes2)
        max_size = max(total1, total2)
        
        # Scale circles proportionally
        radius1 = 100 * math.sqrt(total1 / max_size)
        radius2 = 100 * math.sqrt(total2 / max_size)
        
        # Position circles to show overlap
        overlap_ratio = len(shared) / max(total1, total2) if max(total1, total2) > 0 else 0
        distance = radius1 + radius2 - (radius1 + radius2) * overlap_ratio * 1.5
        
        center1_x, center1_y = 200, 200
        center2_x, center2_y = 200 + distance, 200
        
        # Draw circles
        theta = np.linspace(0, 2 * np.pi, 100)
        
        # Circle 1
        x1 = center1_x + radius1 * np.cos(theta)
        y1 = center1_y + radius1 * np.sin(theta)
        
        # Circle 2
        x2 = center2_x + radius2 * np.cos(theta)
        y2 = center2_y + radius2 * np.sin(theta)
        
        # Add circles as shapes with fill
        fig.add_trace(go.Scatter(
            x=x1.tolist(), y=y1.tolist(),
            fill='toself',
            fillcolor='rgba(31, 119, 180, 0.5)',  # Increased opacity
            line=dict(color='rgb(31, 119, 180)', width=3),
            hovertemplate=f'<b>{sample1}</b><br>Total genes: {total1}<br>Unique genes: {len(unique1)}<br><i>Click to view details</i><extra></extra>',
            name=sample1,
            showlegend=True,
            mode='lines',
            customdata=[[sample1, sample2]] * len(x1.tolist())  # Store both sample names for click handler
        ))
        
        fig.add_trace(go.Scatter(
            x=x2.tolist(), y=y2.tolist(),
            fill='toself',
            fillcolor='rgba(255, 127, 14, 0.5)',  # Increased opacity
            line=dict(color='rgb(255, 127, 14)', width=3),
            hovertemplate=f'<b>{sample2}</b><br>Total genes: {total2}<br>Unique genes: {len(unique2)}<br><i>Click to view details</i><extra></extra>',
            name=sample2,
            showlegend=True,
            mode='lines',
            customdata=[[sample1, sample2]] * len(x2.tolist())  # Store both sample names for click handler
        ))
        
        # Add clickable markers for unique genes and shared genes
        # Unique to sample 1 - clickable marker
        unique1_x = center1_x - radius1/2
        fig.add_trace(go.Scatter(
            x=[unique1_x],
            y=[center1_y],
            mode='markers+text',
            marker=dict(size=60, color='rgba(31, 119, 180, 0.1)', line=dict(width=0)),
            text=f"<b>{len(unique1)}</b><br>unique",
            textfont=dict(size=14, color='rgb(31, 119, 180)'),
            textposition='middle center',
            hovertemplate=f'<b>{sample1} only</b><br>{len(unique1)} unique genes<br><i>Click to view</i><extra></extra>',
            name=f'{sample1} unique',
            showlegend=False,
            customdata=[['unique', sample1, sample2]]
        ))
        
        # Shared genes - clickable marker
        overlap_x = (center1_x + center2_x) / 2
        fig.add_trace(go.Scatter(
            x=[overlap_x],
            y=[center1_y],
            mode='markers+text',
            marker=dict(size=80, color='rgba(0, 128, 0, 0.1)', line=dict(width=0)),
            text=f"<b>{len(shared)}</b><br>shared",
            textfont=dict(size=16, color='darkgreen'),
            textposition='middle center',
            hovertemplate=f'<b>Shared genes</b><br>{len(shared)} genes in both<br><i>Click to view</i><extra></extra>',
            name='Shared',
            showlegend=False,
            customdata=[['shared', sample1, sample2]]
        ))
        
        # Unique to sample 2 - clickable marker
        unique2_x = center2_x + radius2/2
        fig.add_trace(go.Scatter(
            x=[unique2_x],
            y=[center2_y],
            mode='markers+text',
            marker=dict(size=60, color='rgba(255, 127, 14, 0.1)', line=dict(width=0)),
            text=f"<b>{len(unique2)}</b><br>unique",
            textfont=dict(size=14, color='rgb(255, 127, 14)'),
            textposition='middle center',
            hovertemplate=f'<b>{sample2} only</b><br>{len(unique2)} unique genes<br><i>Click to view</i><extra></extra>',
            name=f'{sample2} unique',
            showlegend=False,
            customdata=[['unique', sample2, sample1]]
        ))
        
        # Add sample labels with transparent background
        fig.add_annotation(
            x=center1_x,
            y=center1_y + radius1 + 30,
            text=f"<b>{sample1}</b><br>({total1} genes)",
            showarrow=False,
            font=dict(size=12),
            bgcolor='rgba(255,255,255,0.7)',
            borderpad=4
        )
        
        fig.add_annotation(
            x=center2_x,
            y=center2_y + radius2 + 30,
            text=f"<b>{sample2}</b><br>({total2} genes)",
            showarrow=False,
            font=dict(size=12),
            bgcolor='rgba(255,255,255,0.7)',
            borderpad=4
        )
        
        fig.update_layout(
            title=dict(
                text='Gene Overlap Diagram<br><sub>Click on numbers to see gene lists</sub>',
                x=0.5,
                xanchor='center'
            ),
            xaxis=dict(visible=False, range=[0, 500]),
            yaxis=dict(visible=False, range=[0, 400], scaleanchor='x'),
            height=500,
            width=700,
            plot_bgcolor='white',
            showlegend=True,
            legend=dict(x=0.02, y=0.98),
            hovermode='closest'
        )
    
    else:  # 3 samples - create three-way Venn
        # Simplified 3-way Venn (positioned circles)
        colors = ['rgba(31, 119, 180, 0.5)', 'rgba(255, 127, 14, 0.5)', 'rgba(44, 160, 44, 0.5)']
        line_colors = ['rgb(31, 119, 180)', 'rgb(255, 127, 14)', 'rgb(44, 160, 44)']
        
        # Calculate overlaps
        genes_list = [sample_genes[s] for s in samples]
        
        # Position circles in triangle
        radius = 80
        centers = [
            (200, 280),  # top
            (140, 180),  # bottom left
            (260, 180)   # bottom right
        ]
        
        theta = np.linspace(0, 2 * np.pi, 100)
        
        for idx, (sample, center, color, line_color) in enumerate(zip(samples, centers, colors, line_colors)):
            cx, cy = center
            x = cx + radius * np.cos(theta)
            y = cy + radius * np.sin(theta)
            
            total = len(sample_genes[sample])
            
            # For 3-sample Venn, create customdata with all sample pairs
            sample_pairs = [samples[0], samples[1], samples[2]]
            
            fig.add_trace(go.Scatter(
                x=x.tolist(), y=y.tolist(),
                fill='toself',
                fillcolor=color,
                line=dict(color=line_color, width=3),
                hovertemplate=f'<b>{sample}</b><br>Total genes: {total}<br><i>Click to view overlaps</i><extra></extra>',
                name=sample,
                showlegend=True,
                mode='lines',
                customdata=[sample_pairs] * len(x.tolist())
            ))
            
            # Add label
            label_y = cy + radius + 25 if idx == 0 else cy - radius - 25
            fig.add_annotation(
                x=cx,
                y=label_y,
                text=f"<b>{sample}</b><br>({total})",
                showarrow=False,
                font=dict(size=11),
                bgcolor='rgba(255,255,255,0.9)'
            )
        
        # Calculate and display overlaps
        all_three = genes_list[0] & genes_list[1] & genes_list[2]
        only_01 = (genes_list[0] & genes_list[1]) - genes_list[2]
        only_02 = (genes_list[0] & genes_list[2]) - genes_list[1]
        only_12 = (genes_list[1] & genes_list[2]) - genes_list[0]
        only_0 = genes_list[0] - genes_list[1] - genes_list[2]
        only_1 = genes_list[1] - genes_list[0] - genes_list[2]
        only_2 = genes_list[2] - genes_list[0] - genes_list[1]
        
        # Add clickable markers for all overlap regions
        # Center (all three samples) - clickable
        fig.add_trace(go.Scatter(
            x=[200],
            y=[230],
            mode='markers+text',
            marker=dict(size=50, color='rgba(0, 128, 0, 0.1)', line=dict(width=0)),
            text=f"<b>{len(all_three)}</b>",
            textfont=dict(size=14, color='darkgreen'),
            textposition='middle center',
            hovertemplate=f'<b>All 3 samples</b><br>{len(all_three)} shared genes<br><i>Click to view</i><extra></extra>',
            name='All 3',
            showlegend=False,
            customdata=[['all', samples[0], samples[1], samples[2]]]
        ))
        
        # Pairwise overlaps (2 samples only)
        # Samples 0 & 1 (top-left region)
        fig.add_trace(go.Scatter(
            x=[170],
            y=[250],
            mode='markers+text',
            marker=dict(size=40, color='rgba(128, 0, 128, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_01)}</b>",
            textfont=dict(size=12, color='purple'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[0]} & {samples[1]} only</b><br>{len(only_01)} genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[0]}-{samples[1]}',
            showlegend=False,
            customdata=[['only', samples[0], samples[1]]]
        ))
        
        # Samples 0 & 2 (top-right region)
        fig.add_trace(go.Scatter(
            x=[230],
            y=[250],
            mode='markers+text',
            marker=dict(size=40, color='rgba(128, 0, 128, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_02)}</b>",
            textfont=dict(size=12, color='purple'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[0]} & {samples[2]} only</b><br>{len(only_02)} genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[0]}-{samples[2]}',
            showlegend=False,
            customdata=[['only', samples[0], samples[2]]]
        ))
        
        # Samples 1 & 2 (bottom region)
        fig.add_trace(go.Scatter(
            x=[200],
            y=[195],
            mode='markers+text',
            marker=dict(size=40, color='rgba(128, 0, 128, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_12)}</b>",
            textfont=dict(size=12, color='purple'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[1]} & {samples[2]} only</b><br>{len(only_12)} genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[1]}-{samples[2]}',
            showlegend=False,
            customdata=[['only', samples[1], samples[2]]]
        ))
        
        # Unique to each sample (outside all overlaps)
        # Unique to sample 0 (top)
        fig.add_trace(go.Scatter(
            x=[200],
            y=[295],
            mode='markers+text',
            marker=dict(size=35, color='rgba(31, 119, 180, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_0)}</b>",
            textfont=dict(size=11, color='rgb(31, 119, 180)'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[0]} only</b><br>{len(only_0)} unique genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[0]} unique',
            showlegend=False,
            customdata=[['only', samples[0]]]
        ))
        
        # Unique to sample 1 (bottom-left)
        fig.add_trace(go.Scatter(
            x=[125],
            y=[165],
            mode='markers+text',
            marker=dict(size=35, color='rgba(255, 127, 14, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_1)}</b>",
            textfont=dict(size=11, color='rgb(255, 127, 14)'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[1]} only</b><br>{len(only_1)} unique genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[1]} unique',
            showlegend=False,
            customdata=[['only', samples[1]]]
        ))
        
        # Unique to sample 2 (bottom-right)
        fig.add_trace(go.Scatter(
            x=[275],
            y=[165],
            mode='markers+text',
            marker=dict(size=35, color='rgba(44, 160, 44, 0.1)', line=dict(width=0)),
            text=f"<b>{len(only_2)}</b>",
            textfont=dict(size=11, color='rgb(44, 160, 44)'),
            textposition='middle center',
            hovertemplate=f'<b>{samples[2]} only</b><br>{len(only_2)} unique genes<br><i>Click to view</i><extra></extra>',
            name=f'{samples[2]} unique',
            showlegend=False,
            customdata=[['only', samples[2]]]
        ))
        
        fig.update_layout(
            title=dict(
                text='Gene Overlap Diagram (3-way)<br><sub>Click on numbers to see gene lists</sub>',
                x=0.5,
                xanchor='center'
            ),
            xaxis=dict(visible=False, range=[50, 350]),
            yaxis=dict(visible=False, range=[100, 350], scaleanchor='x'),
            height=500,
            width=600,
            plot_bgcolor='white',
            showlegend=True,
            legend=dict(x=0.02, y=0.98),
            hovermode='closest'
        )
    
    return pio.to_html(fig, full_html=False, include_plotlyjs=False)


def _create_network_graph(sample_genes: Dict, samples: List[str], logger) -> str:
    """Create network graph showing connections between samples for 4+ samples"""
    import math
    
    fig = go.Figure()
    
    # Calculate all pairwise similarities
    n = len(samples)
    edges = []
    edge_weights = []
    
    for i in range(n):
        for j in range(i + 1, n):
            genes1 = sample_genes[samples[i]]
            genes2 = sample_genes[samples[j]]
            shared = len(genes1 & genes2)
            total = len(genes1 | genes2)
            jaccard = shared / total if total > 0 else 0
            
            if shared > 0:  # Only draw edge if there's overlap
                edges.append((i, j, shared, jaccard))
                edge_weights.append(shared)
    
    # Position nodes in a circle
    angle_step = 2 * math.pi / n
    radius = 200
    node_positions = []
    
    for i in range(n):
        angle = i * angle_step - math.pi / 2  # Start at top
        x = 300 + radius * math.cos(angle)
        y = 300 + radius * math.sin(angle)
        node_positions.append((x, y))
    
    # Draw edges (connections)
    max_weight = max(edge_weights) if edge_weights else 1
    
    for i, j, shared, jaccard in edges:
        x0, y0 = node_positions[i]
        x1, y1 = node_positions[j]
        
        # Line thickness based on shared genes
        line_width = 1 + (shared / max_weight) * 10
        
        # Color based on Jaccard similarity
        color_intensity = int(255 * jaccard)
        line_color = f'rgba(50, {color_intensity}, 50, 0.6)'
        
        fig.add_trace(go.Scatter(
            x=[x0, x1],
            y=[y0, y1],
            mode='lines',
            line=dict(width=line_width, color=line_color),
            hovertemplate=f'{samples[i]} ↔ {samples[j]}<br>Shared: {shared}<br>Jaccard: {jaccard:.3f}<extra></extra>',
            showlegend=False
        ))
    
    # Draw nodes (samples)
    node_x = [pos[0] for pos in node_positions]
    node_y = [pos[1] for pos in node_positions]
    node_sizes = [len(sample_genes[s]) for s in samples]
    max_size = max(node_sizes)
    scaled_sizes = [30 + (size / max_size) * 50 for size in node_sizes]
    
    fig.add_trace(go.Scatter(
        x=node_x,
        y=node_y,
        mode='markers+text',
        marker=dict(
            size=scaled_sizes,
            color=node_sizes,
            colorscale='Viridis',
            showscale=True,
            colorbar=dict(title='Gene<br>Count', thickness=15, len=0.5),
            line=dict(width=2, color='white')
        ),
        text=samples,
        textposition='top center',
        textfont=dict(size=10, color='black'),
        hovertemplate='<b>%{text}</b><br>Total genes: %{marker.color}<extra></extra>',
        showlegend=False
    ))
    
    fig.update_layout(
        title=dict(
            text='Gene Overlap Network<br><sub>Node size = gene count | Edge thickness = shared genes | Edge color = similarity</sub>',
            x=0.5,
            xanchor='center'
        ),
        xaxis=dict(visible=False, range=[0, 600]),
        yaxis=dict(visible=False, range=[0, 600], scaleanchor='x'),
        height=700,
        width=700,
        plot_bgcolor='white',
        hovermode='closest'
    )
    
    return pio.to_html(fig, full_html=False, include_plotlyjs=False)


def _load_sample_metadata(work_dir: str = ".") -> pd.DataFrame:
    """Load optional sample_metadata.csv from the project root.

    Expected columns (all optional except 'sample'):
        sample           — matches sample_name used by the pipeline
        genus            — genus name, e.g. 'Pseudomonas'
        isolation_source — e.g. 'rhizosphere', 'bulk soil', 'plant endosphere', 'water'

    If the file does not exist, an empty DataFrame with those columns is returned
    and all samples will be shown without grouping.

    Create the file with one row per proteome file, e.g.:
        sample,genus,isolation_source
        Pseudomonas_sp_SBW25,Pseudomonas,rhizosphere
        Bacillus_subtilis_168,Bacillus,bulk soil
    """
    search_dirs = [
        Path(work_dir),
        Path(work_dir).parent,
        Path(work_dir).parent.parent,
        Path("."),
    ]
    for d in search_dirs:
        candidate = d / "sample_metadata.csv"
        if candidate.exists():
            try:
                df = pd.read_csv(candidate)
                df.columns = [c.strip().lower() for c in df.columns]
                if 'sample' not in df.columns:
                    logging.getLogger(__name__).warning(
                        f"sample_metadata.csv found at {candidate} but has no 'sample' column — ignoring."
                    )
                    return pd.DataFrame(columns=['sample', 'genus', 'isolation_source'])
                logging.getLogger(__name__).info(
                    f"Loaded sample metadata from {candidate} ({len(df)} rows)"
                )
                return df
            except Exception as e:
                logging.getLogger(__name__).warning(f"Could not load sample_metadata.csv: {e}")
    return pd.DataFrame(columns=['sample', 'genus', 'isolation_source'])


def _create_spi_summary_chart(all_samples_data: List[Dict],
                              sample_meta: pd.DataFrame) -> str:
    """Create a horizontal stacked bar chart of SPI scores, one row per sample.

    The bar is split into four equal-weight segments that add up to the SPI:
        Identity   contribution = spi_identity * (1/4) * 100
        Coverage   contribution = spi_coverage * (1/4) * 100
        Bitscore   contribution = spi_bitscore * (1/4) * 100
        Function   contribution = spi_function * (1/4) * 100

    If sample_meta contains an 'isolation_source' column, a colour-coded marker
    is overlaid at the end of each bar to encode isolation source visually.
    If a 'genus' column is present, an optional genus label is added.
    """
    # Build per-sample rows
    rows = []
    for s in all_samples_data:
        st = s.get('stats', {})
        row = {
            'sample':      s['sample_name'],
            'spi':         st.get('spi', 0.0),
            'identity_c':  round(st.get('spi_identity', 0.0) * (1/4) * 100, 2),
            'coverage_c':  round(st.get('spi_coverage', 0.0) * (1/4) * 100, 2),
            'bitscore_c':  round(st.get('spi_bitscore', 0.0) * (1/4) * 100, 2),
            'function_c':  round(st.get('spi_function', 0.0) * (1/4) * 100, 2),
            'identity_pct':round(st.get('spi_identity', 0.0) * 100, 1),
            'coverage_pct':round(st.get('spi_coverage', 0.0) * 100, 1),
            'bitscore_pct':round(st.get('spi_bitscore', 0.0) * 100, 1),
            'function_pct':round(st.get('spi_function', 0.0) * 100, 1),
        }
        rows.append(row)

    df_spi = pd.DataFrame(rows).sort_values('spi', ascending=True)  # ascending for horizontal

    # Merge optional metadata
    has_source = False
    has_genus  = False
    if not sample_meta.empty:
        df_spi = df_spi.merge(sample_meta.rename(columns={'sample': 'sample'}),
                              on='sample', how='left')
        if 'isolation_source' in df_spi.columns:
            df_spi['isolation_source'] = df_spi['isolation_source'].fillna('Unknown')
            has_source = True
        if 'genus' in df_spi.columns:
            df_spi['genus'] = df_spi['genus'].fillna('Unknown')
            has_genus = True
    if not has_source:
        df_spi['isolation_source'] = 'Unknown'
    if not has_genus:
        df_spi['genus'] = 'Unknown'

    samples = df_spi['sample'].tolist()
    n = len(samples)
    height = max(420, n * 32 + 140)

    fig = go.Figure()

    # Stacked segments
    seg_defs = [
        ('identity_c',  'Identity score (×1/4)',   '#9b59b6'),
        ('coverage_c',  'Coverage score (×1/4)',   '#3498db'),
        ('bitscore_c',  'Bitscore score (×1/4)',   '#e67e22'),
        ('function_c',  'Function score (×1/4)',   '#2ecc71'),
    ]
    for col, label, colour in seg_defs:
        fig.add_trace(go.Bar(
            name=label,
            y=samples,
            x=df_spi[col].tolist(),
            orientation='h',
            marker_color=colour,
            opacity=0.88,
            hovertemplate='<b>%{y}</b><br>' + label + ': %{x:.1f}<extra></extra>',
        ))

    # Overlay SPI value as text at bar tip (invisible bar + text)
    fig.add_trace(go.Bar(
        name='SPI total',
        y=samples,
        x=[0.0] * n,
        orientation='h',
        showlegend=False,
        marker_color='rgba(0,0,0,0)',
        text=[f'  <b>{v:.1f}</b>' for v in df_spi['spi'].tolist()],
        textposition='outside',
        hoverinfo='skip',
        base=df_spi['spi'].tolist(),
    ))

    # Isolation-source markers if available
    if has_source:
        source_categories = sorted(df_spi['isolation_source'].unique())
        source_colours = [
            '#e74c3c','#e67e22','#f1c40f','#1abc9c',
            '#16a085','#2980b9','#8e44ad','#2c3e50','#95a5a6',
        ]
        colour_map = {s: source_colours[i % len(source_colours)]
                      for i, s in enumerate(source_categories)}
        for source in source_categories:
            mask = df_spi['isolation_source'] == source
            sub  = df_spi[mask]
            fig.add_trace(go.Scatter(
                name=f'Source: {source}',
                y=sub['sample'].tolist(),
                x=sub['spi'].tolist(),
                mode='markers',
                marker=dict(
                    symbol='diamond',
                    size=11,
                    color=colour_map[source],
                    line=dict(width=1.5, color='white'),
                ),
                hovertemplate=(
                    '<b>%{y}</b><br>'
                    'SPI: %{x:.1f}<br>'
                    f'Isolation source: {source}<extra></extra>'
                ),
            ))

    max_spi = max(df_spi['spi'].max(), 1)
    fig.update_layout(
        barmode='stack',
        title=dict(
            text=(
                'Stress Potential Index per genome'
                + (' — coloured by isolation source' if has_source else '')
            ),
            x=0.5, xanchor='center', font=dict(size=16),
        ),
        xaxis=dict(
            title='SPI (0–100)',
            range=[0, max_spi * 1.18],
            gridcolor='#eee',
        ),
        yaxis=dict(
            title='Genome / strain',
            automargin=True,
            tickfont=dict(size=11),
        ),
        height=height,
        legend=dict(orientation='h', yanchor='bottom', y=1.01, xanchor='left', x=0),
        plot_bgcolor='white',
        paper_bgcolor='white',
        margin=dict(l=10, r=60, t=100, b=40),
    )

    return pio.to_html(fig, full_html=False, include_plotlyjs=False)


def generate_summary_report(all_samples_data: List[Dict], df_meta: pd.DataFrame,
                           output_dir: str = "output/reports") -> str:
    """
    Generate a summary HTML report for all samples
    
    Args:
        all_samples_data: List of dicts with 'sample_name', 'df', 'stats' for each sample
        df_meta: Metadata DataFrame
        output_dir: Output directory
        
    Returns:
        str: Path to generated summary report
    """
    output_dir = Path(output_dir)
    output_file = output_dir / "summary.html"
    
    # Create comparative plots
    generator = BlastReportGenerator(output_dir=output_dir)
    
    # Load optional isolation-source / genus metadata
    sample_meta = _load_sample_metadata(str(output_dir))

    # 1. Aggregate statistics across all samples
    summary_stats = []
    for sample in all_samples_data:
        st = sample['stats']
        row = {
            'Sample':              sample['sample_name'],
            'SPI':                 f"{st.get('spi', 0.0):.1f}",
            'SPI Identity (%)':    f"{st.get('spi_identity', 0.0)*100:.1f}",
            'SPI Coverage (%)':    f"{st.get('spi_coverage', 0.0)*100:.1f}",
            'SPI Bitscore (%)':    f"{st.get('spi_bitscore', 0.0)*100:.1f}",
            'SPI Function (%)':    f"{st.get('spi_function', 0.0)*100:.1f}",
            'Total Hits':          st['total_hits'],
            'Unique Query Genes':  st['unique_query_genes'],
            'Unique Stress Genes': st['unique_stress_genes'],
            'Stress Categories':   st['stress_categories'],
            'Avg Identity (%)':    f"{st['avg_identity']:.1f}",
            'Avg Coverage (%)':    f"{st['avg_coverage']:.1f}",
        }
        # Attach isolation source / genus from sample_metadata.csv if available
        if not sample_meta.empty:
            meta_row = sample_meta[sample_meta['sample'] == sample['sample_name']]
            if not meta_row.empty:
                if 'isolation_source' in meta_row.columns:
                    row['Isolation Source'] = meta_row.iloc[0]['isolation_source']
                if 'genus' in meta_row.columns:
                    row['Genus'] = meta_row.iloc[0]['genus']
        summary_stats.append(row)

    df_summary = pd.DataFrame(summary_stats)
    
    # Create sample overview bar chart with subplots - one per metric
    from plotly.subplots import make_subplots
    
    samples = df_summary['Sample'].tolist()
    
    metrics = [
        ('Total Hits', df_summary['Total Hits'].tolist(), 'rgb(55, 83, 109)'),
        ('Stress Categories', df_summary['Stress Categories'].tolist(), 'rgb(219, 64, 82)')
    ]
    
    fig_overview = make_subplots(
        rows=1,
        cols=2,
        subplot_titles=[m[0] for m in metrics],
        horizontal_spacing=0.15
    )
    
    for idx, (metric_name, values, color) in enumerate(metrics, 1):
        fig_overview.add_trace(
            go.Bar(
                x=samples,
                y=values,
                marker_color=color,
                showlegend=False,
                text=values,
                textposition='auto'
            ),
            row=1,
            col=idx
        )
        
        # Update y-axis title for each subplot
        fig_overview.update_yaxes(title_text='Count', row=1, col=idx)
        # Update x-axis for each subplot
        fig_overview.update_xaxes(title_text='Sample', row=1, col=idx)
    
    fig_overview.update_layout(
        title_text='Sample Overview Metrics',
        height=600,
        showlegend=False
    )
    
    overview_plot_html = pio.to_html(fig_overview, full_html=False, include_plotlyjs=False)
    
    # 2. Create comparative plots
    # Stress coverage comparison across samples
    stress_comparison_data = []
    for sample in all_samples_data:
        df = sample['df']
        if 'Stress' in df.columns:
            df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
            for stress in df_unique['Stress'].unique():
                stress_comparison_data.append({
                    'Sample': sample['sample_name'],
                    'Stress': stress,
                    'Count': len(df_unique[df_unique['Stress'] == stress])
                })
    
    df_stress_comp = pd.DataFrame(stress_comparison_data)
    
    # Create stress comparison with dropdown selector
    if not df_stress_comp.empty:
        # Get consistent sample order
        sample_order = df_summary['Sample'].tolist()
        stress_categories = sorted([s for s in df_stress_comp['Stress'].unique() if pd.notna(s)])
        
        # Create a figure with traces for each stress category
        fig_stress = go.Figure()
        
        for idx, stress in enumerate(stress_categories):
            # Create a dict for this stress with all samples (fill with 0 if missing)
            stress_dict = dict(zip(sample_order, [0] * len(sample_order)))
            stress_data = df_stress_comp[df_stress_comp['Stress'] == stress]
            for _, row in stress_data.iterrows():
                stress_dict[row['Sample']] = row['Count']
            
            fig_stress.add_trace(
                go.Bar(
                    name=stress,
                    x=sample_order,
                    y=[stress_dict[s] for s in sample_order],
                    text=[stress_dict[s] if stress_dict[s] > 0 else '' for s in sample_order],
                    textposition='auto',
                    marker_color=f'rgb({50 + idx * 30}, {100 + idx * 20}, {200 - idx * 20})',
                    visible=(idx == 0)  # Only first trace visible by default
                )
            )
        
        # Create dropdown menu buttons
        buttons = []
        for idx, stress in enumerate(stress_categories):
            visible = [False] * len(stress_categories)
            visible[idx] = True
            buttons.append(
                dict(
                    label=stress,
                    method='update',
                    args=[{'visible': visible},
                          {'title': f'Stress Category: {stress}'}]
                )
            )
        
        fig_stress.update_layout(
            title=f'Stress Category: {stress_categories[0]}',
            xaxis_title='Sample',
            yaxis_title='Number of Unique Genes',
            height=500,
            showlegend=False,
            updatemenus=[
                dict(
                    active=0,
                    buttons=buttons,
                    direction="down",
                    pad={"r": 10, "t": 10},
                    showactive=True,
                    x=0.01,
                    xanchor="left",
                    y=1.15,
                    yanchor="top"
                )
            ]
        )
    else:
        fig_stress = go.Figure()
        fig_stress.update_layout(title='No stress comparison data available')
    
    stress_plot_html = pio.to_html(fig_stress, full_html=False, include_plotlyjs=False)
    
    # 3. Create heatmap of samples vs stress categories with Z-score normalization
    if not df_stress_comp.empty:
        pivot = df_stress_comp.pivot(index='Sample', columns='Stress', values='Count').fillna(0)
        
        # Calculate Z-scores for better visualization (normalize per stress category)
        from scipy import stats
        z_scores = stats.zscore(pivot.values, axis=0, nan_policy='omit')
        
        # Create heatmap with Z-scores
        fig_heatmap = go.Figure(data=go.Heatmap(
            z=z_scores.tolist(),
            x=pivot.columns.tolist(),
            y=pivot.index.tolist(),
            colorscale='RdBu_r',  # Red-Blue diverging colorscale
            zmid=0,  # Center the colorscale at 0
            hovertemplate='<b>Sample:</b> %{y}<br><b>Stress:</b> %{x}<br><b>Z-score:</b> %{z:.2f}<br><b>Count:</b> %{customdata}<extra></extra>',
            customdata=pivot.values.tolist(),
            colorbar=dict(title='Z-score')
        ))
        
        fig_heatmap.update_layout(
            title='Sample vs Stress Category Heatmap (Z-score normalized)',
            xaxis_title='Stress Category',
            yaxis_title='Sample',
            height=max(400, len(pivot.index) * 50),
            xaxis={'tickangle': -45}
        )
        
        heatmap_html = pio.to_html(fig_heatmap, full_html=False, include_plotlyjs=False)
    else:
        heatmap_html = '<p>No data available for heatmap</p>'
    
    # 4. Create identity comparison boxplot (using best hits only)
    identity_data = []
    for sample in all_samples_data:
        # Use df (best hits per gene) for identity distribution, not df_genes (all hits)
        df = sample['df']
        if 'pident' in df.columns and 'sseqid' in df.columns and 'Stress' in df.columns:
            # Get unique best hits per stress gene
            df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
            for val in df_unique['pident'].dropna():
                identity_data.append({'Sample': sample['sample_name'], 'Identity': float(val)})
    
    df_identity = pd.DataFrame(identity_data)
    
    fig_identity = go.Figure()
    if not df_identity.empty:
        for sample in df_summary['Sample']:
            sample_data = df_identity[df_identity['Sample'] == sample]['Identity'].tolist()
            fig_identity.add_trace(go.Box(
                y=sample_data,
                name=sample,
                boxmean='sd'
            ))
        
        fig_identity.update_layout(
            title='Identity Distribution Across Samples',
            xaxis_title='Sample',
            yaxis_title='Percent Identity (%)',
            yaxis=dict(range=[0, 110]),
            height=500,
            showlegend=True
        )
    else:
        fig_identity.update_layout(
            title='Identity Distribution Across Samples (No Data Available)',
            xaxis_title='Sample',
            yaxis_title='Percent Identity (%)',
            height=500
        )
    
    identity_plot_html = pio.to_html(fig_identity, full_html=False, include_plotlyjs=False)
    
    # 5. Create gene overlap bubble plot
    bubble_plot_html, overlap_genes_dict = create_gene_overlap_bubble_plot(all_samples_data)

    # SPI summary chart (uses sample_meta loaded above)
    spi_chart_html = _create_spi_summary_chart(all_samples_data, sample_meta)

    # Prepare overlap gene details for interactive table
    overlap_table_data = {}
    for key, gene_list in overlap_genes_dict.items():
        # For each gene in the overlap, get details from metadata
        gene_details = []
        for gene_id in gene_list:
            # Find gene info in metadata
            gene_info = df_meta[df_meta['Name'] == gene_id]
            if not gene_info.empty:
                gene_row = gene_info.iloc[0]
                gene_details.append({
                    'Gene ID': gene_id,
                    'Gene': gene_row.get('Gene', 'Unknown'),
                    'Gene Function': gene_row.get('Gene Function', 'Unknown'),
                    'Stress': gene_row.get('Stress', 'Unknown'),
                    'Product Type': gene_row.get('Product type', gene_row.get('Product Type', 'Unknown'))
                })
            else:
                gene_details.append({
                    'Gene ID': gene_id,
                    'Gene': 'Unknown',
                    'Gene Function': 'Unknown',
                    'Stress': 'Unknown',
                    'Product Type': 'Unknown'
                })
        overlap_table_data[key] = gene_details
    
    # Prepare data for interactive tables
    # For stress comparison: group data by sample and stress (use unique genes only)
    stress_table_data = {}
    for sample in all_samples_data:
        df = sample['df']
        sample_name = sample['sample_name']
        if 'Stress' in df.columns:
            # Get unique genes only (best hit per stress gene)
            df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
            for stress in df_unique['Stress'].unique():
                key = f"{sample_name}|{stress}"
                stress_data = df_unique[df_unique['Stress'] == stress]
                cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
                if 'Gene Function' in df.columns:
                    cols.append('Gene Function')
                if 'Stress' in df.columns:
                    cols.append('Stress')
                available_cols = [c for c in cols if c in df.columns]
                stress_table_data[key] = generator._format_dataframe_for_table(stress_data[available_cols])
    
    # For heatmap: group data by sample and stress (use unique genes only)
    heatmap_table_data = stress_table_data.copy()
    
    # For identity: group data by sample (use unique best hits only)
    identity_table_data = {}
    for sample in all_samples_data:
        # Use df (best hits per gene) and get unique hits per stress gene
        df = sample['df']
        sample_name = sample['sample_name']
        if 'sseqid' in df.columns and 'Stress' in df.columns:
            df_unique = df.drop_duplicates(subset=['sseqid', 'Stress'])
            cols = ['qseqid', 'sseqid', 'pident', 'qcovs', 'evalue', 'bitscore']
            if 'Gene Function' in df.columns:
                cols.append('Gene Function')
            if 'Stress' in df.columns:
                cols.append('Stress')
            available_cols = [c for c in cols if c in df.columns]
            identity_table_data[sample_name] = generator._format_dataframe_for_table(df_unique[available_cols])
        else:
            identity_table_data[sample_name] = '<p>No data available</p>'
    
    # Generate HTML
    summary_table_html = df_summary.to_html(classes='display nowrap dataframe', table_id='summary-table', index=False, border=0)
    
    # Convert data to JSON
    stress_data_json = json.dumps(stress_table_data)
    heatmap_data_json = json.dumps(heatmap_table_data)
    identity_data_json = json.dumps(identity_table_data)
    overlap_data_json = json.dumps(overlap_table_data)
    
    # Prepare raw data for filtering (extract key columns from each sample)
    samples_raw_data = []
    for sample in all_samples_data:
        df = sample['df']
        sample_name = sample['sample_name']
        
        # Select columns that exist in this sample
        cols = ['qseqid', 'sseqid', 'pident', 'bitscore', 'qcovs', 'evalue', 'Stress']
        if 'Gene Function' in df.columns:
            cols.append('Gene Function')
        if 'Product type' in df.columns:
            cols.append('Product type')
        
        available_cols = [c for c in cols if c in df.columns]
        data_records = df[available_cols].to_dict('records')
        
        samples_raw_data.append({
            'sample_name': sample_name,
            'data': data_records
        })
    
    all_samples_raw_json = json.dumps(samples_raw_data)
    _db_fasta = Path('db/microSTRESSdb_named.fasta')
    db_version = datetime.fromtimestamp(_db_fasta.stat().st_mtime).strftime('%Y-%m-%d') if _db_fasta.exists() else '2025-04-29'

    # Logo loaded from online URL — no local file copy needed
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>blast2STRESS Summary Report</title>
    
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <link rel="stylesheet" type="text/css" href="https://cdn.datatables.net/1.11.5/css/jquery.dataTables.css">
    <script type="text/javascript" charset="utf8" src="https://code.jquery.com/jquery-3.6.0.min.js"></script>
    <script type="text/javascript" charset="utf8" src="https://cdn.datatables.net/1.11.5/js/jquery.dataTables.js"></script>
    
    <style>
        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            margin: 0;
            padding: 0;
            background-color: #f5f5f5;
        }}
        .main-wrapper {{
            display: flex;
            min-height: 100vh;
        }}
        .container {{
            flex: 1;
            margin-left: 320px;
            max-width: 1400px;
            margin-right: auto;
            background-color: white;
            padding: 40px;
            box-shadow: -2px 0 10px rgba(0,0,0,0.05);
        }}
        h1 {{
            color: #2c3e50;
            text-align: center;
            padding-bottom: 10px;
            margin-bottom: 0;
        }}
        .title-underline {{
            border-bottom: 3px solid #3498db;
            margin: 10px auto 30px auto;
            width: 100%;
        }}
        .tab {{
            overflow: hidden;
            border-bottom: 2px solid #3498db;
            background-color: #ecf0f1;
            border-radius: 10px 10px 0 0;
            display: flex;
            justify-content: center;
            flex-wrap: wrap;
        }}
        .tab button {{
            background-color: inherit;
            border: none;
            outline: none;
            cursor: pointer;
            padding: 14px 20px;
            transition: 0.3s;
            font-size: 16px;
            font-weight: 500;
            border-radius: 10px 10px 0 0;
        }}
        .tab button:hover {{
            background-color: #bdc3c7;
        }}
        .tab button.active {{
            background-color: #3498db;
            color: white;
        }}
        .tabcontent {{
            display: none;
            padding: 20px;
            border: 1px solid #3498db;
            border-top: none;
            background-color: white;
            min-height: 500px;
        }}
        .tabcontent.active {{
            display: block;
        }}
        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 15px;
            margin-bottom: 20px;
        }}
        .stat-card {{
            background: linear-gradient(135deg, #3498db, #2980b9);
            color: white;
            padding: 15px;
            border-radius: 8px;
            text-align: center;
        }}
        .stat-value {{
            font-size: 24px;
            font-weight: bold;
            margin-bottom: 5px;
        }}
        .stat-label {{
            font-size: 14px;
            opacity: 0.9;
        }}
        .dataframe {{
            font-size: 12px;
            width: 100% !important;
        }}
        .dataframe thead th {{
            background-color: #3498db;
            color: white;
            padding: 10px;
            text-align: left;
            font-weight: bold;
            border: 1px solid #2980b9;
        }}
        .dataframe tbody td {{
            padding: 8px;
            border: 1px solid #ddd;
            text-align: left;
        }}
        .dataframe tbody tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        .dataframe tbody tr:hover {{
            background-color: #e8f4f8;
        }}
        .plot-container {{
            margin-bottom: 30px;
        }}
        .timestamp {{
            text-align: center;
            color: #7f8c8d;
            font-style: italic;
            margin-top: 20px;
        }}
        .header-container {{
            display: flex;
            justify-content: center;
            align-items: center;
            margin-bottom: 10px;
            position: relative;
        }}
        .header-text {{
            text-align: center;
            flex: 1;
        }}
        .header-logo {{
            position: absolute;
            right: 20px;
            height: 80px;
        }}
        .footer-logo {{
            text-align: center;
            margin-top: 40px;
            margin-bottom: 20px;
        }}
        .footer-logo img {{
            height: 60px;
            opacity: 0.8;
        }}
        .filter-panel {{
            position: fixed;
            left: 0;
            top: 0;
            width: 300px;
            height: 100vh;
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            padding: 20px;
            box-shadow: 2px 0 10px rgba(0,0,0,0.1);
            overflow-y: auto;
            z-index: 1000;
        }}
        .filter-panel::-webkit-scrollbar {{
            width: 8px;
        }}
        .filter-panel::-webkit-scrollbar-track {{
            background: rgba(255, 255, 255, 0.1);
        }}
        .filter-panel::-webkit-scrollbar-thumb {{
            background: rgba(255, 255, 255, 0.3);
            border-radius: 4px;
        }}
        .filter-panel::-webkit-scrollbar-thumb:hover {{
            background: rgba(255, 255, 255, 0.5);
        }}
        .filter-panel h3 {{
            color: white;
            margin-top: 0;
            margin-bottom: 20px;
            font-size: 16px;
            line-height: 1.4;
        }}
        .filter-controls {{
            display: flex;
            flex-direction: column;
            gap: 25px;
        }}
        .filter-control {{
            background: rgba(255, 255, 255, 0.95);
            padding: 15px;
            border-radius: 8px;
            display: flex;
            flex-direction: column;
            align-items: stretch;
        }}
        .filter-control label {{
            display: flex;
            justify-content: space-between;
            align-items: center;
            font-weight: bold;
            color: #2c3e50;
            margin-bottom: 10px;
            font-size: 13px;
        }}
        .filter-control input[type="range"] {{
            width: 100%;
            margin-top: 8px;
            margin-bottom: 8px;
        }}
        .filter-control input[type="number"] {{
            width: 100%;
            padding: 10px;
            border: 2px solid #3498db;
            border-radius: 4px;
            font-size: 14px;
            font-weight: bold;
            text-align: center;
            margin-top: 5px;
            box-sizing: border-box;
        }}
        .filter-control input[type="number"]:focus {{
            outline: none;
            border-color: #2980b9;
            box-shadow: 0 0 5px rgba(52, 152, 219, 0.5);
        }}
        .filter-value {{
            display: inline-block;
            background: #3498db;
            color: white;
            padding: 4px 12px;
            border-radius: 4px;
            font-weight: bold;
            margin-left: 8px;
            min-width: 50px;
            text-align: center;
            font-size: 12px;
        }}
        .filter-reset {{
            background: #e74c3c;
            color: white;
            border: none;
            padding: 12px 20px;
            border-radius: 6px;
            cursor: pointer;
            font-size: 13px;
            font-weight: bold;
            transition: background 0.3s;
            width: 100%;
            margin-top: 10px;
        }}
        .filter-reset:hover {{
            background: #c0392b;
        }}
        .filter-info {{
            background: rgba(255, 255, 255, 0.95);
            padding: 12px;
            border-radius: 6px;
            color: #2c3e50;
            font-size: 12px;
            margin-top: 20px;
            line-height: 1.6;
        }}
        .filter-info strong {{
            color: #3498db;
        }}
        .sample-links {{
            display: grid;
            grid-template-columns: repeat(auto-fill, minmax(200px, 1fr));
            gap: 15px;
            margin-top: 20px;
        }}
        .sample-link-card {{
            padding: 15px;
            background: #ecf0f1;
            border-radius: 8px;
            text-align: center;
            transition: all 0.3s;
            cursor: pointer;
        }}
        .sample-link-card:hover {{
            background: #3498db;
            color: white;
            transform: translateY(-2px);
            box-shadow: 0 4px 8px rgba(0,0,0,0.2);
        }}
        .sample-link-card a {{
            text-decoration: none;
            color: inherit;
            font-weight: 500;
        }}
        /* Interactive table styling */
        .interactive-table {{
            margin-top: 20px;
            overflow-x: auto;
            max-width: 100%;
        }}
        .interactive-table table {{
            width: 100%;
            border-collapse: collapse;
            font-size: 12px;
            background-color: white;
            table-layout: fixed;
        }}
        .interactive-table th {{
            background-color: #3498db;
            color: white;
            padding: 10px;
            text-align: left;
            font-weight: bold;
            border: 1px solid #2980b9;
            position: sticky;
            top: 0;
        }}
        .interactive-table td {{
            padding: 8px;
            border: 1px solid #ddd;
            text-align: left;
            max-width: 300px;
            overflow: hidden;
            text-overflow: ellipsis;
            white-space: nowrap;
        }}
        .interactive-table td:hover {{
            overflow: visible;
            white-space: normal;
            word-wrap: break-word;
        }}
        .interactive-table tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        .interactive-table tr:hover {{
            background-color: #e8f4f8;
        }}
        .interactive-table h4 {{
            margin-top: 0;
            margin-bottom: 10px;
            color: #2c3e50;
        }}
        .filter-panel {{
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            padding: 20px;
            border-radius: 10px;
            margin-bottom: 20px;
            box-shadow: 0 4px 6px rgba(0,0,0,0.1);
        }}
        .filter-panel h3 {{
            color: white;
            margin-top: 0;
            margin-bottom: 15px;
            font-size: 18px;
        }}
        .filter-controls {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
            gap: 20px;
        }}
        .filter-control {{
            background: rgba(255, 255, 255, 0.95);
            padding: 15px;
            border-radius: 8px;
        }}
        .filter-control label {{
            display: block;
            font-weight: bold;
            color: #2c3e50;
            margin-bottom: 8px;
            font-size: 14px;
        }}
        .filter-control input[type="range"] {{
            width: 100%;
            margin-top: 5px;
        }}
        .filter-value {{
            display: inline-block;
            background: #3498db;
            color: white;
            padding: 4px 12px;
            border-radius: 4px;
            font-weight: bold;
            margin-left: 8px;
            min-width: 60px;
            text-align: center;
        }}
        .filter-reset {{
            background: #e74c3c;
            color: white;
            border: none;
            padding: 12px 24px;
            border-radius: 6px;
            cursor: pointer;
            font-size: 14px;
            font-weight: bold;
            transition: background 0.3s;
            margin-top: 10px;
        }}
        .filter-reset:hover {{
            background: #c0392b;
        }}
        .filter-info {{
            background: rgba(255, 255, 255, 0.95);
            padding: 12px;
            border-radius: 6px;
            color: #2c3e50;
            font-size: 13px;
            margin-top: 15px;
        }}
        .filter-info strong {{
            color: #3498db;
        }}
        .view-genes-btn {{
            background: #3498db;
            color: white;
            border: none;
            padding: 8px 16px;
            border-radius: 4px;
            cursor: pointer;
            font-weight: 500;
            transition: background 0.3s;
        }}
        .view-genes-btn:hover {{
            background: #2980b9;
        }}
        .gene-detail-table {{
            width: 100%;
            border-collapse: collapse;
            font-size: 12px;
            background-color: white;
            margin-top: 10px;
        }}
        .gene-detail-table th {{
            background-color: #e74c3c;
            color: white;
            padding: 10px;
            text-align: left;
            font-weight: bold;
            border: 1px solid #c0392b;
        }}
        .gene-detail-table td {{
            padding: 8px;
            border: 1px solid #ddd;
            text-align: left;
        }}
        .gene-detail-table tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        .gene-detail-table tr:hover {{
            background-color: #ffe8e8;
        }}
        #sampleOverviewTable {{
            margin-top: 20px;
        }}
        #sampleOverviewTable th {{
            background-color: #2c3e50 !important;
            color: white !important;
        }}
        #sampleOverviewTable tbody tr:hover {{
            background-color: #e8f4f8;
        }}
    </style>
</head>
<body>
    <div class="main-wrapper">
        <!-- Sticky Sidebar Filter Panel -->
        <div class="filter-panel">
            <h3>🔍 Dynamic BLAST Filters</h3>
            <p style="color: white; font-size: 12px; margin-top: -10px; margin-bottom: 20px; line-height: 1.4;">Adjust thresholds to filter all samples and visualizations in real-time</p>
            <div class="filter-controls">
                <div class="filter-control">
                    <label>
                        Identity (%)
                        <span class="filter-value" id="pidentValue">0</span>
                    </label>
                    <input type="range" id="pidentFilter" min="0" max="100" value="0" step="1">
                    <input type="number" id="pidentInput" min="0" max="100" value="0" placeholder="Enter value">
                </div>
                <div class="filter-control">
                    <label>
                        Bitscore
                        <span class="filter-value" id="bitscoreValue">0</span>
                    </label>
                    <input type="range" id="bitscoreFilter" min="0" max="500" value="0" step="10">
                    <input type="number" id="bitscoreInput" min="0" max="500" value="0" placeholder="Enter value">
                </div>
                <div class="filter-control">
                    <label>
                        Coverage (%)
                        <span class="filter-value" id="coverageValue">0</span>
                    </label>
                    <input type="range" id="coverageFilter" min="0" max="100" value="0" step="1">
                    <input type="number" id="coverageInput" min="0" max="100" value="0" placeholder="Enter value">
                </div>
            </div>
            <div class="filter-info">
                <strong>Filtered Results:</strong><br>
                <span id="filteredHitsCount">Loading...</span> / <span id="totalHitsCount">Loading...</span> hits
                <button class="filter-reset" onclick="resetFilters()">Reset Filters</button>
            </div>
        </div>
        
        <div class="container">
            <div class="header-container">
                <div class="header-text">
                    <h1>MicroStressDB Summary Report</h1>
                </div>
                <img src="https://carrionlab.com/wp-content/uploads/2021/05/final_logo-removebg.png" alt="Carrion Lab Logo" class="header-logo">
            </div>
            <div class="title-underline"></div>
        
        <div class="tab">
            <button class="tablinks active" onclick="openTab(event, 'Overview')" id="defaultOpen">Overview</button>
            <button class="tablinks" onclick="openTab(event, 'SPIScores')">&#127381; SPI Scores</button>
            <button class="tablinks" onclick="openTab(event, 'GeneOverlap')">Gene Overlap</button>
            <button class="tablinks" onclick="openTab(event, 'Identity')">Identity Distribution</button>
            <button class="tablinks" onclick="openTab(event, 'SampleLinks')">Individual Reports</button>
        </div>
        
        <div id="Overview" class="tabcontent active">
            <h3>Sample Overview - Total Hits per Sample</h3>
            <p>Total samples: <span id="totalSamplesCount">{len(all_samples_data)}</span> | 
               Filtered hits: <span id="filteredHitsCount">0</span> / <span id="totalHitsCount">0</span></p>
            <p><strong>Click on any bar</strong> to view the genes for that sample</p>
            
            <div class="plot-container" id="sampleOverviewPlot">
                <!-- Bar plot populated by JavaScript -->
            </div>
            
            <div id="sampleGenesTable" class="interactive-table" style="display: none; margin-top: 20px;">
                <h4>Genes in <span id="selectedSampleName"></span> (<span id="selectedSampleCount">0</span> hits):</h4>
                <button onclick="document.getElementById('sampleGenesTable').style.display='none'" style="float: right; margin-bottom: 10px;">Close</button>
                <div id="sampleGenesTableContent"></div>
            </div>
        </div>
        
        <div id="GeneOverlap" class="tabcontent">
            <h3>Gene Overlap Between Genomes</h3>
            <p>This bubble plot shows pairwise comparisons of shared stress genes between samples. 
            Bubble size indicates the number of shared genes, while color shows Jaccard similarity. 
            <b>Click on any bubble to see the list of shared genes.</b></p>
            <div class="plot-container" id="geneOverlapPlot">
                {bubble_plot_html}
            </div>
            <div id="geneOverlapTable" class="interactive-table" style="display: none;">
                <h4>Shared genes between selected samples:</h4>
                <div id="geneOverlapTableContent"></div>
            </div>
        </div>
        
        <div id="Identity" class="tabcontent">
            <h3>Identity Distribution Across Samples</h3>
            <div class="plot-container" id="identityPlot">
                {identity_plot_html}
            </div>
            <div id="identityTable" class="interactive-table" style="display: none;">
                <h4>All genes for selected sample:</h4>
                <div id="identityTableContent"></div>
            </div>
        </div>
        
        <div id="SampleLinks" class="tabcontent">
            <h3>Individual Sample Reports</h3>
            <p>Click on a sample below to view its detailed report:</p>
            <div class="sample-links">
                {''.join([f'<div class="sample-link-card"><a href="samples/{sample["sample_name"]}_report.html" target="_blank">📊 {sample["sample_name"]}</a></div>' for sample in all_samples_data])}
            </div>
        </div>

        <div id="SPIScores" class="tabcontent">
            <h3>Stress Potential Index — all genomes</h3>
            <p style="color:#555;max-width:820px;">
                The <strong>Stress Potential Index (SPI)</strong> is a composite score (0–100)
                computed as <em>SPI = (Identity + Coverage + Bitscore + Function) / 4 × 100</em>,
                where each of the four equal-weight components (¼ each) is:
                <em>Identity</em> – mean % alignment identity of the best BLAST hit per reference stress gene;
                <em>Coverage</em> – mean % query sequence coverage of the best BLAST hit per reference stress gene;
                <em>Bitscore</em> – mean bitscore of the best BLAST hit per reference gene, normalised to the highest bitscore observed;
                <em>Function</em> – fraction of stress pathways in the database where every required gene step has at least one BLAST hit.
                Bars are stacked to show each component’s contribution.
                Diamond markers (if shown) indicate isolation source from
                <code>sample_metadata.csv</code>.
            </p>
            <p style="font-size:0.85em;color:#888;">
                To colour by isolation source, place a <code>sample_metadata.csv</code> in your
                project folder with columns: <code>sample</code>, <code>genus</code>,
                <code>isolation_source</code>.
            </p>
            <div class="plot-container" id="spiChartPlot">
                {spi_chart_html}
            </div>
            <h4 style="margin-top:30px;">SPI Scores Table</h4>
            <div style="overflow-x:auto;">
                {df_summary[[ c for c in ['Sample','SPI','SPI Identity (%)','SPI Coverage (%)','SPI Bitscore (%)','SPI Function (%)','Stress Categories','Isolation Source','Genus'] if c in df_summary.columns ]].sort_values('SPI', ascending=False).to_html(classes='display nowrap dataframe', table_id='spi-table', index=False, border=0)}
            </div>
        </div>

        <div class="footer-logo">
            <img src="https://carrionlab.com/wp-content/uploads/2021/05/final_logo-removebg.png" alt="Carrion Lab Logo">
        </div>
        
            <div class="timestamp">
                Report generated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}<br>
                Database version: {db_version}
            </div>
        </div>
    </div>
    
    <script>
        function openTab(evt, tabName) {{
            var i, tabcontent, tablinks;
            tabcontent = document.getElementsByClassName("tabcontent");
            for (i = 0; i < tabcontent.length; i++) {{
                tabcontent[i].classList.remove("active");
            }}
            tablinks = document.getElementsByClassName("tablinks");
            for (i = 0; i < tablinks.length; i++) {{
                tablinks[i].classList.remove("active");
            }}
            document.getElementById(tabName).classList.add("active");
            // Find the matching tab button by onclick attribute and activate it
            var matched = false;
            for (var j = 0; j < tablinks.length; j++) {{
                if ((tablinks[j].getAttribute('onclick') || '').indexOf("'" + tabName + "'") !== -1) {{
                    tablinks[j].classList.add("active");
                    matched = true;
                    break;
                }}
            }}
            if (!matched) {{ evt.currentTarget.classList.add("active"); }}
            
            // Resize all Plotly plots in the newly opened tab
            setTimeout(function() {{
                var plotDivs = document.getElementById(tabName).getElementsByClassName('plotly-graph-div');
                for (var j = 0; j < plotDivs.length; j++) {{
                    Plotly.Plots.resize(plotDivs[j]);
                }}
            }}, 100);
        }}
        
        // Data for interactive tables
        var plotData = {{
            stressComparison: {stress_data_json},
            heatmap: {heatmap_data_json},
            identity: {identity_data_json},
            geneOverlap: {overlap_data_json}
        }};
        
        // Raw data for all samples (for filtering)
        var allSamplesRawData = {all_samples_raw_json};
        var filteredSamplesData = JSON.parse(JSON.stringify(allSamplesRawData)); // Deep copy
        
        // Filter state
        var filterState = {{
            pident: 0,
            bitscore: 0,
            coverage: 0
        }};
        
        // Apply filters across all samples
        function applyFilters() {{
            console.log('applyFilters called with filterState:', filterState);
            var totalHits = 0;
            var filteredHits = 0;
            
            allSamplesRawData.forEach(function(sample, idx) {{
                totalHits += sample.data.length;
                
                var filtered = sample.data.filter(function(row) {{
                    var pident = parseFloat(row.pident) || 0;
                    var bitscore = parseFloat(row.bitscore) || 0;
                    var coverage = parseFloat(row.qcovs) || 0;
                    
                    return pident >= filterState.pident &&
                           bitscore >= filterState.bitscore &&
                           coverage >= filterState.coverage;
                }});
                
                filteredSamplesData[idx].data = filtered;
                filteredHits += filtered.length;
            }});
            
            console.log('Total hits:', totalHits, 'Filtered hits:', filteredHits);
            
            // Update counts
            document.getElementById('filteredHitsCount').textContent = filteredHits;
            document.getElementById('totalHitsCount').textContent = totalHits;
            
            // Save to localStorage
            localStorage.setItem('microSTRESSdb_summary_filters', JSON.stringify(filterState));
            
            // Update all visualizations
            console.log('Calling updateAllSummaryVisualizations');
            updateAllSummaryVisualizations();
        }}
        
        // Reset filters
        function resetFilters() {{
            filterState = {{ pident: 0, bitscore: 0, coverage: 0 }};
            document.getElementById('pidentFilter').value = 0;
            document.getElementById('bitscoreFilter').value = 0;
            document.getElementById('coverageFilter').value = 0;
            document.getElementById('pidentInput').value = 0;
            document.getElementById('bitscoreInput').value = 0;
            document.getElementById('coverageInput').value = 0;
            document.getElementById('pidentValue').textContent = 0;
            document.getElementById('bitscoreValue').textContent = 0;
            document.getElementById('coverageValue').textContent = 0;
            applyFilters();
        }}
        

        
        // Update stat cards
        function updateStatCards() {{
            var totalHits = 0;
            var allStressGenes = new Set();
            var allStressCategories = new Set();
            
            filteredSamplesData.forEach(function(sample) {{
                totalHits += sample.data.length;
                sample.data.forEach(function(row) {{
                    if (row.sseqid) allStressGenes.add(row.sseqid);
                    if (row.Stress) allStressCategories.add(row.Stress);
                }});
            }});
            
            document.getElementById('totalHitsCard').textContent = totalHits;
            document.getElementById('uniqueStressGenesCard').textContent = allStressGenes.size;
            document.getElementById('stressCategoriesCard').textContent = allStressCategories.size;
        }}
        
        // Update all summary visualizations
        function updateAllSummaryVisualizations() {{
            console.log('=== updateAllSummaryVisualizations START ===');
            updateSampleOverviewBarPlot();
            updateSummaryIdentity();
            updateGeneOverlap();
            console.log('=== updateAllSummaryVisualizations END ===');
        }}
        
        // Update sample overview bar plot
        function updateSampleOverviewBarPlot() {{
            console.log('Updating sample overview bar plot...');
            
            var samples = [];
            var hitCounts = [];
            var colors = [];
            
            filteredSamplesData.forEach(function(sample) {{
                samples.push(sample.sample_name);
                hitCounts.push(sample.data.length);
                colors.push('rgb(52, 152, 219)'); // Use blue for all bars
            }});
            
            var data = [{{
                x: samples,
                y: hitCounts,
                type: 'bar',
                marker: {{
                    color: colors,
                    line: {{
                        color: "rgb(8,48,107)",
                        width: 1.5
                    }}
                }},
                text: samples.map(function(name, i) {{ return name + ' (' + hitCounts[i] + ')'; }}),
                textposition: 'outside',
                hovertemplate: '<b>%{{x}}</b><br>Total Hits: %{{y}}<extra></extra>'
            }}];
            
            var layout = {{
                title: 'Total Hits per Sample (Filtered)',
                xaxis: {{
                    title: 'Sample',
                    tickangle: -45
                }},
                yaxis: {{
                    title: 'Number of Hits'
                }},
                height: 600,
                showlegend: false,
                hovermode: 'closest'
            }};
            
            var plotDiv = document.getElementById('sampleOverviewPlot');
            Plotly.newPlot(plotDiv, data, layout).then(function() {{
                // Attach click handler
                plotDiv.on('plotly_click', function(eventData) {{
                    var sampleName = eventData.points[0].x;
                    showSampleGenes(sampleName);
                }});
                console.log('Sample overview bar plot updated with', filteredSamplesData.length, 'samples');
            }});
        }}
        
        // Show genes for a specific sample
        function showSampleGenes(sampleName) {{
            var sample = filteredSamplesData.find(function(s) {{ return s.sample_name === sampleName; }});
            if (!sample) return;
            
            document.getElementById('selectedSampleName').textContent = sampleName;
            document.getElementById('selectedSampleCount').textContent = sample.data.length;
            document.getElementById('sampleGenesTableContent').innerHTML = createDataTable(sample.data);
            document.getElementById('sampleGenesTable').style.display = 'block';
            
            // Scroll to the table
            document.getElementById('sampleGenesTable').scrollIntoView({{ behavior: 'smooth', block: 'start' }});
        }}
        
        // Helper function to create a DataTable from data
        function createDataTable(data) {{
            if (!data || data.length === 0) {{
                return '<p>No genes found with current filters</p>';
            }}
            
            var html = '<table class="gene-detail-table"><thead><tr>';
            var cols = ['qseqid', 'sseqid', 'Stress', 'pident', 'length', 'bitscore', 'qcovs', 'stitle'];
            cols.forEach(function(col) {{
                html += '<th>' + col + '</th>';
            }});
            html += '</tr></thead><tbody>';
            
            data.forEach(function(row) {{
                html += '<tr>';
                cols.forEach(function(col) {{
                    var value = row[col];
                    if (col === 'pident' || col === 'qcovs') {{
                        value = value ? parseFloat(value).toFixed(2) : '';
                    }} else if (col === 'bitscore') {{
                        value = value ? parseFloat(value).toFixed(1) : '';
                    }}
                    html += '<td>' + (value !== null && value !== undefined ? value : '') + '</td>';
                }});
                html += '</tr>';
            }});
            html += '</tbody></table>';
            return html;
        }}
        
        // Update stress comparison plot
        function updateSummaryStressComparison() {{
            console.log('Updating stress comparison plot...');
            var stressCounts = {{}};
            var samples = [];
            
            filteredSamplesData.forEach(function(sample) {{
                samples.push(sample.sample_name);
                var sampleStress = {{}};
                
                sample.data.forEach(function(row) {{
                    var stress = row.Stress || 'Unknown';
                    sampleStress[stress] = (sampleStress[stress] || 0) + 1;
                    
                    if (!stressCounts[stress]) {{
                        stressCounts[stress] = {{}};
                    }}
                    stressCounts[stress][sample.sample_name] = sampleStress[stress];
                }});
            }});
            
            var traces = [];
            Object.keys(stressCounts).forEach(function(stress) {{
                var counts = samples.map(function(s) {{
                    return stressCounts[stress][s] || 0;
                }});
                
                traces.push({{
                    x: samples,
                    y: counts,
                    name: stress,
                    type: 'bar'
                }});
            }});
            
            var layout = {{
                title: 'Stress Category Distribution (Filtered)',
                barmode: 'stack',
                xaxis: {{ title: 'Sample', tickangle: -45 }},
                yaxis: {{ title: 'Number of Genes' }},
                showlegend: true
            }};
            
            var plotDiv = document.getElementById('stressComparisonPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                console.log('Updating plot with', traces.length, 'traces');
                Plotly.react(plotDiv, traces, layout).then(function() {{
                    console.log('Stress comparison plot updated successfully');
                    // Re-attach click handler after update
                    attachStressComparisonClickHandler();
                }});
            }} else {{
                console.error('Could not find stressComparisonPlot div');
            }}
        }}
        
        // Update gene overlap plot
        function updateGeneOverlap() {{
            // Gene overlap recalculation is complex, so just log for now
            console.log('Gene overlap visualization would need recalculation with filtered data');
        }}
        
        // Update heatmap with Z-score normalization
        function updateSummaryHeatmap() {{
            var samples = filteredSamplesData.map(function(s) {{ return s.sample_name; }});
            var stresses = new Set();
            var matrix = [];
            var countMatrix = [];
            
            filteredSamplesData.forEach(function(sample) {{
                var sampleCounts = {{}};
                sample.data.forEach(function(row) {{
                    var stress = row.Stress || 'Unknown';
                    stresses.add(stress);
                    sampleCounts[stress] = (sampleCounts[stress] || 0) + 1;
                }});
                
                var row = Array.from(stresses).map(function(s) {{
                    return sampleCounts[s] || 0;
                }});
                countMatrix.push(row);
            }});
            
            // Calculate Z-scores for each stress category (column-wise)
            var stressArray = Array.from(stresses);
            for (var i = 0; i < samples.length; i++) {{
                var zRow = [];
                for (var j = 0; j < stressArray.length; j++) {{
                    var col = countMatrix.map(function(row) {{ return row[j]; }});
                    var mean = col.reduce((a, b) => a + b, 0) / col.length;
                    var std = Math.sqrt(col.map(x => Math.pow(x - mean, 2)).reduce((a, b) => a + b) / col.length);
                    var zscore = std === 0 ? 0 : (countMatrix[i][j] - mean) / std;
                    zRow.push(zscore);
                }}
                matrix.push(zRow);
            }}
            
            var data = [{{
                z: matrix,
                x: stressArray,
                y: samples,
                type: 'heatmap',
                colorscale: 'Reds',
                customdata: countMatrix,
                hovertemplate: '<b>Sample:</b> %{{y}}<br><b>Stress:</b> %{{x}}<br><b>Z-score:</b> %{{z:.2f}}<br><b>Count:</b> %{{customdata}}<extra></extra>',
                colorbar: {{ title: 'Z-score' }}
            }}];
            
            var layout = {{
                title: 'Sample vs Stress Heatmap (Z-score normalized, Filtered)',
                xaxis: {{ title: 'Stress Category' }},
                yaxis: {{ title: 'Sample' }}
            }};
            
            var plotDiv = document.getElementById('heatmapPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, data, layout).then(function() {{
                    // Re-attach click handler after update
                    attachHeatmapClickHandler();
                }});
            }}
        }}
        
        // Update identity distribution
        function updateSummaryIdentity() {{
            var traces = [];
            
            filteredSamplesData.forEach(function(sample) {{
                var identities = sample.data.map(function(row) {{
                    return parseFloat(row.pident) || 0;
                }});
                
                if (identities.length > 0) {{
                    traces.push({{
                        y: identities,
                        name: sample.sample_name,
                        type: 'box',
                        boxmean: 'sd'
                    }});
                }}
            }});
            
            var layout = {{
                title: 'Identity Distribution (Filtered)',
                xaxis: {{ title: 'Sample' }},
                yaxis: {{ title: 'Percent Identity (%)' }}
            }};
            
            var plotDiv = document.getElementById('identityPlot').getElementsByClassName('plotly-graph-div')[0];
            if (plotDiv) {{
                Plotly.react(plotDiv, traces, layout).then(function() {{
                    attachIdentityClickHandler();  // Re-attach click handler after plot update
                }});
            }}
        }}
        
        // Update summary table
        function updateSummaryTable() {{
            // This would require rebuilding the entire summary table
            // For now, just log the update
            console.log('Summary table update with filtered data');
        }}
        
        // Update genus analysis plots with filtered data
        function updateGenusAnalysisPlots() {{
            // Check if genus analysis tab exists
            var genusTab = document.getElementById('GenusAnalysis');
            if (!genusTab) {{
                return; // Genus analysis not available
            }}
            
            // Recalculate statistics for individual samples plot
            var sample_names = [];
            var total_hits = [];
            var unique_stress_genes = [];
            var stress_categories = [];
            var avg_identity = [];
            
            filteredSamplesData.forEach(function(sample) {{
                sample_names.push(sample.sample_name);
                total_hits.push(sample.data.length);
                
                // Count unique stress genes
                var uniqueGenes = new Set();
                var stressSet = new Set();
                var identities = [];
                
                sample.data.forEach(function(row) {{
                    if (row.sseqid) uniqueGenes.add(row.sseqid);
                    if (row.Stress) stressSet.add(row.Stress);
                    if (row.pident) identities.push(parseFloat(row.pident));
                }});
                
                unique_stress_genes.push(uniqueGenes.size);
                stress_categories.push(stressSet.size);
                avg_identity.push(identities.length > 0 ? identities.reduce((a,b) => a+b, 0) / identities.length : 0);
            }});
            
            // Update individual samples overview plot if it exists
            var individualPlot = document.getElementById('individual_samples_plot');
            if (individualPlot) {{
                console.log('Updating genus analysis individual samples plot with filtered data');
                // The actual update would require recreating the subplot
                // For now, just log that filtering is active
            }}
            
            console.log('Genus analysis plots updated with', filteredSamplesData.reduce((sum, s) => sum + s.data.length, 0), 'total filtered hits');
        }}
        
        // Initialize filter event listeners - sync slider and number input
        document.getElementById('pidentFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.pident = value;
            document.getElementById('pidentValue').textContent = value;
            document.getElementById('pidentInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('pidentInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(100, parseFloat(e.target.value) || 0));
            filterState.pident = value;
            document.getElementById('pidentValue').textContent = value;
            document.getElementById('pidentFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        document.getElementById('bitscoreFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.bitscore = value;
            document.getElementById('bitscoreValue').textContent = value;
            document.getElementById('bitscoreInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('bitscoreInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(500, parseFloat(e.target.value) || 0));
            filterState.bitscore = value;
            document.getElementById('bitscoreValue').textContent = value;
            document.getElementById('bitscoreFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        document.getElementById('coverageFilter').addEventListener('input', function(e) {{
            var value = parseFloat(e.target.value);
            filterState.coverage = value;
            document.getElementById('coverageValue').textContent = value;
            document.getElementById('coverageInput').value = value;
            applyFilters();
        }});
        
        document.getElementById('coverageInput').addEventListener('input', function(e) {{
            var value = Math.max(0, Math.min(100, parseFloat(e.target.value) || 0));
            filterState.coverage = value;
            document.getElementById('coverageValue').textContent = value;
            document.getElementById('coverageFilter').value = value;
            e.target.value = value;
            applyFilters();
        }});
        
        // Load saved filters from localStorage on page load
        // Initialize immediately since script is at end of body
        var saved = localStorage.getItem('microSTRESSdb_summary_filters');
        if (saved) {{
            try {{
                filterState = JSON.parse(saved);
                document.getElementById('pidentFilter').value = filterState.pident;
                document.getElementById('bitscoreFilter').value = filterState.bitscore;
                document.getElementById('coverageFilter').value = filterState.coverage;
                document.getElementById('pidentInput').value = filterState.pident;
                document.getElementById('bitscoreInput').value = filterState.bitscore;
                document.getElementById('coverageInput').value = filterState.coverage;
                document.getElementById('pidentValue').textContent = filterState.pident;
                document.getElementById('bitscoreValue').textContent = filterState.bitscore;
                document.getElementById('coverageValue').textContent = filterState.coverage;
                applyFilters();
            }} catch(e) {{
                console.error('Error loading saved filters:', e);
            }}
        }} else {{
            // Initialize counts on first load
            var total = allSamplesRawData.reduce(function(sum, s) {{ return sum + s.data.length; }}, 0);
            document.getElementById('filteredHitsCount').textContent = total;
            document.getElementById('totalHitsCount').textContent = total;
            // Initialize the overview table
            updateSampleOverviewTable();
        }}
        
        // Helper function to create table HTML
        function createTable(data, title) {{
            if (!data || data.length === 0) {{
                return '<p>No data available</p>';
            }}
            
            // Generate unique table ID based on timestamp
            var tableId = 'summaryTable_' + Date.now();
            
            var html = '<h4>' + title + '</h4><table id="' + tableId + '" class="display"><thead><tr>';
            var cols = Object.keys(data[0]);
            cols.forEach(function(col) {{
                html += '<th>' + col + '</th>';
            }});
            html += '</tr></thead><tbody>';
            
            data.forEach(function(row) {{
                html += '<tr>';
                cols.forEach(function(col) {{
                    html += '<td>' + (row[col] !== null ? row[col] : '') + '</td>';
                }});
                html += '</tr>';
            }});
            html += '</tbody></table>';
            
            // Initialize DataTable after a short delay to ensure DOM is ready
            setTimeout(function() {{
                $('#' + tableId).DataTable({{
                    pageLength: 10,
                    order: [[2, 'desc']], // Sort by 3rd column descending by default
                    scrollX: true,
                    autoWidth: false
                }});
            }}, 100);
            
            return html;
        }}
        
        // Function to attach stress comparison click handler
        function attachStressComparisonClickHandler() {{
            var stressCompDiv = document.getElementById('stressComparisonPlot').getElementsByClassName('plotly-graph-div')[0];
            if (stressCompDiv) {{
                stressCompDiv.on('plotly_click', function(data) {{
                    var sample = data.points[0].x;
                    var stress = data.points[0].data.name;
                    
                    // Get filtered data for this sample and stress
                    var sampleData = filteredSamplesData.find(function(s) {{ return s.sample_name === sample; }});
                    if (sampleData) {{
                        var filteredRows = sampleData.data.filter(function(row) {{ return row.Stress === stress; }});
                        if (filteredRows.length > 0) {{
                            document.getElementById('stressComparisonTableContent').innerHTML = createTable(filteredRows, sample + ' - ' + stress);
                            document.getElementById('stressComparisonTable').style.display = 'block';
                        }}
                    }}
                }});
            }}
        }}
        
        // Initial attachment of stress comparison click handler
        attachStressComparisonClickHandler();
        
        // Function to attach heatmap click handler
        function attachHeatmapClickHandler() {{
            var heatmapDiv = document.getElementById('heatmapPlot').getElementsByClassName('plotly-graph-div')[0];
            if (heatmapDiv) {{
                heatmapDiv.on('plotly_click', function(data) {{
                    var sample = data.points[0].y;
                    var stress = data.points[0].x;
                    
                    // Get filtered data for this sample and stress
                    var sampleData = filteredSamplesData.find(function(s) {{ return s.sample_name === sample; }});
                    if (sampleData) {{
                        var filteredRows = sampleData.data.filter(function(row) {{ return row.Stress === stress; }});
                        if (filteredRows.length > 0) {{
                            document.getElementById('heatmapTableContent').innerHTML = createTable(filteredRows, sample + ' - ' + stress);
                            document.getElementById('heatmapTable').style.display = 'block';
                        }}
                    }}
                }});
            }}
        }}
        
        // Initial attachment of heatmap click handler
        attachHeatmapClickHandler();
        
        // Function to attach identity plot click handler
        function attachIdentityClickHandler() {{
            var identityDiv = document.getElementById('identityPlot').getElementsByClassName('plotly-graph-div')[0];
            if (identityDiv) {{
                identityDiv.on('plotly_click', function(data) {{
                    var sample = data.points[0].data.name;
                    
                    // Get filtered data for this sample
                    var sampleData = filteredSamplesData.find(function(s) {{ return s.sample_name === sample; }});
                    if (sampleData && sampleData.data.length > 0) {{
                        document.getElementById('identityTableContent').innerHTML = createTable(sampleData.data, sample + ' - All Genes (Filtered)');
                        document.getElementById('identityTable').style.display = 'block';
                    }}
                }});
            }}
        }}
        
        // Initial attachment of identity click handler
        attachIdentityClickHandler();
        
        // Add click handler for gene overlap bubble plot
        var overlapDiv = document.getElementById('geneOverlapPlot').getElementsByClassName('plotly-graph-div')[0];
        if (overlapDiv) {{
            overlapDiv.on('plotly_click', function(data) {{
                var point = data.points[0];
                var clickType, sample1, sample2, sample3, key, title;
                
                // Check if this is a clickable marker
                if (point.customdata && point.customdata.length >= 1) {{
                    clickType = point.customdata[0];
                    
                    if (clickType === 'all' && point.customdata.length >= 4) {{
                        // All 3 samples (3-way Venn)
                        sample1 = point.customdata[1];
                        sample2 = point.customdata[2];
                        sample3 = point.customdata[3];
                        key = 'all|' + sample1 + '|' + sample2 + '|' + sample3;
                        title = 'Genes in all 3 samples: <b>' + sample1 + '</b>, <b>' + sample2 + '</b>, <b>' + sample3 + '</b>';
                    }} else if (clickType === 'only' && point.customdata.length === 3) {{
                        // Only 2 samples (3-way Venn, pairwise overlap excluding third)
                        sample1 = point.customdata[1];
                        sample2 = point.customdata[2];
                        key = 'only|' + sample1 + '|' + sample2;
                        title = 'Genes in <b>' + sample1 + '</b> and <b>' + sample2 + '</b> only';
                    }} else if (clickType === 'only' && point.customdata.length === 2) {{
                        // Unique to one sample (3-way Venn)
                        sample1 = point.customdata[1];
                        key = 'only|' + sample1;
                        title = 'Genes unique to <b>' + sample1 + '</b>';
                    }} else if (clickType === 'shared' && point.customdata.length >= 3) {{
                        // Shared genes between two samples (2-sample Venn)
                        sample1 = point.customdata[1];
                        sample2 = point.customdata[2];
                        key = sample1 + '|' + sample2;
                        title = 'Shared genes between <b>' + sample1 + '</b> and <b>' + sample2 + '</b>';
                    }} else if (clickType === 'unique' && point.customdata.length >= 3) {{
                        // Unique genes to one sample (2-sample Venn)
                        sample1 = point.customdata[1];
                        sample2 = point.customdata[2];
                        key = 'unique|' + sample1 + '|' + sample2;
                        title = 'Genes unique to <b>' + sample1 + '</b>';
                    }} else {{
                        // Legacy support
                        sample1 = point.customdata[0];
                        sample2 = point.customdata[1];
                        key = sample1 + '|' + sample2;
                        title = 'Shared genes';
                    }}
                }} else {{
                    // Fallback for old matrix style
                    sample1 = point.x;
                    sample2 = point.y;
                    key = sample1 + '|' + sample2;
                    title = 'Shared genes';
                }}
                
                var tableData = plotData.geneOverlap[key];
                
                if (tableData && tableData.length > 0) {{
                    title += ' (' + tableData.length + ' genes)';
                    document.getElementById('geneOverlapTableContent').innerHTML = createTable(tableData, title);
                    document.getElementById('geneOverlapTable').style.display = 'block';
                    // Scroll to table
                    document.getElementById('geneOverlapTable').scrollIntoView({{ behavior: 'smooth', block: 'nearest' }});
                }} else {{
                    document.getElementById('geneOverlapTableContent').innerHTML = '<p>No genes found for this selection</p>';
                    document.getElementById('geneOverlapTable').style.display = 'block';
                }}
            }});
        }}
        
        $(document).ready(function() {{
            $('#summary-table').DataTable({{
                "pageLength": 25,
                "order": [[ 1, "desc" ]]
            }});
        }});
    </script>
    
    <script>
        $(document).ready(function() {{
            if ($('#genus-stats-table').length) {{
                $('#genus-stats-table').DataTable({{
                    "pageLength": 10,
                    "ordering": true
                }});
            }}
        }});
    </script>
</body>
</html>"""
    
    with open(output_file, 'w', encoding='utf-8') as f:
        f.write(html_content)
    
    return str(output_file)


def generate_all_reports(merged_dir: str = "output/tables/merged_tables",
                        metadata_file: str = "db/STRESSdb_table.xlsx",
                        output_dir: str = "output/reports",
                        stress_filter: Optional[List[str]] = None) -> List[str]:
    """
    Generate reports for all merged BLAST files
    
    Args:
        merged_dir (str): Directory containing merged BLAST files
        metadata_file (str): Path to metadata Excel file
        output_dir (str): Directory to save reports
        stress_filter (list|None): If set, only include genes matching these Stress categories
        
    Returns:
        List[str]: List of generated report file paths
    """
    # Set up logging
    logger = logging.getLogger(__name__)
    
    # Initialize paths
    merged_dir = Path(merged_dir)
    metadata_file = Path(metadata_file)
    output_dir = Path(output_dir)
    
    if not merged_dir.exists():
        raise FileNotFoundError(f"Merged directory not found: {merged_dir}")
    
    if not metadata_file.exists():
        raise FileNotFoundError(f"Metadata file not found: {metadata_file}")
    
    # Load metadata
    try:
        df_meta = pd.read_excel(metadata_file, header=1)
        df_meta['Name'] = df_meta['Name'].astype(str)
        logger.info(f"Loaded metadata with {len(df_meta)} entries")
    except Exception as e:
        raise Exception(f"Failed to load metadata: {str(e)}")
    
    # Initialize report generator
    generator = BlastReportGenerator(output_dir=output_dir, debug=True)
    
    # Find all merged files (now using *_blast.tsv since filtering is removed)
    merged_files = list(merged_dir.glob("*_blast.tsv"))
    if not merged_files:
        logger.warning(f"No merged files found in {merged_dir}")
        return []
    
    generated_reports = []
    all_samples_data = []
    
    # Generate reports for each file
    for merged_file in merged_files:
        try:
            sample_name = merged_file.stem.replace("_blast", "")
            logger.info(f"Processing {sample_name}...")
            
            # Read merged data
            df = pd.read_csv(merged_file, sep='\t')

            # Apply stress category filter if requested
            if stress_filter:
                if 'Stress' in df.columns:
                    df['Stress'] = df['Stress'].replace({'Nutrient': 'Nutrient limitation'})
                    stress_filter = ['Nutrient limitation' if c == 'Nutrient' else c for c in stress_filter]
                    df = df[df['Stress'].isin(stress_filter)].copy()
                    logger.info(f"  Stress filter {stress_filter}: {len(df)} rows retained")
                else:
                    logger.warning("  stress_filter requested but 'Stress' column not found — skipping filter")
            
            # Calculate statistics for summary
            stats = generator._calculate_summary_statistics(df, df_meta)
            
            # Process pathways for aggregated view
            df_processed = generator._process_pathways(df, df_meta)
            
            # Store both original and processed data for summary report
            all_samples_data.append({
                'sample_name': sample_name,
                'df': df_processed,  # Pathway-aggregated data for most plots
                'df_genes': df,      # Original gene-level data for identity distribution
                'stats': stats
            })
            
            # Generate report
            report_path = generator.generate_report(df, df_meta, sample_name)
            generated_reports.append(report_path)
            
        except Exception as e:
            logger.error(f"Failed to generate report for {merged_file.name}: {str(e)}")
            continue
    
    # Write SPI scores CSV — one row per sample, useful for downstream comparative analysis
    if all_samples_data:
        try:
            spi_rows = []
            for s in all_samples_data:
                st = s.get('stats', {})
                spi_rows.append({
                    'sample':             s['sample_name'],
                    'spi':                st.get('spi', 0.0),
                    'identity_score':     round(st.get('spi_identity', 0.0) * 100, 2),
                    'coverage_score':     round(st.get('spi_coverage', 0.0) * 100, 2),
                    'bitscore_score':     round(st.get('spi_bitscore', 0.0) * 100, 2),
                    'function_score':     round(st.get('spi_function', 0.0) * 100, 2),
                    'stress_categories':  st.get('stress_categories', 0),
                    'total_hits':         st.get('total_hits', 0),
                    'avg_identity':       round(st.get('avg_identity', 0.0), 2),
                    'max_stress_coverage': round(st.get('max_stress_coverage', 0.0), 2),
                })
            spi_df = pd.DataFrame(spi_rows).sort_values('spi', ascending=False)
            spi_csv = Path(output_dir).parent / 'tables' / 'spi_scores.csv'
            spi_csv.parent.mkdir(parents=True, exist_ok=True)
            spi_df.to_csv(spi_csv, index=False)
            logger.info(f"SPI scores written to {spi_csv}")
        except Exception as e:
            logger.warning(f"Could not write SPI scores CSV (non-critical): {e}")

    # Generate summary report if we have data
    if all_samples_data:
        try:
            logger.info("Generating summary report...")
            summary_path = generate_summary_report(all_samples_data, df_meta, output_dir)
            logger.info(f"Summary report saved: {summary_path}")
            
            # Add genus-stratified analysis to address phylogenetic bias
            try:
                from genus_analysis import enhance_summary_with_taxonomy
                logger.info("Adding genus-stratified analysis...")
                enhance_summary_with_taxonomy(all_samples_data, df_meta, output_dir)
                logger.info("Genus-stratified analysis added successfully")
            except Exception as e:
                logger.warning(f"Failed to add genus analysis (non-critical): {str(e)}")
                
        except Exception as e:
            logger.error(f"Failed to generate summary report: {str(e)}")
    
    logger.info(f"Generated {len(generated_reports)} reports")
    return generated_reports


# Backward compatibility functions
def generate_report(df: pd.DataFrame, df_meta: pd.DataFrame, sample_name: str) -> str:
    """
    Backward compatibility function for existing code
    
    Args:
        df (pd.DataFrame): Merged BLAST results
        df_meta (pd.DataFrame): Metadata DataFrame
        sample_name (str): Sample name
        
    Returns:
        str: Path to generated report
    """
    generator = BlastReportGenerator(debug=True)
    return generator.generate_report(df, df_meta, sample_name)


if __name__ == "__main__":
    import numpy as np
    
    # Set up logging for standalone usage
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s'
    )
    
    try:
        # Generate all reports
        reports = generate_all_reports()
        print(f"Successfully generated {len(reports)} reports")
        
    except Exception as e:
        print(f"Error generating reports: {str(e)}")
        exit(1)