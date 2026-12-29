#!/usr/bin/env python3
"""
blast2STRESS — screens bacterial proteomes against the microSTRESSdb stress-gene database.

Usage:
    python blast2STRESS.py -i input/ -t 4
"""

import os
import sys
import argparse
import logging
import subprocess
import pandas as pd
import shutil
from pathlib import Path
from datetime import datetime
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

from utils.Script_retrive_Sequences import (
    Download_Stress_Table, Check_Already_Downloaded_Sequences, Download_sequences, get_excel_version
)
from utils.config_manager import BlastConfig
from generate_reports import generate_report

VERSION = "1.0.0"

# E-value limit of the BLAST search itself. The -m presets filter the hits afterwards.
SEARCH_EVALUE = 10

FILTER_MODES = ('relaxed', 'moderate', 'strict')


def normalize_mode(mode):
    """Accept the former spelling 'moderated' for 'moderate'."""
    return 'moderate' if mode == 'moderated' else mode


def accession_names(accession):
    """The accession as written and without its version suffix.

    NCBI may add a version to the accession in the stress table
    (WP_212625438 -> WP_212625438.1).
    """
    return {accession, accession.rsplit('.', 1)[0]}


def describe_filter(mode):
    """Human-readable description of the filter set applied by -m."""
    if mode is None:
        return f"none (all BLAST hits, evalue <= {SEARCH_EVALUE})"
    preset = getattr(BlastConfig(), mode)
    return f"{mode} (pident >= {preset.pident:g}, bitscore >= {preset.bitscore:g}, qcovs >= {preset.qcovs:g})"


class MicroStressDBError(Exception):
    pass


def process_blast_files(tables_dir, metadata_file):
    from utils.pathway_analysis import PathwayAnalyzer

    logger = logging.getLogger(__name__)
    tables_dir = Path(tables_dir)
    metadata_file = Path(metadata_file)

    logger.info(f"Loading metadata from {metadata_file}")
    try:
        df_meta = pd.read_excel(metadata_file, header=1)
        logger.info(f"Loaded {len(df_meta)} metadata entries")
        if 'Stress' in df_meta.columns:
            df_meta['Stress'] = df_meta['Stress'].replace({'Nutrient': 'Nutrient limitation'})
        if 'Name' in df_meta.columns:
            df_meta['Name'] = df_meta['Name'].astype(str).str.strip()
        df_meta['Name_stripped'] = df_meta['Name']
    except Exception as e:
        logger.error(f"Failed to load metadata: {str(e)}")
        return False

    try:
        pathway_analyzer = PathwayAnalyzer(df_meta)
        logger.info(f"Initialized pathway analyzer with {len(pathway_analyzer.pathway_structure)} pathways")
    except Exception as e:
        logger.warning(f"Could not initialize pathway analyzer: {str(e)}")
        pathway_analyzer = None

    merged_dir = tables_dir / "merged_tables"
    merged_dir.mkdir(parents=True, exist_ok=True)

    blast_files = list(tables_dir.glob("*_blast.tsv"))
    if not blast_files:
        logger.warning(f"No BLAST files found in {tables_dir}")
        return False

    unmatched_summary = {}

    for blast_file in blast_files:
        try:
            logger.info(f"Processing {blast_file.name}...")
            df_blast = pd.read_csv(blast_file, sep='\t')
            df_merged = pd.merge(df_blast, df_meta, left_on='sseqid', right_on='Name', how='left')

            unmatched_mask = df_merged['Name'].isna()
            if unmatched_mask.sum() > 0:
                logger.info(f"  Attempting fuzzy match for {unmatched_mask.sum()} unmatched entries...")
                for idx in df_merged[unmatched_mask].index:
                    sseqid = df_merged.at[idx, 'sseqid']
                    if '.' in str(sseqid):
                        base_id = sseqid.rsplit('.', 1)[0]
                        match = df_meta[df_meta['Name'] == base_id]
                        if len(match) > 0:
                            for col in df_meta.columns:
                                if col != 'Name_stripped':
                                    df_merged.at[idx, col] = match.iloc[0][col]

            if pathway_analyzer is not None:
                try:
                    unique_genes = df_merged['sseqid'].dropna().unique()
                    pathway_data = []
                    for gene in unique_genes:
                        pathway_info = pathway_analyzer.get_pathway_info(gene)
                        if pathway_info:
                            ortho_info = pathway_analyzer.get_orthologue_info(gene)
                            pathway_data.append({
                                'sseqid': gene,
                                'pathway_name': pathway_info['pathway'],
                                'pathway_step': pathway_info['gene_number'],
                                'pathway_total_steps': pathway_info['total_steps'],
                                'is_orthologue': ortho_info['has_orthologues'],
                                'orthologue_count': ortho_info['total_orthologues']
                            })
                    if pathway_data:
                        df_pathway_info = pd.DataFrame(pathway_data)
                        df_merged = df_merged.merge(df_pathway_info, on='sseqid', how='left')
                    else:
                        for col in ['pathway_name', 'pathway_step', 'pathway_total_steps']:
                            df_merged[col] = None
                        df_merged['is_orthologue'] = False
                        df_merged['orthologue_count'] = 0
                    logger.info(f"  -> Added pathway info for {df_merged['pathway_name'].notna().sum()} genes")
                except Exception as e:
                    logger.warning(f"  -> Could not add pathway information: {str(e)}")

            unmatched_summary[blast_file.name] = df_merged['Name'].isna().sum()
            logger.info(f"  -> {unmatched_summary[blast_file.name]}/{len(df_blast)} rows had no metadata match.")
            output_file = merged_dir / blast_file.name
            df_merged.to_csv(output_file, sep='\t', index=False)
            logger.info(f"  -> Saved: {blast_file.name}")

        except Exception as e:
            logger.error(f"Failed to process {blast_file.name}: {str(e)}")
            return False

    logger.info(f"Successfully processed {len(blast_files)} BLAST files")
    return True


class MicroStressDBAnalyzer:

    def __init__(self, input_dir, mode=None, threads=1, force_update=False,
                 domain_validate=False, stress_filter=None, exclude_stress=None):
        mode = normalize_mode(mode)
        self.input_dir = Path(input_dir)
        self.mode = mode
        self.threads = threads
        self.force_update = force_update
        self.domain_validate = domain_validate
        self.stress_filter = stress_filter
        self.exclude_stress = exclude_stress
        self.excluded_categories = []  # categories actually removed from the BLAST database
        self.blast_db_name = "microstress"
        self.blast_fasta_name = "microSTRESSdb_named.fasta"

        self.db_dir = Path("db")
        self.output_dir = Path("output")
        self.tables_dir = self.output_dir / "tables"
        self.cache_root = self.output_dir / "cache"
        self.reports_dir = self.output_dir / "reports"
        self.gbk_dir = self.output_dir / "gbk"

        for d in [self.db_dir, self.output_dir, self.tables_dir,
                  self.cache_root, self.reports_dir, self.gbk_dir]:
            d.mkdir(parents=True, exist_ok=True)

        self._setup_logging()

        if mode is not None and mode not in FILTER_MODES:
            raise MicroStressDBError(f"Invalid mode: {mode}. Must be one of {list(FILTER_MODES)}")

        self.logger.info(f"Initialized MicroStressDB | table filter: {describe_filter(mode)} | threads: {threads}")
        if domain_validate:
            self.logger.info("Domain validation enabled")

    @property
    def cache_dir(self):
        """Unfiltered BLAST results, kept separately for each BLAST database."""
        return self.cache_root / self.blast_db_name

    def _setup_logging(self):
        logs_dir = self.output_dir / "logs"
        logs_dir.mkdir(parents=True, exist_ok=True)
        log_file = logs_dir / f"MicroStressDB_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

        file_handler = logging.FileHandler(log_file, encoding='utf-8')
        stream_handler = logging.StreamHandler(sys.stdout)
        stream_handler.setStream(open(sys.stdout.fileno(), mode='w', encoding='utf-8', buffering=1, closefd=False))

        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[file_handler, stream_handler]
        )
        self.logger = logging.getLogger(__name__)

    def _validate_input_files(self):
        if not self.input_dir.exists():
            raise MicroStressDBError(f"Input directory does not exist: {self.input_dir}")

        fasta_files = list(self.input_dir.glob("*.fasta")) + list(self.input_dir.glob("*.faa"))
        if not fasta_files:
            raise MicroStressDBError(f"No FASTA files found in: {self.input_dir}")

        for f in fasta_files:
            self._check_protein_fasta(f)

        self.logger.info(f"Found {len(fasta_files)} protein FASTA files")
        return fasta_files

    def _check_protein_fasta(self, fasta_path):
        nucleotide_chars = set('ATGCNatgcn')
        sequences_checked = 0
        current_seq_chars = []
        try:
            with open(fasta_path, 'r', errors='replace') as fh:
                for line in fh:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith('>'):
                        if current_seq_chars:
                            seq = ''.join(current_seq_chars).upper()
                            if len(seq) >= 10:
                                nuc_frac = sum(1 for c in seq if c in nucleotide_chars) / len(seq)
                                if nuc_frac > 0.85:
                                    raise MicroStressDBError(
                                        f"'{fasta_path.name}' appears to be a nucleotide FASTA "
                                        f"({nuc_frac:.0%} nucleotide characters). Please provide protein sequences."
                                    )
                            sequences_checked += 1
                            if sequences_checked >= 10:
                                break
                            current_seq_chars = []
                    else:
                        current_seq_chars.append(line)
        except MicroStressDBError:
            raise
        except Exception as e:
            self.logger.warning(f"Could not validate sequence type for {fasta_path.name}: {e}")

    def setup_database(self):
        self.logger.info("Setting up stress gene database...")
        try:
            stress_table, db_was_updated = Download_Stress_Table(return_update_status=True)
            if stress_table.empty:
                raise MicroStressDBError("Failed to download stress gene table")

            self.logger.info(f"Downloaded stress table with {len(stress_table)} entries")

            if db_was_updated:
                self.logger.warning("=" * 80)
                self.logger.warning("DATABASE UPDATED - New version downloaded from server")
                self.logger.warning("All BLAST results will be regenerated with new database")
                self.logger.warning("=" * 80)

            existing_ids = Check_Already_Downloaded_Sequences()
            sequences_updated = False

            missing = self._missing_sequences(existing_ids, stress_table)
            fasta_exists = (self.db_dir / self.blast_fasta_name).exists()

            if self.force_update or db_was_updated or missing or not fasta_exists:
                self.logger.info("Downloading missing protein sequences...")
                Download_sequences(existing_ids, stress_table)
                sequences_updated = True
            else:
                self.logger.info("All sequences already downloaded")

            db_was_rebuilt = self._create_blast_database()

            if db_was_updated or sequences_updated or db_was_rebuilt:
                self.logger.info("Clearing old BLAST results due to database changes...")
                self._clear_old_blast_results()
                return True

            return False

        except Exception as e:
            raise MicroStressDBError(f"Database setup failed: {str(e)}")

    @staticmethod
    def _missing_sequences(existing_ids, stress_table):
        """Accessions in the stress table that have no downloaded sequence.

        Accessions can occur in several rows, so row counts cannot be compared.
        """
        available = {name for i in existing_ids for name in accession_names(i)}
        has_sequence = ~stress_table['Name'].isin(["No genome available", "?", "unknown"])
        if 'database' in stress_table.columns:
            has_sequence &= stress_table['database'] != "?"
        names = stress_table.loc[has_sequence, 'Name'].dropna().astype(str)
        return set(names) - available

    def _apply_stress_exclusion(self):
        if not self.exclude_stress:
            return
        import re
        try:
            df = pd.read_excel(self.db_dir / "STRESSdb_table.xlsx", header=1)
            df['Stress'] = df['Stress'].replace({'Nutrient': 'Nutrient limitation'})
            exclude = ['Nutrient limitation' if c == 'Nutrient' else c for c in self.exclude_stress]
            excluded_ids = set(df[df['Stress'].isin(exclude)]['Name'].dropna().tolist())
            if not excluded_ids:
                self.logger.warning(f"No sequences found for excluded categories: {self.exclude_stress}")
                return

            suffix = "_no_" + "_".join(re.sub(r'\W+', '', s) for s in self.exclude_stress)
            filtered_fasta = self.db_dir / f"microSTRESSdb{suffix}.fasta"
            original_fasta = self.db_dir / "microSTRESSdb_named.fasta"

            kept = skipped = 0
            with open(original_fasta) as fin, open(filtered_fasta, 'w') as fout:
                write = False
                for line in fin:
                    if line.startswith('>'):
                        acc = line[1:].split()[0]
                        write = excluded_ids.isdisjoint(accession_names(acc))
                        if write:
                            kept += 1
                        else:
                            skipped += 1
                    if write:
                        fout.write(line)

            self.blast_fasta_name = filtered_fasta.name
            self.blast_db_name = f"microstress{suffix}"
            self.excluded_categories = [c for c in exclude if (df['Stress'] == c).any()]
            self.logger.info(
                f"Stress exclusion ({self.exclude_stress}): {kept} kept, {skipped} excluded -> {self.blast_db_name}"
            )
        except Exception as e:
            raise MicroStressDBError(f"Failed to apply stress exclusion: {str(e)}")

    def _create_blast_database(self):
        fasta_db = self.db_dir / self.blast_fasta_name
        if not fasta_db.exists():
            raise MicroStressDBError(f"Database FASTA not found: {fasta_db}")

        db_files = [self.db_dir / f"{self.blast_db_name}.{ext}" for ext in ('phr', 'pin', 'psq')]

        needs_rebuild = self.force_update
        if all(f.exists() for f in db_files) and not needs_rebuild:
            if fasta_db.stat().st_mtime > min(f.stat().st_mtime for f in db_files):
                self.logger.info("FASTA newer than database, rebuilding...")
                needs_rebuild = True
            else:
                self.logger.info("BLAST database is up to date")
                return False

        if not needs_rebuild and all(f.exists() for f in db_files):
            return False

        for old_file in self.db_dir.glob(f"{self.blast_db_name}.*"):
            try:
                old_file.unlink()
            except Exception as e:
                self.logger.warning(f"Could not remove {old_file}: {e}")

        original_dir = os.getcwd()
        project_dir = Path(__file__).parent
        try:
            os.chdir(project_dir)
            result = subprocess.run([
                "makeblastdb",
                "-in", f"db/{self.blast_fasta_name}",
                "-dbtype", "prot",
                "-out", f"db/{self.blast_db_name}",
                "-title", "MicroSTRESSdb"
            ], capture_output=True, text=True)
            os.chdir(original_dir)

            if all(f.exists() for f in db_files):
                self.logger.info("BLAST database created successfully")
                return True
            else:
                raise MicroStressDBError(f"Database files not created. Error: {result.stderr}")
        except Exception as e:
            os.chdir(original_dir)
            raise MicroStressDBError(f"BLAST database creation failed: {str(e)}")

    def _clear_old_blast_results(self):
        for folder in (self.tables_dir, self.cache_root):
            for f in folder.rglob("*.tsv"):
                try:
                    f.unlink()
                except Exception as e:
                    self.logger.warning(f"Could not remove {f}: {e}")
        if self.reports_dir.exists():
            for f in self.reports_dir.rglob("*.html"):
                try:
                    f.unlink()
                except Exception as e:
                    self.logger.warning(f"Could not remove {f}: {e}")
        self.logger.info("Old results cleared")

    def run_blast_analysis(self, fasta_files):
        self.logger.info(f"Starting BLAST analysis with {self.threads} threads...")
        db_path = str(self.db_dir / self.blast_db_name)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        blast_jobs = []
        skipped = 0
        for fasta_file in fasta_files:
            output_file = self.cache_dir / f"{fasta_file.stem}_blast.tsv"
            if output_file.exists():
                skipped += 1
            else:
                blast_jobs.append((fasta_file, output_file, db_path))

        if skipped:
            self.logger.info(f"Skipping {skipped} samples with existing BLAST results.")

        if self.threads > 1:
            with ProcessPoolExecutor(max_workers=self.threads) as executor:
                futures = [executor.submit(self._run_single_blast, job) for job in blast_jobs]
                for future in as_completed(futures):
                    try:
                        self.logger.info(f"Completed BLAST for: {future.result()}")
                    except Exception as e:
                        self.logger.error(f"BLAST job failed: {str(e)}")
        else:
            for job in blast_jobs:
                try:
                    self.logger.info(f"Completed BLAST for: {self._run_single_blast(job)}")
                except Exception as e:
                    self.logger.error(f"BLAST job failed: {str(e)}")

    def _run_single_blast(self, job):
        fasta_file, output_file, db_path = job
        try:
            subprocess.run([
                "blastp",
                "-query", str(fasta_file),
                "-db", db_path,
                "-out", str(output_file),
                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs",
                "-evalue", str(SEARCH_EVALUE),
                "-max_target_seqs", "10",
                "-num_threads", "1"
            ], capture_output=True, text=True, check=True)
            if output_file.exists():
                df = pd.read_csv(output_file, sep='\t', names=[
                    'qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
                    'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'qcovs'
                ])
                df.to_csv(output_file, sep='\t', index=False)
            return fasta_file.name
        except subprocess.CalledProcessError as e:
            raise MicroStressDBError(f"BLAST failed for {fasta_file}: {e.stderr}")

    def process_results(self):
        self.logger.info("Processing BLAST results...")
        try:
            if not process_blast_files(self.cache_dir, self.db_dir / "STRESSdb_table.xlsx"):
                raise MicroStressDBError("Failed to merge BLAST results with metadata")
            self.logger.info("Merged BLAST results with metadata")
            self.merged_dir = self.cache_dir / "merged_tables"
            if self.domain_validate:
                self._apply_domain_validation()
            self._write_filtered_tables()
        except Exception as e:
            raise MicroStressDBError(f"Result processing failed: {str(e)}")

    def _table_header(self):
        """Comment lines that record how the output tables were made."""
        db_version = get_excel_version(self.db_dir / "STRESSdb_table.xlsx")
        db_version = " ".join(db_version.split()) if db_version else ""
        db_version = db_version.removeprefix("Version:").strip()
        if db_version.lower() in ("", "nan", "none"):
            db_version = "unknown"
        database = f"microSTRESSdb {db_version}"
        if self.excluded_categories:
            database += f"; excluded: {', '.join(self.excluded_categories)}"
        return (
            f"# software: blast2STRESS {VERSION}\n"
            f"# database: {database}\n"
            f"# filter: {describe_filter(self.mode)}\n"
        )

    def _write_filtered_tables(self):
        """Write the output tables from the cached hits, filtered by the selected mode.

        The cache stays unfiltered because the HTML reports have their own filters.
        """
        header = self._table_header()
        preset = getattr(BlastConfig(), self.mode) if self.mode else None
        self.logger.info(f"Writing tables | filter: {describe_filter(self.mode)}")

        for source_dir, target_dir in [(self.cache_dir, self.tables_dir),
                                       (self.merged_dir, self.tables_dir / "merged_tables")]:
            target_dir.mkdir(parents=True, exist_ok=True)
            for source in sorted(source_dir.glob("*_blast.tsv")):
                df = pd.read_csv(source, sep='\t', float_precision='round_trip')
                total = len(df)
                if preset:
                    # The HTML report rounds to 1 decimal before filtering, so do the same here
                    df = df[(df['pident'].round(1) >= preset.pident) &
                            (df['bitscore'].round(1) >= preset.bitscore) &
                            (df['qcovs'].round(1) >= preset.qcovs)]
                target = target_dir / source.name
                with open(target, 'w', encoding='utf-8', newline='') as fh:
                    fh.write(header)
                    df.to_csv(fh, sep='\t', index=False, lineterminator='\n')
                self.logger.info(f"  {target}: kept {len(df)}/{total} hits")

    def _apply_domain_validation(self):
        try:
            from domain_validator import DomainValidator, validate_merged_results
            df_meta = pd.read_excel(self.db_dir / "STRESSdb_table.xlsx", header=1)
            validator = DomainValidator()
            reference_domains = validator.build_reference_domains(df_meta, delay=0.5)
            genes_with_domains = sum(1 for d in reference_domains.values() if d)
            self.logger.info(f"Domain profiles: {genes_with_domains}/{len(reference_domains)} genes annotated")
            validated_dir = self.merged_dir / "validated"
            validate_merged_results(
                merged_dir=self.merged_dir,
                reference_domains=reference_domains,
                output_dir=validated_dir,
                domain_validate=True
            )
            self.merged_dir = validated_dir
            self.logger.info("Domain validation complete")
        except ImportError:
            raise MicroStressDBError("domain_validator module not found")
        except Exception as e:
            raise MicroStressDBError(f"Domain validation failed: {str(e)}")

    def generate_reports(self):
        self.logger.info("Generating reports...")
        try:
            from generate_reports import generate_all_reports
            report_paths = generate_all_reports(
                merged_dir=str(self.merged_dir),
                metadata_file=str(self.db_dir / "STRESSdb_table.xlsx"),
                output_dir=str(self.reports_dir),
                stress_filter=self.stress_filter
            )
            if not report_paths:
                raise MicroStressDBError("No reports were generated")
            self.logger.info(f"Generated {len(report_paths)} reports in {self.reports_dir}")
            for p in report_paths:
                self.logger.info(f"  {p}")
        except Exception as e:
            raise MicroStressDBError(f"Report generation failed: {str(e)}")

    def generate_genbank_files(self):
        for gbk_src in self.input_dir.glob("*.gbk"):
            gbk_dest = self.gbk_dir / gbk_src.name
            if not gbk_dest.exists():
                try:
                    shutil.copy2(gbk_src, gbk_dest)
                    self.logger.info(f"Copied: {gbk_src.name}")
                except Exception as e:
                    self.logger.warning(f"Could not copy {gbk_src.name}: {e}")

        fna_files = list(self.input_dir.glob("*.fna"))
        if not fna_files:
            return

        try:
            subprocess.run(['prokka', '--version'], capture_output=True, text=True)
        except FileNotFoundError:
            self.logger.warning("Prokka not found — skipping .fna annotation")
            self.logger.warning("Install with: conda install -c bioconda prokka")
            return

        for fna_file in fna_files:
            sample_name = fna_file.stem
            gbk_output = self.gbk_dir / f"{sample_name}.gbk"
            if gbk_output.exists():
                continue
            temp_dir = self.gbk_dir / f"prokka_{sample_name}"
            temp_dir.mkdir(exist_ok=True)
            try:
                result = subprocess.run(
                    ['prokka', '--outdir', str(temp_dir), '--prefix', sample_name,
                     '--force', '--quiet', str(fna_file)],
                    capture_output=True, text=True, timeout=300
                )
                prokka_gbk = temp_dir / f"{sample_name}.gbk"
                if result.returncode == 0 and prokka_gbk.exists():
                    shutil.copy2(prokka_gbk, gbk_output)
                    self.logger.info(f"Generated: {gbk_output}")
                else:
                    self.logger.error(f"Prokka failed for {sample_name}: {result.stderr}")
            except subprocess.TimeoutExpired:
                self.logger.error(f"Prokka timed out for {sample_name}")
            except Exception as e:
                self.logger.error(f"GenBank generation failed for {sample_name}: {e}")
            finally:
                shutil.rmtree(temp_dir, ignore_errors=True)

    def _run_setup_with_exclusion(self):
        result = self.setup_database()
        self._apply_stress_exclusion()
        if self.exclude_stress:
            self._create_blast_database()
        return result

    def run_complete_analysis(self):
        start_time = datetime.now()
        self.logger.info("Starting MicroStressDB analysis")
        try:
            fasta_files = self._validate_input_files()
            self._run_setup_with_exclusion()
            self.run_blast_analysis(fasta_files)
            self.generate_genbank_files()
            self.process_results()
            self.generate_reports()
            self.logger.info(f"Completed in {datetime.now() - start_time}")
            self.logger.info(f"Results: {self.output_dir}")
        except MicroStressDBError as e:
            self.logger.error(f"Analysis failed: {str(e)}")
            sys.exit(1)
        except Exception as e:
            self.logger.error(f"Unexpected error: {str(e)}")
            sys.exit(1)


def main():
    parser = argparse.ArgumentParser(
        description="blast2STRESS — scan bacterial proteomes for plant stress-alleviating genes",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
examples:
  python blast2STRESS.py -i input/ -t 4
  python blast2STRESS.py -i genomes/ -m strict -t 8 --force-update
  python blast2STRESS.py -i input/ --exclude-stress "Plant Hormone"
        """
    )
    parser.add_argument('-i', '--input', required=True,
                        help='Directory containing protein FASTA files (.faa / .fasta)')
    parser.add_argument('-m', '--mode', type=normalize_mode, choices=FILTER_MODES, default=None,
                        help='Filter for the TSV tables: ' + '; '.join(describe_filter(m) for m in FILTER_MODES)
                             + '. Default: no filter. HTML reports always contain all hits.')
    parser.add_argument('-t', '--threads', type=int, default=1,
                        help='BLAST threads (default: 1)')
    parser.add_argument('--force-update', action='store_true',
                        help='Force database re-download and rebuild')
    parser.add_argument('--domain-validate', action='store_true',
                        help='Enable domain-based validation of BLAST hits (slower)')
    parser.add_argument('--stress-filter', type=str, default=None,
                        help='Comma-separated stress categories to include in reports (default: all)')
    parser.add_argument('--exclude-stress', type=str, default=None,
                        help='Comma-separated stress categories to exclude from the BLAST database')
    parser.add_argument('--version', action='version', version=f'blast2STRESS {VERSION}')

    args = parser.parse_args()

    max_threads = mp.cpu_count()
    if args.threads > max_threads:
        print(f"Warning: {args.threads} threads requested but only {max_threads} available.")
        args.threads = max_threads

    stress_filter = [s.strip() for s in args.stress_filter.split(',') if s.strip()] if args.stress_filter else None
    exclude_stress = [s.strip() for s in args.exclude_stress.split(',') if s.strip()] if args.exclude_stress else None

    MicroStressDBAnalyzer(
        input_dir=args.input,
        mode=args.mode,
        threads=args.threads,
        force_update=args.force_update,
        domain_validate=args.domain_validate,
        stress_filter=stress_filter,
        exclude_stress=exclude_stress,
    ).run_complete_analysis()


if __name__ == "__main__":
    main()