import os
import pandas as pd
import warnings
from Bio import Entrez, SeqIO
import requests
import argparse
import subprocess
import shutil
import itertools
from datetime import datetime


# Global Settings
Entrez.email = "your_email@example.com"
output_fasta = "microSTRESSdb_named.fasta"
warnings.simplefilter("ignore")
db_dir = "db"
output = "output"
main_folder = ""
input_folder = ""
os.makedirs(db_dir, exist_ok=True)
local_excel_path = os.path.join(db_dir, "STRESSdb_table.xlsx")
# Permanent redirect URL — update the Redirection plugin target in WordPress when you
# upload a new file. This URL itself never changes.
STRESSDB_URL = "https://carrionlab.com/stressdb-table.xlsx"
stress_genes_folder = "db/stress_genes"
update = False  # Set to True only when forcing a complete re-download



def get_excel_version(path_or_url, is_url=False):
    """Extract version string from cell A1 of the Excel file."""
    try:
        if is_url:
            response = requests.get(path_or_url, timeout=30)
            response.raise_for_status()
            with open("temp_online_excel.xlsx", "wb") as temp:
                temp.write(response.content)
            version_cell = pd.read_excel("temp_online_excel.xlsx", header=None).iloc[0, 0]
            os.remove("temp_online_excel.xlsx")
        else:
            version_cell = pd.read_excel(path_or_url, header=None).iloc[0, 0]
        return str(version_cell).strip()
    except Exception as e:
        print(f"⚠️ Warning: Failed to read version info: {e}")
        return None

def download_excel_file(url, output_path):
    """Download the Excel file from a URL to a local path."""
    try:
        response = requests.get(url, timeout=60)
        response.raise_for_status()
        with open(output_path, "wb") as f:
            f.write(response.content)
        print(f"[OK] Excel file saved to {output_path}")
        update == True
        return True
    except Exception as e:
        print(f"[ERROR] Failed to download Excel file: {e}")
        return False

def Download_Stress_Table(return_update_status=False):
    """Main logic to download and load the STRESSdb table.
    
    Args:
        return_update_status: If True, returns (dataframe, was_updated) tuple
        
    Returns:
        DataFrame or tuple of (DataFrame, bool) if return_update_status=True
    """
    os.makedirs(db_dir, exist_ok=True)
    was_updated = False

    # Single permanent URL — the WordPress Redirection plugin routes this to the
    # current file. Update only the plugin target when uploading a new version.
    remote_excel_url = STRESSDB_URL
    
    if not remote_excel_url:
        print("⚠️ Warning: Failed to read version info: All database URLs returned errors")
        print(f"Local version: {get_excel_version(local_excel_path) if os.path.exists(local_excel_path) else 'None'}")
        print("Remote version: None")
        if not os.path.exists(local_excel_path):
            print("[ERROR] Could not find remote Excel URL and no local file exists.")
            if return_update_status:
                return pd.DataFrame(), False
            return pd.DataFrame()
        # Use local file
        print("[OK] Using local database file.")
        df = pd.read_excel(local_excel_path, header=1)
        if return_update_status:
            return df, False
        return df

    if os.path.exists(local_excel_path):
        local_version = get_excel_version(local_excel_path)
        remote_version = get_excel_version(remote_excel_url, is_url=True)
        print(f"Local version: {local_version}")
        print(f"Remote version: {remote_version}")

        if remote_version and local_version != remote_version:
            print("[UPDATE] Database updated! Downloading new version...")
            success = download_excel_file(remote_excel_url, local_excel_path)
            if not success:
                if return_update_status:
                    return pd.DataFrame(), False
                return pd.DataFrame()
            was_updated = True
            print("[UPDATE] New database downloaded - BLAST re-analysis required")
        else:
            print("[OK] Local database is up to date.")
    else:
        print("[DOWNLOAD] Local file not found. Downloading...")
        success = download_excel_file(remote_excel_url, local_excel_path)
        if not success:
            if return_update_status:
                return pd.DataFrame(), False
            return pd.DataFrame()
        was_updated = True

    # Load and return table (skip first row with version)
    try:
        table = pd.read_excel(local_excel_path, skiprows=1)
        if return_update_status:
            return table, was_updated
        return table
    except Exception as e:
        print(f"[ERROR] Failed to load Excel data: {e}")
        if return_update_status:
            return pd.DataFrame(), False
        return pd.DataFrame()
      
      
def Check_Already_Downloaded_Sequences(force_update=False):
    """Check existing downloaded sequences, optionally clearing them first for a full re-download"""
    if force_update:
        # If forcing update, delete all existing sequences
        if os.path.exists(stress_genes_folder):
            for filename in os.listdir(stress_genes_folder):
                file_path = os.path.join(stress_genes_folder, filename)
                try:
                    if os.path.isfile(file_path):
                        os.remove(file_path)
                        print(f"🗑️ Deleted: {filename}")
                except Exception as e:
                    print(f"[ERROR] Failed to delete {filename}: {e}")
        else:
            print(f"⚠️ The folder '{stress_genes_folder}' does not exist.")

    os.makedirs(stress_genes_folder, exist_ok=True)
    existing_ids = set()

    try:
        for filename in os.listdir(stress_genes_folder):
            if filename.endswith(".faa"):  # Only consider .faa files
                file_path = os.path.join(stress_genes_folder, filename)
                # Parse the existing FASTA file to extract IDs
                for record in SeqIO.parse(file_path, "fasta"):
                    existing_ids.add(record.id)
    except Exception as e:
        print(f"⚠️ Failed to read .faa files in folder: {e}")

    print(f"Existing IDs found: {len(existing_ids)}")
    return existing_ids
 
def Download_sequences(existing_ids, table):
    """Download missing sequences from the stress table.
    Also removes orphaned .faa files whose accessions are no longer in the table."""
    # Build set of accession IDs that are currently valid in the table
    valid_names = set(
        str(row.get('Name')) for _, row in table.iterrows()
        if row.get('database') != '?' and row.get('Name') not in ['No genome available', '?', 'unknown', None]
    )

    # Remove orphaned .faa files (present locally but removed from the table)
    if os.path.exists(stress_genes_folder):
        for filename in os.listdir(stress_genes_folder):
            if filename.endswith('.faa'):
                acc = filename[:-4]  # strip .faa
                if acc not in valid_names:
                    file_path = os.path.join(stress_genes_folder, filename)
                    try:
                        os.remove(file_path)
                        print(f"[CLEANUP] Removed orphaned sequence no longer in database: {filename}")
                    except Exception as e:
                        print(f"[WARNING] Could not remove orphaned file {filename}: {e}")

    codenames = []
    counter = 0
    not_exist_counter = 0
    # Always attempt to download missing sequences
    for idx, row in table.iterrows():
        database = row.get('database')
        name = row.get('Name')
        id_code = row.get('ID')

        if database == "?" or name in ["No genome available", "?", "unknown"]:
            not_exist_counter += 1
            continue

        if name in existing_ids:
            codenames.append(id_code)
            counter += 1
            continue
  
        print(f"Downloading sequence: {name}")
        success = False
  
        if database == "ncbi":
            success = Download_NCBI(name)
  
        elif database == "uniprot":
            success = Download_UniProt(name)
  
        else:
            success = Download_NCBI(name) or Download_UniProt(name)
  
        if success:
            codenames.append(name)
            counter += 1
        else:
            print(f"[ERROR] Couldn't download valid sequence for: {name}")

    print(f"\n[OK] Download finished: {counter} out of {len(table) - not_exist_counter} sequences downloaded!")

    output_fasta = "db/microSTRESSdb_named.fasta"
    try:
        with open(output_fasta, "w") as fasta_out:
            for filename in os.listdir(stress_genes_folder):
                if filename.endswith(".faa"):
                    file_path = os.path.join(stress_genes_folder, filename)
                    with open(file_path, "r") as file:
                        fasta_out.write(file.read())
        print(f"[OK] Created {output_fasta} with concatenated sequences.")
    except Exception as e:
        print(f"[ERROR] Error creating {output_fasta}: {e}")


def Download_NCBI(name):
    output_dir = "db/stress_genes/"
    fasta_seq = None
    db_used = None

    # For NM_ (mRNA) accessions, try to get the corresponding protein accession first
    if name.startswith('NM_'):
        try:
            # Try to get the linked protein accession
            handle = Entrez.elink(dbfrom="nucleotide", db="protein", id=name)
            record = Entrez.read(handle)
            handle.close()
            
            if record and record[0]["LinkSetDb"]:
                protein_ids = [link["Id"] for link in record[0]["LinkSetDb"][0]["Link"]]
                if protein_ids:
                    # Get the protein sequence using the first linked protein ID
                    protein_id = protein_ids[0]
                    handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
                    fasta_seq = handle.read().strip()
                    handle.close()
                    if fasta_seq:
                        print(f"  -> Found linked protein: {protein_id}")
                        db_used = "protein (linked)"
        except Exception as e:
            print(f"  -> Could not find linked protein for {name}: {e}")
    
    # If no protein found yet, try the standard databases
    if not fasta_seq:
        for db in ["protein", "nucleotide", "gene"]:
            try:
                handle = Entrez.efetch(db=db, id=name, rettype="fasta", retmode="text")
                fasta_seq = handle.read().strip()
                handle.close()
                if fasta_seq:
                    db_used = db
                    break
            except Exception as e:
                print(f"Error fetching from NCBI {db} database for {name}: {e}")

    if not fasta_seq or not fasta_seq.startswith(">"):
        print(f"[ERROR] No valid NCBI sequence found for {name}.")
        return False

    # Check if this is a nucleotide sequence (needs translation)
    if db_used == "nucleotide":
        # For nucleotide sequences, try to translate to protein
        from Bio.Seq import Seq
        from Bio import SeqIO
        from io import StringIO
        
        try:
            seq_record = SeqIO.read(StringIO(fasta_seq), "fasta")
            # Try all 6 reading frames and find the longest ORF
            seq_str = str(seq_record.seq)
            
            # Try forward frames (0, 1, 2)
            best_protein = ""
            for frame in range(3):
                protein = str(Seq(seq_str[frame:]).translate(to_stop=False))
                if len(protein) > len(best_protein):
                    best_protein = protein
            
            # Try reverse complement frames
            rev_comp = str(Seq(seq_str).reverse_complement())
            for frame in range(3):
                protein = str(Seq(rev_comp[frame:]).translate(to_stop=False))
                if len(protein) > len(best_protein):
                    best_protein = protein
            
            if best_protein:
                fasta_seq = f">{name} translated protein\n{best_protein}"
                print(f"  -> Translated nucleotide to protein ({len(best_protein)} aa)")
            else:
                print(f"[ERROR] Could not translate {name}")
                return False
        except Exception as e:
            print(f"[ERROR] Translation failed for {name}: {e}")
            return False

    file_path = os.path.join(output_dir, f"{name}.faa")
    with open(file_path, "w") as f:
        f.write(fasta_seq + "\n")

    return True


def Download_UniProt(name):
    output_dir = "db/stress_genes/"
    try:
        fasta_seq = GetSequences(name)
        if fasta_seq and fasta_seq.strip().startswith(">"):
            file_path = os.path.join(output_dir, f"{name}.faa")
            with open(file_path, "w") as f:
                f.write(fasta_seq.strip() + "\n")
            return True
        else:
            print(f"[ERROR] No valid UniProt sequence found for {name}.")
            return False
    except Exception as e:
        print(f"Error fetching from UniProt for {name}: {e}")
        return False

def run_prokka_translation(nucleotide_fasta, output_prefix, threads):
    import shutil
    gbk_output_dir = os.path.join("output", "gbk")
    os.makedirs(gbk_output_dir, exist_ok=True)

    base_name = os.path.splitext(os.path.basename(nucleotide_fasta))[0]
    target_faa_path = os.path.join(os.path.dirname(nucleotide_fasta), f"{base_name}.faa")
    target_gbk_path = os.path.join(gbk_output_dir, f"{base_name}.gbk")

    if os.path.exists(target_faa_path) and os.path.exists(target_gbk_path):
        print(f"faa and gbk files exist, skipping Prokka.")
        return target_faa_path, target_gbk_path

    prokka_outdir = f"prokka_{output_prefix}"
    cmd = [
        "prokka", "--outdir", prokka_outdir,
        "--prefix", output_prefix, "--force", "--quiet",
        "--cpus", str(threads), nucleotide_fasta
    ]

    print(f"Running Prokka on {nucleotide_fasta}")
    subprocess.run(cmd, check=True)

    faa_file = os.path.join(prokka_outdir, f"{output_prefix}.faa")
    gbk_file = os.path.join(prokka_outdir, f"{output_prefix}.gbk")

    if os.path.exists(faa_file):
        shutil.move(faa_file, target_faa_path)
        print(f"Saved translated .faa to {target_faa_path}")
    if os.path.exists(gbk_file):
        shutil.move(gbk_file, target_gbk_path)
        print(f"Saved .gbk to {target_gbk_path}")
    else:
        raise FileNotFoundError(f"Expected .gbk file not found: {gbk_file}")

    shutil.rmtree(prokka_outdir)
    return target_faa_path, target_gbk_path
  
def process_genomes(main_folder, mode, threads):
    gbk_paths = {}
    print(f"Scanning {input_folder} for genome files...")
    
    # Check for both nucleotide and protein files
    nucleotide_files = []
    protein_files = []
    
    for filename in os.listdir(input_folder):
        print(f"Found file: {filename}")
        if filename.endswith(('.fasta', '.fa', '.fna', '.ffn')):
            nucleotide_files.append(filename)
        elif filename.endswith('.faa'):
            protein_files.append(filename)
    
    # Process nucleotide files with Prokka
    for filename in nucleotide_files:
        print(f"Processing nucleotide genome file: {filename}")
        input_file = os.path.join(input_folder, filename)
        output_prefix = os.path.splitext(filename)[0]
        faa_path, gbk_path = run_prokka_translation(input_file, output_prefix, threads)
        gbk_paths[output_prefix] = gbk_path
    
    # For protein files, check if corresponding GBK exists, if not create a dummy one
    for filename in protein_files:
        print(f"Found protein file: {filename}")
        base_name = os.path.splitext(filename)[0]
        
        # Check if GBK already exists
        gbk_output_dir = os.path.join("output", "gbk")
        os.makedirs(gbk_output_dir, exist_ok=True)
        gbk_path = os.path.join(gbk_output_dir, f"{base_name}.gbk")
        
        if os.path.exists(gbk_path):
            print(f"GBK file already exists for {base_name}")
            gbk_paths[base_name] = gbk_path
        else:
            # Create a minimal GBK file from the protein sequences
            print(f"Creating minimal GBK file for protein-only input: {base_name}")
            create_minimal_gbk_from_faa(os.path.join(input_folder, filename), gbk_path)
            gbk_paths[base_name] = gbk_path
    
    print(f"All gbk paths: {gbk_paths}")
    return gbk_paths

def create_minimal_gbk_from_faa(faa_file, output_gbk):
    """
    Create a minimal GenBank file from a protein FASTA file.
    This won't have nucleotide coordinates but will allow gene parsing.
    """
    from Bio import SeqIO
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature, FeatureLocation
    from Bio.Seq import Seq
    import uuid
    from datetime import datetime
    
    print(f"Creating minimal GBK from {faa_file}")
    
    # Read protein sequences first to check if file is valid
    proteins = list(SeqIO.parse(faa_file, "fasta"))
    if not proteins:
        print(f"[ERROR] No protein sequences found in {faa_file}")
        return
    
    print(f"Found {len(proteins)} protein sequences")
    
    # Create a dummy nucleotide record with sufficient length
    total_length = sum(len(p.seq) * 3 for p in proteins) + len(proteins) * 1000  # Add gaps
    dummy_seq = Seq("N" * max(total_length, 1000000))  # At least 1MB
    
    record = SeqRecord(
        dummy_seq, 
        id=f"scaffold_{uuid.uuid4().hex[:8]}", 
        description="Minimal scaffold for protein annotation"
    )
    
    # Add required annotations for GenBank format
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.annotations["data_file_division"] = "BCT"
    record.annotations["date"] = datetime.now().strftime("%d-%b-%Y").upper()
    record.annotations["accessions"] = [record.id]
    record.annotations["sequence_version"] = 1
    record.annotations["keywords"] = [""]
    record.annotations["source"] = "synthetic construct"
    record.annotations["organism"] = "synthetic construct"
    record.annotations["taxonomy"] = ["other sequences", "artificial sequences"]
    
    # Add each protein as a CDS feature
    position = 1
    gene_counter = 1
    
    for protein_record in proteins:
        # Clean up the protein ID to match BLAST qseqid
        protein_id = protein_record.id.strip()
        
        # Create a CDS feature for each protein
        gene_length = len(protein_record.seq) * 3  # Convert protein length to nucleotide length
        
        # Ensure we don't exceed sequence length
        if position + gene_length > len(dummy_seq):
            break
            
        feature = SeqFeature(
            location=FeatureLocation(position, position + gene_length, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": [protein_id],  # Use the actual protein ID
                "gene": [f"gene_{gene_counter:04d}"],
                "product": [protein_record.description.split(' ', 1)[-1] if ' ' in protein_record.description else "hypothetical protein"],
                "protein_id": [protein_id],
                "translation": [str(protein_record.seq)],
                "codon_start": ["1"],
                "transl_table": ["11"]
            }
        )
        record.features.append(feature)
        position += gene_length + 1000  # Add 1kb gap between genes
        gene_counter += 1
    
    print(f"Created {len(record.features)} CDS features")
    
    # Write the GenBank file
    try:
        with open(output_gbk, "w") as output_handle:
            SeqIO.write(record, output_handle, "genbank")
        print(f"[OK] Created minimal GBK file with {len(record.features)} CDS features: {output_gbk}")
        
        # Verify the file was written correctly
        with open(output_gbk, "r") as f:
            content = f.read()
            if "CDS" in content and len(content) > 100:
                print(f"[OK] GBK file verification passed (size: {len(content)} chars)")
            else:
                print(f"⚠️ GBK file may be invalid (size: {len(content)} chars)")
                
    except Exception as e:
        print(f"[ERROR] Error writing GBK file: {e}")
        import traceback
        traceback.print_exc()
def GetSequences(uniprot_id):
    """Fetch sequence from UniProt REST API."""
    try:
        url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
        response = requests.get(url)
        if response.status_code == 200:
            return response.text
        else:
            print(f"[ERROR] UniProt API returned status {response.status_code} for {uniprot_id}")
            return None
    except Exception as e:
        print(f"[ERROR] Error fetching from UniProt: {e}")
        return None

def ensure_blast_db(fasta_file, db_name, update=False):
    if not os.path.exists(fasta_file) or os.path.getsize(fasta_file) == 0:
        raise ValueError(f"[ERROR] Cannot create BLAST database: '{fasta_file}' does not exist or is empty.")
    
    db_files = [f"{db_name}.{ext}" for ext in ["phr", "pin", "psq"]]
    
    # If the update flag is True or the database files are missing, recreate the database
    if update or not all(os.path.exists(f) for f in db_files):
        print(f"🔧 Creating or updating BLAST database for genes '{db_name}' from {fasta_file}...")
        cmd = [
            "makeblastdb",
            "-in", fasta_file,  # Should point to the gene sequences .faa file
            "-dbtype", "prot",
            "-out", db_name
        ]
        subprocess.run(cmd, check=True)
        print(f"[OK] BLAST database '{db_name}' for genes created/updated.")
    else:
        print(f"[OK] BLAST database for genes '{db_name}' already exists and is up to date.")
        
        
def blast2stress(mode, threads, input_folder):
    # Define out_dir as sibling of input_folder
    parent_dir = os.path.abspath(os.path.join(input_folder, os.pardir))
    out_dir = os.path.join(parent_dir, "output")
    os.makedirs(out_dir, exist_ok=True)

    report_directory = os.path.join(out_dir, "tables")
    os.makedirs(report_directory, exist_ok=True)

    for filename in os.listdir(input_folder):
        if filename.endswith('.faa'):
            input_file = os.path.join(input_folder, filename)
            outputfile = os.path.splitext(filename)[0]

            print(f'Running MicroStressDB in {mode} mode on {filename}')
            blast_outfile = os.path.join(out_dir, f"{outputfile}_blast_out.txt")
            cmd = f'blastp -query {input_file} -db db/microstress -max_hsps 1 -out {blast_outfile} -num_threads {threads} -outfmt "6 qseqid sseqid qcovs pident evalue bitscore"'
            os.system(cmd)

            column_names = ['qseqid', 'sseqid', 'qcovs', 'pident', 'evalue', 'bitscore']
            blast_results = pd.read_csv(blast_outfile, sep='\t', header=None, names=column_names)

            if mode == 'relaxed':
                blast_results = blast_results[(blast_results['evalue'] < 1e-5) & (blast_results['qcovs'] > 20)]
            elif mode == 'moderated':
                blast_results = blast_results[(blast_results['evalue'] < 1e-20) & (blast_results['qcovs'] > 40)]
            elif mode == 'strict':
                blast_results = blast_results[(blast_results['evalue'] < 1e-20) & (blast_results['qcovs'] > 70)]

            filtered_file = os.path.join(report_directory, f"{outputfile}_filtered.tsv")
            blast_results.to_csv(filtered_file, sep='\t', index=False)

            if os.path.exists(blast_outfile):
                os.remove(blast_outfile)

            print(f"[OK] Saved filtered results to {filtered_file}")
            generate_report(outputfile, filtered_file, report_directory)

    return out_dir

def generate_report(outfile, blast_result_file, report_dir):
    rmd_file = "report.Rmd"
    report_html = os.path.join(report_dir, f"{outfile}_report.html")
    cmd = f'Rscript -e "rmarkdown::render(\'{rmd_file}\', output_file=\'{report_html}\', params=list(blast_result_file=\'{blast_result_file}\'))" > /dev/null 2>&1'
    os.system(cmd)

def testingfunction(input_folder, report_directory, evalue_thr, qcovs_thr, threads=30):
    """
    Run blastp on every .faa in input_folder, filter by evalue_thr & qcovs_thr,
    deduplicate by sseqid (keeping best hit), and return a dict of DataFrames.
    """
    results = {}
    os.makedirs(report_directory, exist_ok=True)

    for filename in os.listdir(input_folder):
        if not filename.endswith('.faa'):
            continue

        genome_name = os.path.splitext(filename)[0]
        input_file = os.path.join(input_folder, filename)
        blast_out = os.path.join(report_directory, f"{genome_name}_raw.tsv")
        print(f"Running blastp on {filename} with evalue {evalue_thr} and qcovs {qcovs_thr}...")
        # Run BLAST
        cmd = [
            "blastp",
            "-query", input_file,
            "-db", "db/microstress",
            "-max_hsps", "1",
            "-outfmt", "6 qseqid sseqid qcovs pident evalue bitscore",
            "-num_threads", str(threads),
            "-out", blast_out
        ]
        subprocess.run(cmd, check=True)
        print("blastp finished.")
        # Load and filter
        cols = ['qseqid','sseqid','qcovs','pident','evalue','bitscore']
        df = pd.read_csv(blast_out, sep='\t', names=cols)
        df = df[(df.evalue.astype(float) < float(evalue_thr)) & (df.qcovs.astype(float) >= qcovs_thr)]

        # Deduplicate by sseqid: keep lowest evalue, then highest bitscore
        df = (
            df.sort_values(['sseqid', 'evalue', 'bitscore'], ascending=[True, True, False])
              .drop_duplicates('sseqid', keep='first')
        )

        # Store result DataFrame for this genome
        results[genome_name] = df

        # Remove raw BLAST output to keep things clean
        if os.path.exists(blast_out):
            os.remove(blast_out)

    return results

def run_parameter_sweep(main_folder, evalues, qcovs_list, threads=30):
    """
    For every combination of evalue_thr and qcovs_thr,
    run blast2stress and write each genome’s hits directly to:
    main_folder/test_output/YYYY-MM-DD/{genome}_e{e}_q{q}.tsv
    """
    input_folder = os.path.join(main_folder, "input")

    # Create one timestamped output folder for this entire test run
    timestamp = datetime.now().strftime('%Y-%m-%d_%H-%M-%S')
    output_dir = os.path.join(main_folder, "test_output", timestamp)
    os.makedirs(output_dir, exist_ok=True)

    for evalue_thr, qcovs_thr in itertools.product(evalues, qcovs_list):
        combo_name = f"e{evalue_thr}_q{qcovs_thr}"
        print(f"\n>>> Testing: {combo_name}")

        # Pass the same output_dir for every run so all files go there
        results = testingfunction(input_folder, output_dir, evalue_thr, qcovs_thr, threads)

        for genome, df in results.items():
            out_name = f"{genome}_{combo_name}.tsv"
            out_path = os.path.join(output_dir, out_name)
            df.to_csv(out_path, sep='\t', index=False)
            print(f"  • Saved {out_name} with {len(df)} hits")

    print(f"\nAll results saved in folder: {output_dir}")
if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-d', '--dir', dest='main_folder', help='Main folder containing input/ and for output/', required=True)
    parser.add_argument('-m', '--mode', dest='mode', help='Mode: relaxed (default), moderate, strict', default='relaxed')
    parser.add_argument('-t', '--threads', dest='threads', help='Number of threads (default=1)', default='1')
    parser.add_argument('--update', action='store_true', help='Force update of STRESSdb and re-download sequences')
    parser.add_argument('--test', action='store_true', help='Run MicroStressDB in test mode to set up the right parameters')
    args = parser.parse_args()

    main_folder = args.main_folder
    mode = args.mode
    threads = int(args.threads)
    update = args.update

    input_folder = os.path.join(main_folder, "input")
    output = os.path.join(main_folder, "output")
    db_dir = os.path.join(main_folder, "db")
    stress_genes_folder = os.path.join(db_dir, "stress_genes")
    local_excel_path = os.path.join(db_dir, "STRESSdb_table.xlsx")
    output_fasta = os.path.join(db_dir, "microSTRESSdb_named.fasta")

    os.makedirs(input_folder, exist_ok=True)
    os.makedirs(output, exist_ok=True)
    os.makedirs(stress_genes_folder, exist_ok=True)

    if args.test:
        print("Running in test mode...")
        evalues   = ["1e-150","1e-140","1e-130","1e-120","1e-110","1e-100","1e-90","1e-80","1e-70","1e-60"]
        qcovs_list = [50, 70, 90]
        run_parameter_sweep(args.main_folder, evalues, qcovs_list, args.threads)
    
    else:
        table = Download_Stress_Table()
        if table.empty:
            print("[ERROR] STRESSdb table could not be loaded. Exiting.")
            exit()

        existing_ids = Check_Already_Downloaded_Sequences()
        Download_sequences(existing_ids, table)

        gbk_paths = process_genomes(main_folder, mode, threads)
        ensure_blast_db(output_fasta, "db/microstress")
        blast2stress(mode, threads, input_folder)









