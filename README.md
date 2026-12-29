# microSTRESSdb

A curated database and automated pipeline for scanning bacterial proteomes for plant stress-alleviating genes.

Provide a predicted proteome (`.faa`) and the pipeline will download the reference database automatically, run BLAST, and produce an interactive HTML report per genome plus a multi-sample summary.

Web interface: [carrionlab.com](https://carrionlab.com)

---

## Requirements

- Python ≥ 3.9
- BLAST+ (`blastp` and `makeblastdb` in `$PATH`)
- Conda (recommended) or pip

```bash
# conda
conda create -n microSTRESSdb python=3.11
conda activate microSTRESSdb
conda install -c bioconda blast
pip install -r requirements.txt

# or pip only (BLAST must be installed separately)
pip install -r requirements.txt
```

BLAST+ installers: https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/  
Bundled Windows binaries are included in `tools/`.

---

## Quick start

```bash
python blast2STRESS.py -i input/ -t 4
```

On first run the pipeline downloads the stress-gene database (~72 sequences) and builds the BLAST index automatically. Results are written to `output/`.

---

## Input

Place one or more predicted proteomes in `input/`. Each file must be a protein FASTA (`.faa` or `.fasta`) — one genome per file.

Two example genomes are included: `input/Flavobacterium_sp_98_O.faa` and `input/Example_Fluorescens_Pf5.faa` (*Pseudomonas fluorescens* Pf-5, NCBI assembly GCF_000012265.1)

If a GenBank file (`.gbk`) with the same stem is present in `input/`, it is used to generate the genome-map track in the report. If only a nucleotide FASTA (`.fna`) is available and [Prokka](https://github.com/tseemann/prokka) is installed, the annotation will be generated automatically.

---

## Options

| Flag | Default | Description |
|------|---------|-------------|
| `-i` / `--input` | — | Input directory (required) |
| `-t` / `--threads` | 1 | BLAST threads |
| `-m` / `--mode` | no filter | Filter for the TSV tables: `relaxed`, `moderate`, or `strict` (see below) |
| `--force-update` | off | Force database re-download |
| `--stress-filter` | all | Comma-separated categories to include in the report |
| `--exclude-stress` | none | Comma-separated categories to exclude from the BLAST database entirely |
| `--domain-validate` | off | Domain-based hit validation (slower, requires `domain_validator.py`) |

### Table filters (`-m`)

| Mode | Identity | Bitscore | Query coverage |
|------|----------|----------|----------------|
| not set | all hits | all hits | all hits |
| `relaxed` | ≥ 30% | ≥ 50 | ≥ 40% |
| `moderate` | ≥ 50% | ≥ 100 | ≥ 60% |
| `strict` | ≥ 70% | ≥ 200 | ≥ 80% |

These are the same cutoffs as the Relaxed, Moderate and Strict buttons in the per-genome HTML report. The tables can still contain more hits than the report shows: for genes in a pathway, the report shows only the best hit per database gene, while the tables list every hit that passes.

`-m` filters only the TSV tables. The HTML reports and `spi_scores.csv` always use all hits; use the buttons or sliders in the report to filter it. Changing `-m` on a later run re-filters the cached hits without repeating BLAST.

---

## Output

```
output/
├── reports/
│   ├── summary.html              # multi-sample overview
│   └── samples/
│       └── <genome>_report.html  # interactive per-genome report
├── tables/
│   ├── <genome>_blast.tsv        # BLAST hits, filtered by -m
│   └── merged_tables/            # the same hits merged with DB metadata
├── cache/                        # unfiltered hits, reused by later runs
├── gbk/                          # GenBank files used for genome map
└── logs/                         # run logs
```

Each TSV table starts with three lines recording the software version, database version and filter set:

```
# software: blast2STRESS 1.0.0
# database: microSTRESSdb <version>
# filter: moderate (pident >= 50, bitscore >= 100, qcovs >= 60)
```

Skip them when loading a table, e.g. `pd.read_csv(path, sep='\t', skiprows=3)`.

Reports are fully self-contained HTML files — no server required to view them.

---

## Database

The stress-gene database is downloaded automatically on first run from the Carrión Lab server. It is stored in `db/` and versioned; any change on the server triggers a full re-analysis on the next run.

The database contains experimentally validated plant growth-promoting genes across four stress categories: **Drought**, **Salt**, **Nutrient limitation**, and **Heavy Metal**.

---

## Citation

If you use microSTRESSdb in your research, please cite:

> Nuijten P., Carrión V.J. (2026). microSTRESSdb: A curated database and automated pipeline for screening bacterial genomes for plant stress-alleviating gene content. Leiden University.

---

## License

GPL-2.0-or-later