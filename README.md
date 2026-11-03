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

An example genome is included: `input/Flavobacterium_sp_98_O.faa`

If a GenBank file (`.gbk`) with the same stem is present in `input/`, it is used to generate the genome-map track in the report. If only a nucleotide FASTA (`.fna`) is available and [Prokka](https://github.com/tseemann/prokka) is installed, the annotation will be generated automatically.

---

## Options

| Flag | Default | Description |
|------|---------|-------------|
| `-i` / `--input` | — | Input directory (required) |
| `-t` / `--threads` | 1 | BLAST threads |
| `-m` / `--mode` | `moderated` | `relaxed`, `moderated`, or `strict` |
| `--force-update` | off | Force database re-download |
| `--stress-filter` | all | Comma-separated categories to include in the report |
| `--exclude-stress` | none | Comma-separated categories to exclude from the BLAST database entirely |
| `--domain-validate` | off | Domain-based hit validation (slower, requires `domain_validator.py`) |

---

## Output

```
output/
├── reports/
│   ├── summary.html              # multi-sample overview
│   └── samples/
│       └── <genome>_report.html  # interactive per-genome report
├── tables/
│   ├── <genome>_blast.tsv        # raw BLAST hits
│   └── merged_tables/            # hits merged with DB metadata
├── gbk/                          # GenBank files used for genome map
└── logs/                         # run logs
```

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