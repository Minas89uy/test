# GSE145297 analysis helpers

This repository contains lightweight helpers to download and summarize the GSE145297 single-nucleus RNA-seq dataset (LMNA cardiac organoids). The utilities focus on pulling GEO SOFT metadata and turning it into analyzable tables.

## Contents
- `gse145297_analysis.py`: CLI and helper functions to download the GSE145297 SOFT file and convert its metadata into tidy CSV/TSV outputs.
- `tests/data/mock_GSE145297.soft`: Minimal SOFT snippet used in local tests to verify parsing logic without a network download.

## Usage
1. **Download and parse the real dataset (requires network access to NCBI GEO):**
   ```bash
   python gse145297_analysis.py \
     --data-dir data \
     --metadata-out analysis/gse145297_metadata.csv \
     --summary-out analysis/gse145297_characteristics.tsv
   ```
   The script downloads `GSE145297_family.soft.gz` into `data/`, parses sample-level metadata, and writes two files:
   - `gse145297_metadata.csv`: Per-sample metadata table with flattened characteristics.
   - `gse145297_characteristics.tsv`: Summary counts for each characteristic key/value pair across samples.

2. **Run against the bundled mock SOFT file (no network needed):**
   ```bash
   python gse145297_analysis.py --soft-path tests/data/mock_GSE145297.soft \
     --metadata-out /tmp/metadata.csv \
     --summary-out /tmp/summary.tsv
   ```

## Notes
- The downloader fetches the SOFT archive from `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145297/soft/GSE145297_family.soft.gz`.
- If the download is blocked in your environment, point `--soft-path` at a pre-downloaded SOFT file.
