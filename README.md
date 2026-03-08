# BioDataFetch 🧬

A Python library for rapidly downloading, extracting, and normalizing incredibly massive biological datasets across multiple global repositories.

It simplifies the process of extracting datasets by letting you input a list of compounds, and translating that into complex API calls across 7 distinct database architectures.

### Integrated Databases
1. **GEO** (NCBI Gene Expression Omnibus)
2. **SRA** (NCBI Sequence Read Archive - RNA-Seq)
3. **TG-GATEs** (Toxicogenomics Project - OpenTox)
4. **Expression Atlas** (EMBL-EBI Bulk RNA)
5. **ArrayExpress** (EMBL-EBI Microarrays)
6. **LINCS L1000** (Broad Institute Cellular Signatures)
7. **DILImap** (Drug-Induced Liver Injury)
8. **DILIrank** (FDA Ground Truth Labels)

## Installation

```bash
git clone https://github.com/ntry2/BioDataFetch.git
cd BioDataFetch
pip install .
```

## Advanced NLP Chemistry
Databases are notoriously bad at consistently naming chemicals. `BioDataFetch` includes a built-in NLP stripper that handles missing trailing salts and overlapping stereoisomers, so you don't miss data due to typos on the Japanese open-source servers.
- `Diclofenac sodium` -> `Diclofenac`
- `(1R)-Camphor` -> `Camphor`
- `1,4-Butanediol` -> `Butanediol`

## Usage Example

```python
from biofeatch.core.downloader import BioDatasetDownloader

# 1. Initialize the orchestrator
# This automatically protects you from accidentally downloading terabytes
# of Mouse Kidney datasets when you only want Human Liver cells.
downloader = BioDatasetDownloader(
    email="your.email@university.edu",
    output_dir="./downloaded_data",
    organism="Homo sapiens",
    tissue_type=["liver", "hepatocyte", "HepG2", "PHH"] 
)

# 2. Automatically pull everything relevant to your target spreadsheet
downloader.fetch_from_all_sources(
    input_file="my_compounds.csv", 
    compound_col="compound_name",
    sources=['GEO', 'TG-GATES', 'DILIMAP', 'LINCS', 'ARRAYEXPRESS', 'SRA', 'EXPRESSION_ATLAS', 'DILIRANK']
)
```
