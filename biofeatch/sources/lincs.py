import time
import requests
from typing import List
from pathlib import Path

# LINCS L1000 Phase 1 & Phase 2 on GEO
# Phase 1: GSE92742 (2017, ~20,000 compounds)
# Phase 2: GSE70138  (2015, ~4,000 compounds)
LINCS_GEO_ACCESSION = "GSE92742"

# GEO supplementary file base URL
_GEO_BASE = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/{LINCS_GEO_ACCESSION}/suppl"

# Metadata files are small and essential for filtering
LINCS_METADATA_FILES = {
    "sig_info": f"{_GEO_BASE}/{LINCS_GEO_ACCESSION}_Broad_LINCS_sig_info.txt.gz",
    "gene_info": f"{_GEO_BASE}/{LINCS_GEO_ACCESSION}_Broad_LINCS_gene_info.txt.gz",
    "pert_info": f"{_GEO_BASE}/{LINCS_GEO_ACCESSION}_Broad_LINCS_pert_info.txt.gz",
    "inst_info": f"{_GEO_BASE}/{LINCS_GEO_ACCESSION}_Broad_LINCS_inst_info.txt.gz",
}

# The main Level 5 data file (~50GB compressed)
LINCS_GCTX_URL = f"{_GEO_BASE}/{LINCS_GEO_ACCESSION}_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx.gz"


def _download_file(url: str, save_path: Path, label: str, timeout: int = 120) -> bool:
    """Download a single file with progress reporting."""
    if save_path.exists() and save_path.stat().st_size > 0:
        print(f"[LINCS] {label} already exists. Skipping.")
        return True
    
    try:
        print(f"[LINCS] Downloading {label}...")
        response = requests.get(url, stream=True, timeout=timeout)
        if response.status_code == 200:
            total = int(response.headers.get('content-length', 0))
            downloaded = 0
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total > 0:
                        pct = (downloaded / total) * 100
                        if downloaded % (5 * 1024 * 1024) < 1024 * 1024:  # Print every ~5MB
                            print(f"[LINCS]   {label}: {downloaded // (1024*1024)}MB / {total // (1024*1024)}MB ({pct:.0f}%)")
            
            size_mb = save_path.stat().st_size / (1024 * 1024)
            print(f"[LINCS] Successfully downloaded {label} ({size_mb:.1f} MB)")
            return True
        else:
            print(f"[LINCS] Failed to download {label} (HTTP {response.status_code})")
            return False
    except Exception as e:
        print(f"[LINCS] Error downloading {label}: {e}")
        if save_path.exists():
            save_path.unlink()
        return False


def download_lincs(compounds: List[str], output_dir: Path, download_gctx: bool = False):
    """
    Downloads LINCS L1000 data from GEO.
    
    By default downloads only metadata files (~25MB total):
    - sig_info: Signature metadata (which compounds, doses, cell lines, timepoints)
    - gene_info: Gene metadata (978 landmark genes + inferred genes)
    - pert_info: Perturbagen metadata (compound names, MOA, targets)
    - inst_info: Instance-level metadata
    
    Set download_gctx=True to also download the full Level 5 expression matrix (~50GB).
    The GCTX can be read with cmapPy: `from cmapPy.pandasGEXpress import parse; parse.parse("file.gctx")`
    """
    start_time = time.time()
    total_downloaded = 0
    
    print(f"[LINCS] Downloading L1000 Phase 1 ({LINCS_GEO_ACCESSION}) metadata...")
    
    # Download metadata files (always)
    for name, url in LINCS_METADATA_FILES.items():
        filename = url.split('/')[-1]
        save_path = output_dir / filename
        if _download_file(url, save_path, name):
            total_downloaded += 1
    
    # Optionally download the massive GCTX file
    if download_gctx:
        gctx_filename = LINCS_GCTX_URL.split('/')[-1]
        gctx_path = output_dir / gctx_filename
        print(f"\n[LINCS] Downloading Level 5 GCTX file (~50GB). This will take a while...")
        if _download_file(LINCS_GCTX_URL, gctx_path, "Level5_GCTX", timeout=7200):
            total_downloaded += 1
    else:
        print(f"\n[LINCS] Skipping Level 5 GCTX download (50GB). Pass download_gctx=True to download it.")
        print(f"[LINCS] GCTX URL: {LINCS_GCTX_URL}")
    
    # Report which of the user's compounds have LINCS signatures
    pert_info_path = output_dir / f"{LINCS_GEO_ACCESSION}_Broad_LINCS_pert_info.txt.gz"
    if pert_info_path.exists() and compounds:
        try:
            import pandas as pd
            df = pd.read_csv(pert_info_path, sep='\t', compression='gzip')
            
            if 'pert_iname' in df.columns:
                lincs_compounds = set(df['pert_iname'].str.lower().dropna())
                matched = []
                unmatched = []
                for c in compounds:
                    if c.lower() in lincs_compounds:
                        matched.append(c)
                    else:
                        unmatched.append(c)
                
                print(f"\n[LINCS] Compound coverage: {len(matched)}/{len(compounds)} found in LINCS L1000")
                if matched:
                    print(f"[LINCS] Matched: {', '.join(matched[:10])}{'...' if len(matched) > 10 else ''}")
                if unmatched and len(unmatched) <= 10:
                    print(f"[LINCS] Not found: {', '.join(unmatched)}")
        except Exception as e:
            print(f"[LINCS] Could not check compound coverage: {e}")
    
    elapsed = time.time() - start_time
    print(f"\nLINCS Finished: Downloaded {total_downloaded} files in {elapsed:.2f} seconds.")
