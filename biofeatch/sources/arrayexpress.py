import time
import requests
import pandas as pd
from typing import List
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import get_base_compound

MAX_WORKERS = 8

def search_arrayexpress(compound: str, organism: str, tissue_type: List[str]) -> List[str]:
    """
    Queries the EMBL-EBI BioStudies/ArrayExpress API for a specific compound.
    Returns a list of ArrayExpress Accession numbers (e.g., E-MTAB-xxxx).
    """
    # BioStudies API endpoint for ArrayExpress collections
    # We query using the base compound (e.g. "Diclofenac") to capture salted variations automatically
    base = get_base_compound(compound)
    org_url = organism.replace(" ", "%20")
    url = f"https://www.ebi.ac.uk/biostudies/api/v1/search?query={base}&collections=ArrayExpress&organism={org_url}"
    
    try:
        response = requests.get(url, timeout=15)
        if response.status_code == 200:
            data = response.json()
            accessions = []
            if 'hits' in data:
                for hit in data['hits']:
                    # Re-verify the tissue context because API fuzzy matches
                    title = hit.get('title', '').lower()
                    has_tissue = any(t.lower() in title for t in tissue_type)
                    
                    if not has_tissue:
                        continue
                        
                    acc = hit.get('accession', '')
                    if acc.startswith('E-'): # Standard ArrayExpress format
                        accessions.append(acc)
            return accessions
        return []
    except Exception as e:
        print(f"  [ERROR] ArrayExpress search failed for '{compound}': {e}")
        return []

def download_ae_sdrf(accession: str, save_dir: Path):
    """Downloads the SDRF (Sample and Data Relationship Format) metadata file."""
    url = f"https://www.ebi.ac.uk/biostudies/files/{accession}/{accession}.sdrf.txt"
    save_path = save_dir / f"{accession}.sdrf.txt"
    
    if save_path.exists():
        return True, "Already downloaded"

    try:
        response = requests.get(url, stream=True, timeout=30)
        if response.status_code == 200:
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=65536):
                    f.write(chunk)
            return True, "Success"
        elif response.status_code == 404:
            return False, "404 Not Found"
        else:
            return False, f"HTTP {response.status_code}"
    except requests.exceptions.RequestException as e:
        return False, f"Network Error: {e}"

def download_ae_raw_files(accession: str, sdrf_path: Path, save_dir: Path, max_files: int = 20):
    """
    Parses a downloaded SDRF file to extract raw data file URLs and downloads them.
    SDRF files typically contain columns like 'Array Data File' or 'Comment[FASTQ_URI]'.
    """
    downloaded = 0
    try:
        df = pd.read_csv(sdrf_path, sep='\t', low_memory=False)
        
        # Look for columns that contain file references
        file_cols = [c for c in df.columns if any(kw in c.lower() for kw in 
                     ['array data file', 'derived array data file', 'scan name', 
                      'comment[fastq_uri]', 'comment[derived arrayexpress ftp file]'])]
        
        if not file_cols:
            return 0
            
        raw_dir = save_dir / "raw_files"
        raw_dir.mkdir(exist_ok=True)
        
        # Collect unique filenames
        all_files = set()
        for col in file_cols:
            for val in df[col].dropna().unique():
                val = str(val).strip()
                if val and val.lower() != 'nan':
                    all_files.add(val)
        
        # Download files (limit to avoid mass downloads)
        for fname in list(all_files)[:max_files]:
            if fname.startswith('http'):
                url = fname
                local_name = fname.split('/')[-1]
            else:
                # Construct BioStudies download URL
                url = f"https://www.ebi.ac.uk/biostudies/files/{accession}/{fname}"
                local_name = fname
                
            local_path = raw_dir / local_name
            if local_path.exists():
                downloaded += 1
                continue
                
            try:
                resp = requests.get(url, stream=True, timeout=60)
                if resp.status_code == 200:
                    with open(local_path, 'wb') as f:
                        for chunk in resp.iter_content(chunk_size=65536):
                            f.write(chunk)
                    downloaded += 1
            except Exception:
                pass
                
    except Exception as e:
        print(f"  [WARN] Could not parse SDRF for raw files: {e}")
    
    return downloaded

def process_single_compound(compound: str, output_dir: Path, organism: str, tissue_type: List[str]):
    accessions = search_arrayexpress(compound, organism, tissue_type)
    if not accessions:
        return compound, [], 0
        
    safe_name = "".join([c if c.isalnum() else "_" for c in compound])
    compound_dir = output_dir / safe_name
    compound_dir.mkdir(parents=True, exist_ok=True)
    
    success_count = 0
    results = []
    
    for acc in accessions:
        success, msg = download_ae_sdrf(acc, compound_dir)
        raw_count = 0
        if success:
            # Also download raw data files referenced in the SDRF
            sdrf_path = compound_dir / f"{acc}.sdrf.txt"
            if sdrf_path.exists():
                raw_count = download_ae_raw_files(acc, sdrf_path, compound_dir)
            if msg == "Success" or raw_count > 0:
                success_count += 1
        results.append((acc, f"{msg} ({raw_count} raw files)"))
        
    return compound, results, success_count

def download_arrayexpress(compounds: List[str], output_dir: Path, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel ArrayExpress downloads."""
    total_found = 0
    total_downloaded = 0
    start_time = time.time()
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_single_compound, c, output_dir, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, results, downloaded = future.result()
                total_downloaded += downloaded
                total_found += len(results)
                print(f"[ArrayExpress] [{i+1}/{len(compounds)}] {comp} | Found {len(results)} | Downloaded {downloaded}")
            except Exception as exc:
                print(f"[ArrayExpress] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nArrayExpress Finished: Found {total_found} experiments, Downloaded SDRF metadata for {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
