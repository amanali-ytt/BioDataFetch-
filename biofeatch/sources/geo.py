import time
import requests
import threading
from typing import List
from pathlib import Path
from Bio import Entrez
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import build_aliased_query

MAX_WORKERS = 8
entrez_lock = threading.Lock()

def search_geo(compound: str, email: str, organism: str, tissue_type: List[str]) -> List[str]:
    """Thread-safe Entrez query for a specific compound in the GEO database."""
    Entrez.email = email
    
    # Dynamically format the NCBI Entrez Query Strings
    ORGANISM = f'"{organism}"[porgn]'
    
    # Construct an OR statement for all the tissue types provided
    tissue_conditions = [f'"{t}"[All Fields]' for t in tissue_type]
    CELL_CONTEXT = f'({" OR ".join(tissue_conditions)})'
    
    STUDY_TYPE = '("Expression profiling by array"[DataSet Type] OR "Expression profiling by high throughput sequencing"[DataSet Type])'
    
    # NLP Alias substitution (e.g. ("Diclofenac sodium"[All Fields] OR "Diclofenac"[All Fields]))
    compound_query = build_aliased_query(compound)
    
    query = f'{compound_query} AND {ORGANISM} AND {CELL_CONTEXT} AND {STUDY_TYPE}'
    
    with entrez_lock:
        time.sleep(0.35) # Max 3 requests per second per NCBI guidelines
        try:
            handle = Entrez.esearch(db="gds", term=query, retmax=50)
            record = Entrez.read(handle)
            handle.close()
            id_list = record.get("IdList", [])
            if not id_list:
                return []
            
            time.sleep(0.35)
            summary_handle = Entrez.esummary(db="gds", id=",".join(id_list))
            summaries = Entrez.read(summary_handle)
            summary_handle.close()
            
            gse_accessions = []
            for s in summaries:
                acc = s.get("Accession", "")
                if acc.startswith("GSE"):
                    gse_accessions.append(acc)
                else:
                    title = s.get("title", "")
                    if "GSE" in title:
                        for p in title.split():
                            if p.startswith("GSE"):
                                gse_accessions.append(p.strip(","))
            return list(set(gse_accessions))
        except Exception as e:
            print(f"  [ERROR] Entrez search failed for '{compound}': {e}")
            return []

def download_series_matrix(gse_id: str, save_dir: Path):
    """Downloads the Series Matrix File for a given GSE accession via HTTPS."""
    gse_numStr = gse_id.replace("GSE", "")
    if len(gse_numStr) < 4:
        nnn_folder = f"GSE{gse_numStr[:1]}nnn"
    else:
        nnn_folder = f"GSE{gse_numStr[:-3]}nnn"
        
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{nnn_folder}/{gse_id}/matrix/{gse_id}_series_matrix.txt.gz"
    save_path = save_dir / f"{gse_id}_series_matrix.txt.gz"
    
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

def download_supplementary(gse_id: str, save_dir: Path):
    """Downloads the raw supplementary files (typically .tar containing CEL files) for a GSE."""
    gse_numStr = gse_id.replace("GSE", "")
    if len(gse_numStr) < 4:
        nnn_folder = f"GSE{gse_numStr[:1]}nnn"
    else:
        nnn_folder = f"GSE{gse_numStr[:-3]}nnn"
    
    # GEO stores supplementary files as a tar archive
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{nnn_folder}/{gse_id}/suppl/{gse_id}_RAW.tar"
    save_path = save_dir / f"{gse_id}_RAW.tar"
    
    if save_path.exists():
        return True, "Already downloaded"
    
    try:
        response = requests.get(url, stream=True, timeout=120)
        if response.status_code == 200:
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=65536):
                    f.write(chunk)
            return True, "Success"
        elif response.status_code == 404:
            return False, "No raw supplementary files"
        else:
            return False, f"HTTP {response.status_code}"
    except requests.exceptions.RequestException as e:
        return False, f"Network Error: {e}"

def process_single_compound(compound: str, output_dir: Path, email: str, organism: str, tissue_type: List[str]):
    gse_list = search_geo(compound, email, organism, tissue_type)
    if not gse_list:
        return compound, [], 0
        
    safe_name = "".join([c if c.isalnum() else "_" for c in compound])
    compound_dir = output_dir / safe_name
    compound_dir.mkdir(parents=True, exist_ok=True)
    
    success_count = 0
    results = []
    
    for gse in gse_list:
        # Download series matrix (normalized summary)
        matrix_ok, matrix_msg = download_series_matrix(gse, compound_dir)
        # Download raw supplementary files (CEL files for microarray)
        raw_ok, raw_msg = download_supplementary(gse, compound_dir)
        
        if (matrix_ok and matrix_msg == "Success") or (raw_ok and raw_msg == "Success"):
            success_count += 1
        
        msg_parts = [f"matrix:{matrix_msg}"]
        if raw_ok:
            msg_parts.append(f"raw:{raw_msg}")
        results.append((gse, ", ".join(msg_parts)))
        
    return compound, results, success_count

def download_geo(compounds: List[str], output_dir: Path, email: str, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel GEO downloads."""
    total_gse_found = 0
    total_downloaded = 0
    start_time = time.time()
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_single_compound, c, output_dir, email, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, results, downloaded = future.result()
                total_downloaded += downloaded
                total_gse_found += len(results)
                print(f"[GEO] [{i+1}/{len(compounds)}] {comp} | Found {len(results)} | Downloaded {downloaded}")
            except Exception as exc:
                print(f"[GEO] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nGEO Finished: Found {total_gse_found} GSE records, Downloaded {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
