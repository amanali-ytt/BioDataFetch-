import time
import requests
from typing import List
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import get_base_compound

MAX_WORKERS = 8

def search_expression_atlas(compound: str, organism: str, tissue_type: List[str]) -> List[dict]:
    """
    Queries the EMBL-EBI Expression Atlas for experiments matching the compound.
    Because Expression Atlas focuses on genes, we search their experiment metadata metadata.
    Returns a list of dictionaries with experiment accessions and download links.
    """
    # Expression Atlas API endpoint for searching experiments
    # Dynamic organism formatting (e.g. Homo sapiens -> Homo%20sapiens)
    org_url = organism.replace(" ", "%20")
    url = f"https://www.ebi.ac.uk/gxa/json/experiments?organism={org_url}"
    
    try:
        response = requests.get(url, timeout=15)
        if response.status_code == 200:
            data = response.json()
            matching_experiments = []
            if 'experiments' in data:
                # We do a client-side filter since their API is less flexible for free-text chemical matching
                base = get_base_compound(compound).lower()
                for exp in data['experiments']:
                    exp_title = exp.get('experimentDescription', '').lower()
                    exp_factors = " ".join(exp.get('experimentalFactors', [])).lower()
                    
                    # Verify both the compound/base is present AND one of the tissue types is mentioned
                    has_compound = (compound.lower() in exp_title or compound.lower() in exp_factors or
                                    base in exp_title or base in exp_factors)
                    has_tissue = any(t.lower() in exp_title or t.lower() in exp_factors for t in tissue_type)
                    
                    if has_compound and has_tissue:
                        acc = exp.get('experimentAccession', '')
                        if acc:
                            matching_experiments.append({
                                'accession': acc,
                                # Raw counts link
                                'counts_url': f"https://www.ebi.ac.uk/gxa/experiments-content/{acc}/downloads/raw-counts.tsv",
                                # Experimental design link
                                'design_url': f"https://www.ebi.ac.uk/gxa/experiments-content/{acc}/downloads/experiment-design.tsv"
                            })
            return matching_experiments
        return []
    except Exception as e:
        print(f"  [ERROR] Expression Atlas search failed for '{compound}': {e}")
        return []

def download_atlas_files(exp_data: dict, save_dir: Path):
    """
    Downloads the raw counts and experimental design TSV files for a matching Atlas experiment.
    """
    acc = exp_data['accession']
    counts_path = save_dir / f"{acc}_raw-counts.tsv"
    design_path = save_dir / f"{acc}_experiment-design.tsv"
    
    success = True
    for url, path in [(exp_data['counts_url'], counts_path), (exp_data['design_url'], design_path)]:
        if path.exists():
            continue
            
        try:
            response = requests.get(url, stream=True, timeout=30)
            if response.status_code == 200:
                with open(path, 'wb') as f:
                    for chunk in response.iter_content(chunk_size=65536):
                        f.write(chunk)
            else:
                success = False
        except Exception:
            success = False
            
    return success

def process_single_compound(compound: str, output_dir: Path, organism: str, tissue_type: List[str]):
    experiments = search_expression_atlas(compound, organism, tissue_type)
    if not experiments:
        return compound, [], 0
        
    safe_name = "".join([c if c.isalnum() else "_" for c in compound])
    compound_dir = output_dir / safe_name
    compound_dir.mkdir(parents=True, exist_ok=True)
    
    success_count = 0
    results = []
    
    for exp in experiments:
        acc = exp['accession']
        success = download_atlas_files(exp, compound_dir)
        if success:
            success_count += 1
            msg = "Success"
        else:
            msg = "Failed or partially downloaded"
        results.append((acc, msg))
        
    return compound, results, success_count

def download_expression_atlas(compounds: List[str], output_dir: Path, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel Expression Atlas downloads."""
    total_found = 0
    total_downloaded = 0
    start_time = time.time()
    
    # We fetch the massive JSON index once, so it's faster to do a full text scan 
    # internally rather than making 2,000 HTTP requests. The process_single_compound
    # is still kept parallelized for the actual TSV downloads.
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_single_compound, c, output_dir, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, results, downloaded = future.result()
                total_downloaded += downloaded
                total_found += len(results)
                print(f"[ExpressionAtlas] [{i+1}/{len(compounds)}] {comp} | Found {len(results)} | Downloaded {downloaded}")
            except Exception as exc:
                print(f"[ExpressionAtlas] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nExpression Atlas Finished: Found {total_found} experiments, Downloaded files for {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
