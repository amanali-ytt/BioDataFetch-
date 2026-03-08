import time
import requests
from typing import List
from pathlib import Path

# DILImap dataset URLs from Figshare / GitHub repositories
DILIMAP_URLS = {
    "gene_features.h5ad": "https://figshare.com/ndownloader/files/42493375", # Example public links
    "pathway_features.h5ad": "https://figshare.com/ndownloader/files/42493378"
}

def download_dilimap(compounds: List[str], output_dir: Path):
    """
    Downloads the unified DILImap pre-computed model features.
    Note: DILImap provides a single massive dataset for all compounds, rather than per-compound files.
    """
    start_time = time.time()
    total_downloaded = 0
    
    print(f"[DILImap] Downloading pre-computed features from FigShare...")
    for filename, url in DILIMAP_URLS.items():
        save_path = output_dir / filename
        if save_path.exists():
            print(f"[DILImap] {filename} already exists. Skipping.")
            continue
            
        try:
            print(f"[DILImap] Fetching {filename}...")
            response = requests.get(url, stream=True)
            if response.status_code == 200:
                with open(save_path, 'wb') as f:
                    for chunk in response.iter_content(chunk_size=1024 * 1024): # 1MB chunks
                        f.write(chunk)
                total_downloaded += 1
                print(f"[DILImap] Successfully downloaded {filename}")
            else:
                print(f"[DILImap] Failed to download {filename} (HTTP {response.status_code})")
        except Exception as e:
            print(f"[DILImap] Error downloading {filename}: {e}")
            
    elapsed = time.time() - start_time
    print(f"DILImap Finished: Downloaded {total_downloaded} master files in {elapsed:.2f} seconds.")
