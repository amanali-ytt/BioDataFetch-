import time
import requests
import pandas as pd
from typing import List
from pathlib import Path

# Official FDA DILIrank 2.0 Dataset download link
DILIRANK_URL = "https://www.fda.gov/media/113052/download?attachment"

def download_dilirank(compounds: List[str], output_dir: Path):
    """
    Downloads the FDA DILIrank 2.0 ground truth labels (1,336 drugs classified
    by DILI risk: vMost-DILI-concern, vLess-DILI-concern, vNo-DILI-concern, Ambiguous).
    
    This is essential for supervised ML training — it provides the target labels.
    The download is compound-independent (single master file for all drugs).
    """
    start_time = time.time()
    
    xlsx_path = output_dir / "DILIrank_2.0.xlsx"
    csv_path = output_dir / "DILIrank_labels.csv"
    
    # Download the raw Excel from FDA
    if not xlsx_path.exists():
        print(f"[DILIrank] Downloading FDA DILIrank 2.0 dataset...")
        try:
            headers = {
                'User-Agent': 'Mozilla/5.0 (BioDataFetch/1.0; Research Use)'
            }
            response = requests.get(DILIRANK_URL, headers=headers, stream=True, timeout=60)
            if response.status_code == 200:
                with open(xlsx_path, 'wb') as f:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        f.write(chunk)
                print(f"[DILIrank] Downloaded DILIrank_2.0.xlsx ({xlsx_path.stat().st_size // 1024} KB)")
            else:
                print(f"[DILIrank] Failed to download (HTTP {response.status_code})")
                print(f"[DILIrank] You can manually download from: {DILIRANK_URL}")
                return
        except Exception as e:
            print(f"[DILIrank] Download error: {e}")
            print(f"[DILIrank] You can manually download from: {DILIRANK_URL}")
            return
    else:
        print(f"[DILIrank] DILIrank_2.0.xlsx already exists. Skipping download.")
    
    # Parse the Excel and create a clean CSV with standardized columns
    if not csv_path.exists():
        try:
            print(f"[DILIrank] Parsing labels from Excel...")
            # Skip the title row — actual column headers are in row 1
            df = pd.read_excel(xlsx_path, header=1)
            
            # Standardize column names based on what the FDA file provides
            col_map = {}
            for col in df.columns:
                col_lower = str(col).strip().lower()
                if 'compoundname' in col_lower or 'compound' in col_lower or 'drug' in col_lower:
                    col_map[col] = 'compound_name'
                elif 'vdili' in col_lower or 'concern' in col_lower:
                    col_map[col] = 'dili_concern'
                elif 'severity' in col_lower:
                    col_map[col] = 'severity_class'
                elif 'ltkbid' in col_lower:
                    col_map[col] = 'ltkb_id'
                elif 'label' in col_lower:
                    col_map[col] = 'label_section'
            
            if col_map:
                df = df.rename(columns=col_map)
            
            # Ensure we have at least compound_name
            if 'compound_name' not in df.columns:
                # Fall back to first column
                df = df.rename(columns={df.columns[0]: 'compound_name'})
            
            # Drop rows with no compound name
            df = df.dropna(subset=['compound_name'])
            df['compound_name'] = df['compound_name'].astype(str).str.strip()
            df = df[df['compound_name'] != '']
            
            df.to_csv(csv_path, index=False)
            print(f"[DILIrank] Saved {len(df)} drug labels to DILIrank_labels.csv")
            
            # Print distribution
            if 'dili_concern' in df.columns:
                print(f"[DILIrank] Label distribution:")
                for label, count in df['dili_concern'].value_counts().items():
                    print(f"  {label}: {count}")
                    
        except Exception as e:
            print(f"[DILIrank] Error parsing Excel: {e}")
    else:
        print(f"[DILIrank] DILIrank_labels.csv already exists. Skipping parse.")
    
    elapsed = time.time() - start_time
    print(f"DILIrank Finished in {elapsed:.2f} seconds.")
