import time
import ftplib
from typing import List
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import get_base_compound

MAX_WORKERS = 1  # Kept at 1 to prevent 'FTP Error 421: too many connections' from the server
FTP_HOST = "ftp.biosciencedbc.jp"
FTP_BASE_DIR = "/archive/open-tggates/LATEST/"

def download_file_ftp(ftp, remote_path: str, local_path: Path):
    """Downloads a single file from the FTP server via binary transfer."""
    if local_path.exists() and local_path.stat().st_size > 0:
        return True, "Already downloaded"
        
    try:
        with open(local_path, 'wb') as f:
            ftp.retrbinary(f"RETR {remote_path}", f.write)
        return True, "Success"
    except Exception as e:
        if local_path.exists():
            local_path.unlink() # Delete partial file
        return False, str(e)

def process_tggates_compound(compound: str, output_dir: Path, organism: str, tissue_type: List[str]):
    """Checks the TG-GATEs FTP for the compound and downloads its ZIP."""
    # TG-GATEs often uses lower-case formatting for compounds (e.g. "Abiraterone" -> "abiraterone")
    safe_comp = "".join([c if c.isalnum() else "_" for c in compound]).lower()
    
    # Translate configurations to TG-GATEs specific directory structure
    ftp_org = "Human" if "sapiens" in organism.lower() or "human" in organism.lower() else "Rat"
    
    # TG-GATEs only provides Rat Kidney and Rat/Human Liver
    ftp_tissue = "Kidney" if any("kidney" in t.lower() for t in tissue_type) else "Liver"
    ftp_model = "in_vitro" if ftp_org == "Human" else "in_vivo"
    
    # Human: /archive/open-tggates/LATEST/Human/in_vitro/  (ZIPs directly here)
    # Rat:   /archive/open-tggates/LATEST/Rat/in_vivo/Liver/  (has Repeat/Single subdirs)
    if ftp_org == "Human":
        full_base_dir = f"{FTP_BASE_DIR}{ftp_org}/{ftp_model}/"
    else:
        full_base_dir = f"{FTP_BASE_DIR}{ftp_org}/{ftp_model}/{ftp_tissue}/"
    
    try:
        ftp = ftplib.FTP(FTP_HOST)
        ftp.login()
        
        # Navigate one directory at a time (some FTP servers reject long cwd paths)
        for part in [p for p in full_base_dir.split('/') if p]:
            ftp.cwd(part)
        
        # Get all files/dirs in the target folder
        actual_files = ftp.nlst()
        available_lower = [f.lower() for f in actual_files]
        
        # NLP: Get the base compound name (strips salts like "sodium", "hydrochloride")
        strict_tgt = safe_comp
        base_tgt = "".join([c if c.isalnum() else "_" for c in get_base_compound(compound)]).lower()
        
        # --- Match against ZIPs (Human in_vitro layout) ---
        target_zip_actual = None
        for i, fname_lower in enumerate(available_lower):
            if not fname_lower.endswith('.zip'):
                continue
            name_part = fname_lower.replace(".zip", "")
            
            if strict_tgt == name_part or base_tgt == name_part:
                target_zip_actual = actual_files[i]
                break
            if name_part in strict_tgt and len(name_part) > 4:
                target_zip_actual = actual_files[i]
                break
            if base_tgt in name_part and len(base_tgt) > 4:
                target_zip_actual = actual_files[i]
                break
        
        if not target_zip_actual:
            ftp.quit()
            return compound, False, "Not found in TG-GATEs"
            
        comp_dir = output_dir / compound
        comp_dir.mkdir(parents=True, exist_ok=True)
        local_zip = comp_dir / target_zip_actual
        
        success, msg = download_file_ftp(ftp, target_zip_actual, local_zip)
        ftp.quit()
        
        return compound, success, msg
        
    except Exception as e:
        return compound, False, f"FTP Error: {e}"

def download_tggates(compounds: List[str], output_dir: Path, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel TG-GATEs downloads."""
    total_downloaded = 0
    total_found = 0
    start_time = time.time()
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_tggates_compound, c, output_dir, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, success, msg = future.result()
                if success:
                    total_found += 1
                    if msg == 'Success':
                        total_downloaded += 1
                
                status_str = "Downloaded" if msg == "Success" else msg
                print(f"[TG-GATEs] [{i+1}/{len(compounds)}] {comp} | {status_str}")
            except Exception as exc:
                print(f"[TG-GATEs] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nTG-GATEs Finished: Found {total_found} compounds, freshly downloaded {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
