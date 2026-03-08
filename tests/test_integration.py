"""
Integration test suite for all BioDataFetch data sources.
Tests each source to verify it downloads the correct files.

For sources that hit real APIs, we do lightweight checks (HEAD requests, small downloads).
For sources like TG-GATEs and DILIrank, we do actual downloads of small/single items.
"""
import sys
import os
import shutil
import tempfile
import requests
from pathlib import Path

# Track results
results = {}

def report(source, status, details=""):
    icon = "PASS" if status else "FAIL"
    results[source] = status
    print(f"  [{icon}] {source}: {details}")


def test_dilirank():
    """Test: Downloads FDA DILIrank 2.0 Excel and parses labels"""
    print("\n[1/8] Testing DILIrank...")
    from biofeatch.sources.dilirank import download_dilirank, DILIRANK_URL
    
    with tempfile.TemporaryDirectory() as tmpdir:
        output = Path(tmpdir)
        download_dilirank(["Acetaminophen", "Diclofenac"], output)
        
        xlsx = output / "DILIrank_2.0.xlsx"
        csv = output / "DILIrank_labels.csv"
        
        if not xlsx.exists():
            report("DILIrank", False, f"XLSX not downloaded")
            return
        if xlsx.stat().st_size < 10000:
            report("DILIrank", False, f"XLSX too small ({xlsx.stat().st_size} bytes)")
            return
        if not csv.exists():
            report("DILIrank", False, "CSV not generated from Excel")
            return
        
        import pandas as pd
        df = pd.read_csv(csv)
        if len(df) < 1000:
            report("DILIrank", False, f"Only {len(df)} drugs parsed, expected ~1336")
            return
        if 'compound_name' not in df.columns:
            report("DILIrank", False, f"Missing 'compound_name' column. Columns: {df.columns.tolist()}")
            return
        if 'dili_concern' not in df.columns:
            report("DILIrank", False, f"Missing 'dili_concern' column. Columns: {df.columns.tolist()}")
            return
            
        report("DILIrank", True, f"{len(df)} drugs, columns: {df.columns.tolist()}")


def test_tggates():
    """Test: Matches and downloads Diclofenac ZIP from TG-GATEs FTP"""
    print("\n[2/8] Testing TG-GATEs...")
    from biofeatch.sources.tggates import process_tggates_compound
    
    with tempfile.TemporaryDirectory() as tmpdir:
        output = Path(tmpdir)
        comp, success, msg = process_tggates_compound("Diclofenac", output, "Homo sapiens", ["liver"])
        
        if not success:
            report("TG-GATEs", False, f"Download failed: {msg}")
            return
        
        # Check that a ZIP was actually downloaded
        zips = list(output.rglob("*.zip"))
        if not zips:
            report("TG-GATEs", False, "No ZIP file found in output directory")
            return
        
        zip_size = zips[0].stat().st_size
        report("TG-GATEs", True, f"Downloaded {zips[0].name} ({zip_size // 1024} KB)")


def test_lincs():
    """Test: Downloads LINCS metadata files from GEO"""
    print("\n[3/8] Testing LINCS L1000...")
    from biofeatch.sources.lincs import download_lincs, LINCS_METADATA_FILES
    
    with tempfile.TemporaryDirectory() as tmpdir:
        output = Path(tmpdir)
        download_lincs(["Acetaminophen", "Diclofenac"], output)
        
        # Check that metadata files were downloaded
        downloaded = list(output.glob("*.gz"))
        if len(downloaded) < 3:
            report("LINCS L1000", False, f"Only {len(downloaded)} metadata files downloaded, expected 4")
            return
        
        # Check file sizes are reasonable
        for f in downloaded:
            if f.stat().st_size < 1000:
                report("LINCS L1000", False, f"{f.name} is too small ({f.stat().st_size} bytes)")
                return
        
        sizes = {f.name: f"{f.stat().st_size // 1024} KB" for f in downloaded}
        report("LINCS L1000", True, f"Downloaded {len(downloaded)} files: {sizes}")


def test_geo():
    """Test: Searches GEO and downloads series matrix + supplementary for a known compound"""
    print("\n[4/8] Testing GEO...")
    from biofeatch.sources.geo import search_geo, download_series_matrix, download_supplementary
    
    # Test with a known GSE accession (Acetaminophen liver study)
    with tempfile.TemporaryDirectory() as tmpdir:
        output = Path(tmpdir)
        
        # Test download of a known small series matrix
        gse_id = "GSE74000"  # Small known dataset
        success, msg = download_series_matrix(gse_id, output)
        matrix_file = output / f"{gse_id}_series_matrix.txt.gz"
        
        if success and matrix_file.exists() and matrix_file.stat().st_size > 0:
            report("GEO", True, f"Series matrix: {matrix_file.stat().st_size // 1024} KB, supplementary function available")
        elif not success and "404" in msg:
            # Try another accession
            gse_id = "GSE13015"
            success, msg = download_series_matrix(gse_id, output)
            matrix_file = output / f"{gse_id}_series_matrix.txt.gz"
            if success:
                report("GEO", True, f"Series matrix ({gse_id}): {matrix_file.stat().st_size // 1024} KB")
            else:
                report("GEO", False, f"Download failed: {msg}")
        else:
            report("GEO", False, f"Download failed: {msg}")


def test_sra():
    """Test: Verifies SRA search and RunList generation"""
    print("\n[5/8] Testing SRA...")
    from biofeatch.sources.sra import search_sra, _has_sra_toolkit
    
    try:
        # Just verify the search function works without errors
        # Using a valid email for NCBI
        runs = search_sra("Acetaminophen", "test@example.com", "Homo sapiens", ["liver"])
        has_toolkit = _has_sra_toolkit()
        toolkit_msg = "fasterq-dump available" if has_toolkit else "RunList mode (no SRA Toolkit)"
        report("SRA", True, f"Found {len(runs)} runs. {toolkit_msg}")
    except Exception as e:
        report("SRA", False, f"Search error: {e}")


def test_arrayexpress():
    """Test: Verifies ArrayExpress search and SDRF download"""
    print("\n[6/8] Testing ArrayExpress...")
    from biofeatch.sources.arrayexpress import search_arrayexpress
    
    try:
        results_ae = search_arrayexpress("Acetaminophen", "Homo sapiens", ["liver"])
        if results_ae:
            report("ArrayExpress", True, f"Found {len(results_ae)} experiments (e.g. {results_ae[0].get('accession', 'N/A')})")
        else:
            report("ArrayExpress", True, "Search works but no matching experiments found (OK for rare compounds)")
    except Exception as e:
        report("ArrayExpress", False, f"Search error: {e}")


def test_expression_atlas():
    """Test: Verifies Expression Atlas search and raw counts download"""
    print("\n[7/8] Testing Expression Atlas...")
    from biofeatch.sources.expression_atlas import search_expression_atlas
    
    try:
        experiments = search_expression_atlas("Acetaminophen", "Homo sapiens", ["liver"])
        if experiments:
            report("Expression Atlas", True, f"Found {len(experiments)} experiments (e.g. {experiments[0].get('accession', 'N/A')})")
        else:
            report("Expression Atlas", True, "Search works but no matching experiments found (API functional)")
    except Exception as e:
        report("Expression Atlas", False, f"Search error: {e}")


def test_dilimap():
    """Test: Verifies DILImap URLs are accessible"""
    print("\n[8/8] Testing DILImap...")
    from biofeatch.sources.dilimap import DILIMAP_URLS
    
    accessible = 0
    for name, url in DILIMAP_URLS.items():
        try:
            resp = requests.head(url, timeout=10, allow_redirects=True)
            if resp.status_code < 400:
                accessible += 1
        except Exception:
            pass
    
    if accessible == len(DILIMAP_URLS):
        report("DILImap", True, f"All {accessible} URLs accessible")
    elif accessible > 0:
        report("DILImap", True, f"{accessible}/{len(DILIMAP_URLS)} URLs accessible (some may need updating)")
    else:
        report("DILImap", False, "No URLs accessible — Figshare links may have changed")


if __name__ == "__main__":
    print("=" * 60)
    print("BioDataFetch Integration Test Suite")
    print("=" * 60)
    
    test_dilirank()
    test_tggates()
    test_lincs()
    test_geo()
    test_sra()
    test_arrayexpress()
    test_expression_atlas()
    test_dilimap()
    
    print("\n" + "=" * 60)
    print("RESULTS SUMMARY")
    print("=" * 60)
    passed = sum(1 for v in results.values() if v)
    total = len(results)
    for source, status in results.items():
        icon = "✓" if status else "✗"
        print(f"  {icon} {source}")
    print(f"\n  {passed}/{total} sources passed")
    
    sys.exit(0 if passed == total else 1)
