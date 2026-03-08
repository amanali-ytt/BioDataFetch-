"""
Example script demonstrating how to use the biofeatch package 
to automatically download biological datasets for a list of compounds.
"""
import os
from pathlib import Path
from biofeatch import BioDatasetDownloader

def main():
    # 1. Initialize the downloader
    # Replace the email with your institutional email so NCBI doesn't block you
    my_email = "researcher@example.com"
    output_directory = "./my_downloaded_datasets"
    
    print("Initializing BioDatasetDownloader...")
    downloader = BioDatasetDownloader(
        email=my_email,
        output_dir=output_directory
    )
    
    # 2. Path to your compounds Excel or CSV file
    # This should contain a column named 'compound_name' or just have compounds in the first column
    input_spreadsheet = "outputs/compound_diliscores.xlsx"
    
    # 3. Choose which databases you want to pull from
    # Available sources: 'GEO', 'TG-GATES', 'DILIMAP', 'LINCS', 'ARRAYEXPRESS', 'SRA', 'EXPRESSION_ATLAS'
    target_databases = ['GEO', 'TG-GATES', 'DILIMAP', 'LINCS', 'ARRAYEXPRESS', 'SRA', 'EXPRESSION_ATLAS']
    
    # 4. Execute the fetch orchestrator
    if not os.path.exists(input_spreadsheet):
        print(f"Error: Could not find '{input_spreadsheet}'!")
        print("Please ensure you have an excel file of drugs ready.")
        return
        
    print(f"Fetching data from {target_databases} using compounds from {input_spreadsheet}")
    downloader.fetch_from_all_sources(
        input_file=input_spreadsheet,
        compound_col="compound_name",
        sources=target_databases
    )

if __name__ == "__main__":
    main()
