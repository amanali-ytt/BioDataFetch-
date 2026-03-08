import pandas as pd
from typing import List
from pathlib import Path

def parse_compound_list(file_path: str, column_name: str = "compound_name") -> List[str]:
    """Safely reads Excel (.xlsx) or CSV files and returns a deduplicated list of compound names."""
    path = Path(file_path)
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {file_path}")
        
    try:
        # Determine file type
        if path.suffix.lower() == '.csv':
            df = pd.read_csv(path)
        else:
            df = pd.read_excel(path)
            
        if column_name not in df.columns:
            # Fallback to the first column if the specified column name isn't found
            compounds = df.iloc[:, 0].dropna().astype(str).unique().tolist()
        else:
            compounds = df[column_name].dropna().astype(str).unique().tolist()
            
        # Clean string formats (e.g. remove trailing spaces)
        return sorted([c.strip() for c in compounds if c.strip() and c.lower() != 'nan'])
    except Exception as e:
        print(f"Failed to read file {file_path}: {e}")
        return []
