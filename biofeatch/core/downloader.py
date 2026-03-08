from pathlib import Path
from typing import List, Optional

from .utils import parse_compound_list
from ..sources.geo import download_geo
from ..sources.tggates import download_tggates
from ..sources.dilimap import download_dilimap
from ..sources.lincs import download_lincs
from ..sources.arrayexpress import download_arrayexpress
from ..sources.sra import download_sra
from ..sources.expression_atlas import download_expression_atlas
from ..sources.dilirank import download_dilirank

class BioDatasetDownloader:
    """
    Main Interface for the biofeatch package.
    Allows easy downloading of multi-omic datasets from biological array databases.
    """
    def __init__(self, email: str, output_dir: str = "./biological_data", organism: str = "Homo sapiens", tissue_type: Optional[List[str]] = None):
        if not email or "@" not in email:
            raise ValueError("A valid email address is required for NCBI API access.")
            
        self.email = email
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.organism = organism
        
        # Default to liver-centric terms if none provided, for backward compatibility
        self.tissue_type = tissue_type if tissue_type is not None else ["liver", "hepatocyte", "HepG2", "PHH", "hepatoma"]
        
    def fetch_from_all_sources(self, input_file: str, compound_col: str = "compound_name", sources: Optional[List[str]] = None):
        """
        Reads compounds from the input file and fetches data from the requested sources.
        """
        if sources is None:
            sources = ['GEO', 'TG-GATES']
            
        sources = [s.upper() for s in sources]
        
        compounds = parse_compound_list(input_file, compound_col)
        if not compounds:
            print("No valid compounds found. Please check your Excel/CSV file formatting.")
            return
            
        print(f"Loaded {len(compounds)} compounds to fetch data for.")
        
        for source in sources:
            if source == 'GEO':
                print("\n" + "="*50)
                print(f"Starting GEO Datasets Downloader ({self.organism})")
                print("="*50)
                geo_dir = self.output_dir / "GEO_Data"
                geo_dir.mkdir(exist_ok=True)
                download_geo(compounds, geo_dir, self.email, self.organism, self.tissue_type)
                
            elif source in ['TG-GATES', 'TGGATES', 'TG-GATE']:
                print("\n" + "="*50)
                print(f"Starting TG-GATEs OpenTox Downloader ({self.organism})")
                print("="*50)
                tggates_dir = self.output_dir / "TGGATES_Data"
                tggates_dir.mkdir(exist_ok=True)
                download_tggates(compounds, tggates_dir, self.organism, self.tissue_type)
                
            elif source == 'DILIMAP':
                print("\n" + "="*50)
                print(f"Starting DILImap Model Weights Downloader")
                print("="*50)
                dilimap_dir = self.output_dir / "DILIMAP_Data"
                dilimap_dir.mkdir(exist_ok=True)
                download_dilimap(compounds, dilimap_dir)
                
            elif source == 'LINCS':
                print("\n" + "="*50)
                print(f"Starting LINCS L1000 Module")
                print("="*50)
                lincs_dir = self.output_dir / "LINCS_L1000_Data"
                lincs_dir.mkdir(exist_ok=True)
                download_lincs(compounds, lincs_dir)
                
            elif source in ['AE', 'ARRAYEXPRESS', 'ARRAY_EXPRESS']:
                print("\n" + "="*50)
                print(f"Starting ArrayExpress Microarray Downloader ({self.organism})")
                print("="*50)
                ae_dir = self.output_dir / "ArrayExpress_Data"
                ae_dir.mkdir(exist_ok=True)
                download_arrayexpress(compounds, ae_dir, self.organism, self.tissue_type)
                
            elif source in ['SRA', 'RNASEQ', 'RNA-SEQ']:
                print("\n" + "="*50)
                print(f"Starting Sequence Read Archive (SRA) RNA-Seq Searcher ({self.organism})")
                print("="*50)
                sra_dir = self.output_dir / "SRA_RNASeq_Data"
                sra_dir.mkdir(exist_ok=True)
                download_sra(compounds, sra_dir, self.email, self.organism, self.tissue_type)
                
            elif source in ['ATLAS', 'EXPRESSION_ATLAS', 'EXPRESSIONATLAS']:
                print("\n" + "="*50)
                print(f"Starting Expression Atlas Bulk-RNA Downloader ({self.organism})")
                print("="*50)
                atlas_dir = self.output_dir / "Expression_Atlas_Data"
                atlas_dir.mkdir(exist_ok=True)
                download_expression_atlas(compounds, atlas_dir, self.organism, self.tissue_type)
                
            elif source in ['DILIRANK', 'DILI_RANK']:
                print("\n" + "="*50)
                print(f"Starting DILIrank Ground Truth Labels Downloader")
                print("="*50)
                dilirank_dir = self.output_dir / "DILIrank_Labels"
                dilirank_dir.mkdir(exist_ok=True)
                download_dilirank(compounds, dilirank_dir)
                
            else:
                print(f"Warning: Source '{source}' is not currently supported.")
                
        print("\nAll requested downloads completed successfully! Your data is in: " + str(self.output_dir.absolute()))
