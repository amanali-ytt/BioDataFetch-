import re

# Common pharmaceutical salt suffixes and prefixes
COMMON_SALTS = [
    "sodium", "hydrochloride", "potassium", "sulfate", "sulphate", "mesylate", 
    "maleate", "hydrate", "calcium", "chloride", "bromide", "acetate", 
    "citrate", "tartrate", "phosphate", "diphosphate", "nitrate", "besylate", 
    "fumarate", "succinate", "lactate", "malate", "aspartate", "glutamate",
    "benzoate", "salicylate", "oleate", "stearate", "palmitate", "laurate"
]

def get_base_compound(compound: str) -> str:
    """
    Strips common pharmaceutical salts and counterions from a compound name
    to extract the active Base Chemical Name.
    E.g., "Diclofenac sodium" -> "Diclofenac"
    """
    base = compound.strip()
    
    # Strip common suffixes (e.g., "Drugname hydrochloride")
    for salt in COMMON_SALTS:
        # Regex to match the salt strictly as a whole word at the end of the string
        pattern = re.compile(rf'\b{salt}\b', re.IGNORECASE)
        base = pattern.sub('', base).strip()
        
    # Strip common prefixes (e.g., "Sodium drugname")
    for salt in COMMON_SALTS:
        pattern = re.compile(rf'^{salt}\b', re.IGNORECASE)
        base = pattern.sub('', base).strip()
        
    # Strip IUPAC/Structural numerics and stereo tags from the beginning
    # Examples: "1,4-Butanediol", "(1R)-camphor"
    # Matches patterns like numbers, commas, and small stereo labels bound by parenthesis
    structural_pattern = re.compile(r'^([0-9\,\-]+|\([A-Za-z0-9\,\-]+\))\s*-\s*', re.IGNORECASE)
    base = structural_pattern.sub('', base).strip()
    
    # Clean any lingering trailing/leading hyphens or spaces left by the subtractions
    base = base.strip('- ')
        
    return base if base else compound

def build_aliased_query(compound: str, field_format: str = '"{term}"[All Fields]') -> str:
    """
    Builds an OR query for APIs using both the strict compound and its base.
    E.g. turn "Diclofenac sodium" into '("Diclofenac sodium"[All Fields] OR "Diclofenac"[All Fields])'
    """
    base = get_base_compound(compound)
    strict_query = field_format.format(term=compound)
    
    if base.lower() == compound.lower():
        # No salt detected, just return the strict query
        return strict_query
        
    base_query = field_format.format(term=base)
    return f"({strict_query} OR {base_query})"
