import os

# NCBI Entrez settings (read from environment variable to keep secrets off GitHub)
NCBI_API_KEY = os.getenv("NCBI_API_KEY")
SEARCH_TERM = "Alphainfluenzavirus[Organism] AND H5N*[All Fields]"

# Default dataset parameters
DEFAULT_ENTRIES = 100
DATA_DIR = "data"

# Default filtering & algorithm parameters
DEFAULT_PRODUCT_KEYWORD = None
DEFAULT_LENGTH_TOLERANCE = 0.30
DEFAULT_K_MER_SIZE = 5


def get_data_path(entries):
    """Build the default GenBank file path for a given entry count."""
    return os.path.join(DATA_DIR, f"h5n_toy_data_{entries}.gb")