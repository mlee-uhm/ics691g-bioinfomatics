"""Project-wide settings: NCBI credentials, segment definitions and default parameters."""

import os

# NCBI Entrez settings (read from the environment to keep personal details off GitHub).
# Put them in .env (gitignored) or export them before running:
#   export NCBI_EMAIL=you@hawaii.edu
#   export NCBI_API_KEY=your_key_here
NCBI_API_KEY = os.getenv("NCBI_API_KEY")
NCBI_EMAIL = os.getenv("NCBI_EMAIL")
BASE_ORGANISM_QUERY = "Alphainfluenzavirus[Organism] AND H5N*[All Fields]"

# Homologous Influenza A viral genome segment definitions.
# segment_num: GenBank /segment number; keywords: CDS product names used to confirm a
# record's segment; ncbi_filter: the Title clause added to the Entrez search.
SEGMENTS = {
    "PB2": {
        "segment_num": "1",
        "keywords": ("polymerase pb2", "pb2"),
        "ncbi_filter": '(PB2[Title] OR "segment 1"[Title])',
    },
    "PB1": {
        "segment_num": "2",
        "keywords": ("polymerase pb1", "pb1"),
        "ncbi_filter": '(PB1[Title] OR "segment 2"[Title])',
    },
    "PA": {
        "segment_num": "3",
        "keywords": ("polymerase pa", "polymerase acidic"),
        "ncbi_filter": '(PA[Title] OR "segment 3"[Title])',
    },
    "HA": {
        "segment_num": "4",
        "keywords": ("hemagglutinin",),
        "ncbi_filter": '(hemagglutinin[Title] OR "segment 4"[Title])',
    },
    "NP": {
        "segment_num": "5",
        "keywords": ("nucleoprotein", "nucleocapsid protein"),
        "ncbi_filter": '(nucleoprotein[Title] OR nucleocapsid[Title] OR "segment 5"[Title])',
    },
    "NA": {
        "segment_num": "6",
        "keywords": ("neuraminidase",),
        "ncbi_filter": '(neuraminidase[Title] OR "segment 6"[Title])',
    },
    "MP": {
        "segment_num": "7",
        "keywords": ("matrix protein",),
        "ncbi_filter": '("matrix protein"[Title] OR "segment 7"[Title])',
    },
    "NS": {
        "segment_num": "8",
        "keywords": ("nonstructural protein", "nuclear export protein"),
        "ncbi_filter": '("nonstructural protein"[Title] OR "segment 8"[Title])',
    },
}

# Defaults
DEFAULT_SEGMENT = "HA"
DEFAULT_ENTRIES = 100
DATA_DIR = "data"
DEFAULT_LENGTH_TOLERANCE = 0.15  # keep sequences within +/-15% of the median length
DEFAULT_K_MER_SIZE = 11


def build_search_term(segment=DEFAULT_SEGMENT):
    """Build a segment-specific NCBI Entrez search query."""
    seg = segment.upper()
    if seg not in SEGMENTS:
        raise ValueError(f"Unknown segment '{segment}'. Choose from: {list(SEGMENTS)}")
    return f"{BASE_ORGANISM_QUERY} AND {SEGMENTS[seg]['ncbi_filter']}"


def get_data_path(entries, segment=DEFAULT_SEGMENT):
    """Build the default GenBank file path for a given segment and entry count."""
    return os.path.join(DATA_DIR, f"h5n_{segment.lower()}_{entries}.gb")