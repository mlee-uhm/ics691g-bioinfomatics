import http.client
import os
import time
import warnings
from urllib.error import HTTPError, URLError

import numpy as np
from Bio import Entrez, SeqIO


def download_h5n_data(
    api_key,
    search_term,
    entries,
    output_path,
    batch_size=500,
    max_retries=3,
):
    """Fetch H5N nucleotide sequences in GenBank format from NCBI Entrez in batches."""
    if not api_key:
        raise ValueError("An NCBI API key is required to download from Entrez.")
    if entries <= 0:
        raise ValueError("entries must be a positive integer.")

    Entrez.api_key = api_key

    parent_dir = os.path.dirname(output_path)
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)

    temp_path = f"{output_path}.tmp"
    delay = 0.12  # Safely under NCBI's 10 requests/second limit with an API key

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Email address is not specified.*",
            category=UserWarning,
        )

        # 1. Run search on NCBI's History server
        with Entrez.esearch(
            db="nucleotide",
            term=search_term,
            retmax=0,
            usehistory="y",
        ) as search_handle:
            search_results = Entrez.read(search_handle)

        available = int(search_results["Count"])
        if available == 0:
            raise ValueError(f"No NCBI records found for search term: {search_term}")

        total = min(available, entries)
        webenv = search_results["WebEnv"]
        query_key = search_results["QueryKey"]
        print(
            f"Found {available} matching records; downloading {total} in batches of {batch_size}..."
        )

        # 2. Stream batches to a temp file and atomically rename on completion
        try:
            with open(temp_path, "w", encoding="utf-8") as f:
                for start in range(0, total, batch_size):
                    current_batch = min(batch_size, total - start)
                    end = start + current_batch
                    print(f"  Fetching records {start + 1}–{end} of {total}...")

                    gb_data = None
                    for attempt in range(1, max_retries + 1):
                        try:
                            with Entrez.efetch(
                                db="nucleotide",
                                rettype="gb",
                                retmode="text",
                                retstart=start,
                                retmax=current_batch,
                                webenv=webenv,
                                query_key=query_key,
                            ) as fetch_handle:
                                gb_data = fetch_handle.read()
                            break
                        except (HTTPError, URLError, http.client.IncompleteRead, OSError) as err:
                            if attempt == max_retries:
                                raise RuntimeError(
                                    f"Failed to fetch records {start + 1}–{end} after {max_retries} attempts."
                                ) from err
                            wait = 2 ** attempt
                            print(f"  Request error ({err}); retrying in {wait}s...")
                            time.sleep(wait)

                    if gb_data:
                        if not gb_data.endswith("\n"):
                            gb_data += "\n"
                        f.write(gb_data)

                    if end < total:
                        time.sleep(delay)

            os.replace(temp_path, output_path)
            print(f"Data downloaded successfully to {output_path}!")

        except Exception:
            if os.path.exists(temp_path):
                os.remove(temp_path)
            raise