import http.client
import os
import re
import time
import warnings
from urllib.error import HTTPError, URLError

import numpy as np
from Bio import Entrez, SeqIO

import config

def download_h5n_data(
    api_key,
    search_term,
    entries,
    output_path,
    force=False,
    batch_size=500,
    max_retries=3,
):
    """Fetch H5N nucleotide sequences in GenBank format from NCBI Entrez in batches."""
    if os.path.exists(output_path) and not force:
        print(
            f"Dataset already exists at {output_path}. "
            "Skipping download (pass --force-download to overwrite)."
        )
        return

    # Check for an API key and if we have entries
    if not api_key:
        raise ValueError("An NCBI API key is required to download from Entrez.")
    if entries <= 0:
        raise ValueError("Entries must be a positive integer.")

    Entrez.api_key = api_key

    # Make a data directory if it doesn't already exist
    parent_dir = os.path.dirname(output_path)
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)

    temp_path = f"{output_path}.tmp"
    delay = 0.12  # Safely under NCBI's 10 requests/second limit with an API key

    # Check for warnings
    with warnings.catch_warnings():
    
        warnings.filterwarnings(
            "ignore",
            message="Email address is not specified.*",
            category=UserWarning,
        )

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

        try: # Write data to file
            with open(temp_path, "w", encoding="utf-8") as f:
                # Download the data in batches
                for start in range(0, total, batch_size):
                    # Log
                    current_batch = min(batch_size, total - start)
                    end = start + current_batch
                    print(f"  Fetching records {start + 1}–{end} of {total}...")

                    gb_data = None

                    # Attempt to actually download the data
                    for attempt in range(1, max_retries + 1):
                        try: # Check for a network error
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

                        # Wait and try again in the case of an error
                        except (HTTPError, URLError, http.client.IncompleteRead, OSError) as err: 
                            if attempt == max_retries:
                                raise RuntimeError(
                                    f"Failed to fetch records {start + 1}–{end} after {max_retries} attempts."
                                ) from err
                            wait = 2 ** attempt
                            print(f"  Request error ({err}); retrying in {wait}s...")
                            time.sleep(wait)

                    # Ensure data ends with newline, so that it doesn't distrupt next batch
                    if gb_data:
                        if not gb_data.endswith("\n"):
                            gb_data += "\n"
                        f.write(gb_data)

                    # Do the next batch after a delay
                    if end < total:
                        time.sleep(delay)

            # Change it from a temp file once completed with the download
            os.replace(temp_path, output_path)
            print(f"Data downloaded successfully to {output_path}!")

        except Exception: # In case of a failed download, remove the file
            if os.path.exists(temp_path):
                os.remove(temp_path)
            raise


def _matches_segment(rec, segment):
    """
    Strictly verify that a GenBank record belongs to the requested homologous segment.
    Checks source/segment qualifier first, then CDS product annotations, then description.
    """
    spec = config.SEGMENTS[segment]
    target_num = spec["segment_num"]
    target_kws = spec["keywords"]

    # Check the source/segement section of the header
    for feat in rec.features:
        if feat.type == "source" and "segment" in feat.qualifiers:
            raw_seg = feat.qualifiers["segment"][0].strip()
            match = re.search(r"\b([1-8])\b", raw_seg)
            if match:
                return match.group(1) == target_num
            if raw_seg.upper() == segment:
                return True

    # Check the CDS section of the header
    cds_products = [
        p.lower()
        for feat in rec.features
        if feat.type == "CDS"
        for p in feat.qualifiers.get("product", [])
    ]
    if cds_products:
        if any(kw in prod for prod in cds_products for kw in target_kws):
            return True
        # Reject if CDS explicitly names another segment's gene product
        for other_seg, other_spec in config.SEGMENTS.items():
            if other_seg != segment and any(
                kw in prod for prod in cds_products for kw in other_spec["keywords"]
            ):
                return False

    # Check the record description (only when no conflicting segment tag appears)
    desc = rec.description.lower()
    seg_match = re.search(r"segment\s+([1-8])\b", desc)
    if seg_match:
        return seg_match.group(1) == target_num

    return any(kw in desc for kw in target_kws)


def load_genbank(path, segment=config.DEFAULT_SEGMENT, max_records=None, length_tolerance=0.15):
    """
    Load and filter homologous sequences and metadata from a local GenBank file.

    Returns:
        Tuple of (ids, seqs, host_by_id, geo_by_id, length_stats).
    """
    # Check if the segments are from 1-8
    seg = segment.upper()
    if seg not in config.SEGMENTS:
        raise ValueError(f"Unknown segment '{segment}'. Choose from: {list(config.SEGMENTS)}")

    records = []
    seen_ids = set()
    total_scanned = 0

    
    for rec in SeqIO.parse(path, "genbank"):
        total_scanned += 1
        if rec.id in seen_ids: # Check if we have already seen it, to avoid duplicates
            continue
        if _matches_segment(rec, seg): # Keep track of the ones we have seen
            records.append(rec)
            seen_ids.add(rec.id)
            if max_records is not None and len(records) >= max_records: # Stop early
                break

    # Check to make sure we have records
    if not records:
        raise ValueError(
            f"No records matched segment '{seg}' out of {total_scanned} records in {path}."
        )

    # Remove partial fragments
    raw_lengths = np.array([len(r.seq) for r in records], dtype=float)
    median_raw = float(np.median(raw_lengths))
    lo, hi = median_raw * (1.0 - length_tolerance), median_raw * (1.0 + length_tolerance)
    records = [r for r in records if lo <= len(r.seq) <= hi]

    # Ensure we have at least 2 sequences to compare them
    if len(records) < 2:
        raise ValueError(
            f"Fewer than 2 sequences remained after length filtering "
            f"([{lo:.0f}, {hi:.0f}] bp around median {median_raw:.0f} bp)."
        )

    # Extract information from header
    ids, seqs, host_by_id, geo_by_id = [], [], {}, {}
    for rec in records:
        host, geo = "Unknown_Host", "Unknown_Region" # Default to unknown
        for feat in rec.features:
            if feat.type == "source": # Update the values, since source has info
                host = feat.qualifiers.get("host", [host])[0]
                geo = feat.qualifiers.get("geo_loc_name", feat.qualifiers.get("country", [geo]))[0]
                geo = geo.split(":")[0].strip()
                break
        # Update our information
        ids.append(rec.id)
        seqs.append(str(rec.seq).upper())
        host_by_id[rec.id] = host
        geo_by_id[rec.id] = geo

    # Calculate statistics on the cleaned data
    kept_lengths = np.array([len(s) for s in seqs], dtype=int)
    length_stats = {
        "segment": seg,
        "scanned": total_scanned,
        "count": len(ids),
        "min_bp": int(kept_lengths.min()),
        "median_bp": float(np.median(kept_lengths)),
        "mean_bp": float(kept_lengths.mean()),
        "max_bp": int(kept_lengths.max()),
    }

    # Display results of the data
    print(
        f"Kept {length_stats['count']} {seg} sequences "
        f"(scanned {total_scanned}; length min={length_stats['min_bp']} bp, "
        f"median={length_stats['median_bp']:.0f} bp, max={length_stats['max_bp']} bp)."
    )

    # Return the information
    return ids, seqs, host_by_id, geo_by_id, length_stats