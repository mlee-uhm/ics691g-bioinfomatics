"""Download H5Nx GenBank records from NCBI and load filtered sequences with metadata."""

from collections import Counter
from datetime import datetime, timezone
import http.client
import os
import re
import shutil
import time
import warnings
from urllib.error import HTTPError, URLError

import numpy as np
from Bio import Entrez, SeqIO

import phylo.config as config

def _extract_source_metadata(rec):
    """Extract host, country/region, and collection year from a GenBank record's source feature."""
    host, geo, year = "Unknown_Host", "Unknown_Region", None
    for feat in rec.features:
        if feat.type == "source":
            host = feat.qualifiers.get("host", [host])[0]
            # Keep only the country part of e.g. "USA: Iowa"
            raw_geo = feat.qualifiers.get("geo_loc_name", feat.qualifiers.get("country", [geo]))[0]
            geo = raw_geo.split(":")[0].strip()
            raw_date = feat.qualifiers.get("collection_date", [""])[0]
            year_match = re.search(r"\b((?:19|20)\d{2})\b", raw_date)
            if year_match:
                year = int(year_match.group(1))
            break
    return host, geo, year


# Influenza strain names look like A/chicken/Iowa/22-003125-001/2022, sometimes with a
# trailing subtype in parentheses. Used to pair the same isolate across genome segments.
_STRAIN_RE = re.compile(r"\b([AB]/[^()\[\],;]*?/(?:19|20)\d{2}(?:-\d+)?)", re.IGNORECASE)


def extract_strain(rec):
    """Return a normalized strain name for a GenBank record, or None if it has none.

    Prefers the source feature's /strain (or /isolate) qualifier and falls back to the
    strain pattern inside the record description. The returned name is the key used to
    match the same isolate across different genome segments, so it is case-folded and
    stripped of whitespace.
    """
    raw = None
    for feat in rec.features:
        if feat.type == "source":
            for qual in ("strain", "isolate"):
                if qual in feat.qualifiers:
                    raw = feat.qualifiers[qual][0]
                    break
            break

    if not raw:
        match = _STRAIN_RE.search(rec.description)
        if match:
            raw = match.group(1)

    if not raw:
        return None

    name = raw.strip()
    # Drop a trailing subtype such as "(H5N1)" and collapse internal whitespace
    name = re.sub(r"\s*\([^)]*\)\s*$", "", name)
    name = re.sub(r"\s+", " ", name).strip()
    if not name or name.lower() in ("unknown", "n/a", "none"):
        return None
    return name.lower()


def _summarize_genbank_file(path):
    """Scan a downloaded GenBank file once to collect summary statistics for the file header."""
    record_count = 0
    lengths = []
    hosts = Counter()
    geos = Counter()
    years = []

    for rec in SeqIO.parse(path, "genbank"):
        record_count += 1
        lengths.append(len(rec.seq))
        host, geo, year = _extract_source_metadata(rec)
        hosts[host] += 1
        geos[geo] += 1
        if year is not None:
            years.append(year)

    length_arr = np.array(lengths, dtype=int) if lengths else np.array([0], dtype=int)
    return {
        "record_count": record_count,
        "min_bp": int(length_arr.min()),
        "median_bp": float(np.median(length_arr)),
        "max_bp": int(length_arr.max()),
        "unique_hosts": len(hosts),
        "top_hosts": hosts.most_common(5),
        "unique_geos": len(geos),
        "top_geos": geos.most_common(5),
        "year_range": f"{min(years)}-{max(years)}" if years else "Unknown",
    }


def _format_top_counts(counter_items):
    """Format [(name, count), ...] as 'name (count), ...' for log lines."""
    if not counter_items:
        return "None"
    return ", ".join(f"{name} ({count})" for name, count in counter_items)


def _build_metadata_header(
    *,
    search_term,
    available,
    requested,
    summary,
    elapsed_sec,
    file_size_mb,
):
    """Build a GenBank-safe preamble header (no line starts with 'LOCUS')."""
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    lines = [
        "================================================================================",
        "NCBI GENBANK DOWNLOAD METADATA",
        "--------------------------------------------------------------------------------",
        f"Downloaded (UTC)  : {timestamp}",
        f"Search Term       : {search_term}",
        f"NCBI Matches      : {available}",
        f"Requested Entries : {requested}",
        f"Records Written   : {summary['record_count']}",
        f"Download Time     : {elapsed_sec:.2f} s",
        f"Payload Size      : {file_size_mb:.2f} MB",
        f"Sequence Lengths  : min={summary['min_bp']} bp, median={summary['median_bp']:.0f} bp, max={summary['max_bp']} bp",
        f"Collection Years  : {summary['year_range']}",
        f"Unique Hosts      : {summary['unique_hosts']} | Top: {_format_top_counts(summary['top_hosts'])}",
        f"Unique Regions    : {summary['unique_geos']} | Top: {_format_top_counts(summary['top_geos'])}",
        "================================================================================",
        "",
    ]
    return "\n".join(lines) + "\n"


def read_download_metadata(path, max_lines=40):
    """Read and return the preamble header before the first LOCUS record, if present."""
    header_lines = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for _ in range(max_lines):
            line = f.readline()
            if not line or line.startswith("LOCUS"):
                break
            header_lines.append(line.rstrip("\n"))
    text = "\n".join(header_lines).strip()
    return text or None


def download_h5n_data(
    api_key,
    search_term,
    entries,
    output_path,
    email=None,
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

    if entries <= 0:
        raise ValueError("Entries must be a positive integer.")

    # An API key is optional: NCBI allows 10 requests/s with a key and 3 requests/s without
    if api_key:
        Entrez.api_key = api_key
        delay = 0.12
    else:
        print("No NCBI_API_KEY set; downloading at NCBI's slower 3 requests/second limit.")
        delay = 0.34
    # NCBI asks for a contact address so it can warn you before blocking heavy usage.
    # Taken from --email, else the NCBI_EMAIL environment variable (see phylo/config.py).
    ncbi_email = email or config.NCBI_EMAIL
    if ncbi_email:
        Entrez.email = ncbi_email
        print(f"Identifying to NCBI as {ncbi_email}.")
    else:
        print(
            "Tip: set NCBI_EMAIL (in .env or your shell) or pass --email so NCBI can contact "
            "you about heavy usage instead of blocking you."
        )

    # Make a data directory if it doesn't already exist
    parent_dir = os.path.dirname(output_path)
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)

    raw_temp_path = f"{output_path}.raw.tmp"
    final_temp_path = f"{output_path}.tmp"
    t_start = time.perf_counter()

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Email address is not specified.*",
            category=UserWarning,
        )

        # Run the search once on NCBI's history server, then page through results with efetch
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

        try:
            with open(raw_temp_path, "w", encoding="utf-8") as f:
                for start in range(0, total, batch_size):
                    current_batch = min(batch_size, total - start)
                    end = start + current_batch
                    print(f"  Fetching records {start + 1}–{end} of {total}...")

                    # Retry each batch with exponential backoff on network errors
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

            # Summarize downloaded data and prepend metadata header to final output file
            elapsed_sec = time.perf_counter() - t_start
            file_size_mb = os.path.getsize(raw_temp_path) / (1024 * 1024)
            summary = _summarize_genbank_file(raw_temp_path)
            header = _build_metadata_header(
                search_term=search_term,
                available=available,
                requested=entries,
                summary=summary,
                elapsed_sec=elapsed_sec,
                file_size_mb=file_size_mb,
            )

            with open(final_temp_path, "w", encoding="utf-8") as out_f:
                out_f.write(header)
                with open(raw_temp_path, "r", encoding="utf-8") as raw_f:
                    shutil.copyfileobj(raw_f, out_f)

            # Atomic rename so a crash never leaves a half-written dataset behind
            os.replace(final_temp_path, output_path)
            print(f"Data downloaded successfully to {output_path}!")

        except Exception:
            if os.path.exists(final_temp_path):
                os.remove(final_temp_path)
            raise
        finally:
            if os.path.exists(raw_temp_path):
                os.remove(raw_temp_path)


def _matches_segment(rec, segment):
    """
    Strictly verify that a GenBank record belongs to the requested homologous segment.
    Checks source/segment qualifier first, then CDS product annotations, then description.
    """
    spec = config.SEGMENTS[segment]
    target_num = spec["segment_num"]
    target_kws = spec["keywords"]

    # 1. The /segment qualifier is the most reliable signal
    for feat in rec.features:
        if feat.type == "source" and "segment" in feat.qualifiers:
            raw_seg = feat.qualifiers["segment"][0].strip()
            match = re.search(r"\b([1-8])\b", raw_seg)
            if match:
                return match.group(1) == target_num
            if raw_seg.upper() == segment:
                return True

    # 2. Otherwise, check the protein names of the coding sequences
    cds_products = [
        p.lower()
        for feat in rec.features
        if feat.type == "CDS"
        for p in feat.qualifiers.get("product", [])
    ]
    if cds_products:
        if any(kw in prod for prod in cds_products for kw in target_kws):
            return True
        for other_seg, other_spec in config.SEGMENTS.items():
            if other_seg != segment and any(
                kw in prod for prod in cds_products for kw in other_spec["keywords"]
            ):
                return False

    # 3. Last resort: the record description
    desc = rec.description.lower()
    seg_match = re.search(r"segment\s+([1-8])\b", desc)
    if seg_match:
        return seg_match.group(1) == target_num

    return any(kw in desc for kw in target_kws)


def load_segment_records(
    path, segment=config.DEFAULT_SEGMENT, max_records=None, length_tolerance=0.15, verbose=True
):
    """
    Load one segment's records from a GenBank file, filtered to homologous full-length entries.

    This is the record-level loader behind `load_genbank`; it additionally keeps the strain
    name of each record, which is what lets the same isolate be matched across segments.

    Returns:
        Tuple of (records, length_stats), where records is a list of dicts with keys
        id, strain, seq, host, geo, year.
    """
    seg = segment.upper()
    if seg not in config.SEGMENTS:
        raise ValueError(f"Unknown segment '{segment}'. Choose from: {list(config.SEGMENTS)}")

    # Print embedded download metadata if present (useful in Slurm .out logs on cached runs)
    if verbose:
        header = read_download_metadata(path)
        if header:
            print(header)

    records = []
    seen_ids = set()
    total_scanned = 0

    # Keep records of the requested segment, skipping duplicate accessions
    for rec in SeqIO.parse(path, "genbank"):
        total_scanned += 1
        if rec.id in seen_ids:
            continue
        if _matches_segment(rec, seg):
            records.append(rec)
            seen_ids.add(rec.id)
            if max_records is not None and len(records) >= max_records:
                break

    if not records:
        raise ValueError(
            f"No records matched segment '{seg}' out of {total_scanned} records in {path}."
        )

    # Drop partial and unusually long sequences: keep those near the median length
    raw_lengths = np.array([len(r.seq) for r in records], dtype=float)
    median_raw = float(np.median(raw_lengths))
    lo, hi = median_raw * (1.0 - length_tolerance), median_raw * (1.0 + length_tolerance)
    records = [r for r in records if lo <= len(r.seq) <= hi]

    if len(records) < 2:
        raise ValueError(
            f"Fewer than 2 sequences remained after length filtering "
            f"([{lo:.0f}, {hi:.0f}] bp around median {median_raw:.0f} bp)."
        )

    # Convert each record to a plain dict with its sequence and metadata
    entries = []
    host_counts, geo_counts = Counter(), Counter()
    for rec in records:
        host, geo, year = _extract_source_metadata(rec)
        entries.append(
            {
                "id": rec.id,
                "strain": extract_strain(rec),
                "seq": str(rec.seq).upper(),
                "host": host,
                "geo": geo,
                "year": year,
            }
        )
        host_counts[host] += 1
        geo_counts[geo] += 1

    kept_lengths = np.array([len(e["seq"]) for e in entries], dtype=int)
    length_stats = {
        "segment": seg,
        "scanned": total_scanned,
        "count": len(entries),
        "min_bp": int(kept_lengths.min()),
        "median_bp": float(np.median(kept_lengths)),
        "mean_bp": float(kept_lengths.mean()),
        "max_bp": int(kept_lengths.max()),
        "with_strain": sum(1 for e in entries if e["strain"]),
    }

    if verbose:
        print(
            f"Kept {length_stats['count']} {seg} sequences "
            f"(scanned {total_scanned}; length min={length_stats['min_bp']} bp, "
            f"median={length_stats['median_bp']:.0f} bp, max={length_stats['max_bp']} bp; "
            f"{length_stats['with_strain']} with a parsable strain name)."
        )
        print(f"Filtered Hosts   : {len(host_counts)} unique | Top: {_format_top_counts(host_counts.most_common(5))}")
        print(f"Filtered Regions : {len(geo_counts)} unique | Top: {_format_top_counts(geo_counts.most_common(5))}")

    return entries, length_stats


def load_genbank(path, segment=config.DEFAULT_SEGMENT, max_records=None, length_tolerance=0.15):
    """
    Load and filter homologous sequences and metadata from a local GenBank file.

    Returns:
        Tuple of (ids, seqs, host_by_id, geo_by_id, length_stats).
    """
    entries, length_stats = load_segment_records(
        path, segment=segment, max_records=max_records, length_tolerance=length_tolerance
    )
    ids = [e["id"] for e in entries]
    seqs = [e["seq"] for e in entries]
    host_by_id = {e["id"]: e["host"] for e in entries}
    geo_by_id = {e["id"]: e["geo"] for e in entries}
    return ids, seqs, host_by_id, geo_by_id, length_stats