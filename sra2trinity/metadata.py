"""Retrieve run metadata from NCBI SRA (E-utilities runinfo) with an ENA Portal API fallback."""

from __future__ import annotations

import csv
import io
import logging
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FIELDS = ("run_accession,experiment_accession,study_accession,sample_accession,secondary_sample_accession,"
              "library_name,library_layout,library_strategy,library_source,library_selection,"
              "instrument_platform,instrument_model,read_count,base_count,scientific_name,tax_id,"
              "sample_alias,sample_title,sra_bytes,fastq_bytes")

# Unified column names in the metadata report
REPORT_COLUMNS = ["Run", "Sample_name", "Metadata_source", "LibraryLayout", "Platform", "Model",
                  "LibraryStrategy", "LibrarySource", "LibrarySelection", "LibraryName", "spots", "bases",
                  "avgLength", "size_MB", "Experiment", "SRAStudy", "BioProject", "BioSample", "Sample",
                  "SampleName", "ScientificName", "TaxID", "Organism_user", "Tissue_user", "Condition_user",
                  "Replicate_user", "Layout_user"]


def _get(url: str, params: dict, timeout: int, retries: int, logger: logging.Logger,
         post: bool = False) -> str:
    data = urllib.parse.urlencode(params)
    last = None
    for attempt in range(1, retries + 1):
        try:
            if post:
                req = urllib.request.Request(url, data=data.encode(), method="POST")
            else:
                req = urllib.request.Request(f"{url}?{data}")
            req.add_header("User-Agent", "sra2trinity/1.0 (python urllib)")
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as exc:
            last = exc
            logger.warning("Metadata request failed (attempt %d/%d): %s", attempt, retries, exc)
            if 400 <= exc.code < 500 and exc.code != 429:
                break  # not transient
            time.sleep(min(2 ** attempt, 20))
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as exc:
            last = exc
            logger.warning("Metadata request failed (attempt %d/%d): %s", attempt, retries, exc)
            time.sleep(min(2 ** attempt, 20))
    raise RuntimeError(f"Request to {url} failed after {retries} attempts: {last}")


def fetch_ncbi_runinfo(accessions: list[str], cfg: dict, logger: logging.Logger) -> dict[str, dict]:
    """esearch (history) + efetch rettype=runinfo for a batch of run accessions."""
    m = cfg["metadata"]
    base = {"db": "sra", "tool": "sra2trinity"}
    if m.get("email"):
        base["email"] = m["email"]
    key = m.get("api_key") or os.environ.get("NCBI_API_KEY", "")
    if key:
        base["api_key"] = key
    pause = 0.12 if key else 0.4
    out: dict[str, dict] = {}
    bs = int(m.get("batch_size", 100))
    for i in range(0, len(accessions), bs):
        batch = accessions[i:i + bs]
        # Plain accession terms match run accessions in the SRA Entrez index (the same query the SRA
        # web search uses); "[Accession]"-qualified terms can return nothing for runs.
        term = " OR ".join(batch)
        es = _get(EUTILS + "esearch.fcgi", {**base, "term": term, "usehistory": "y", "retmax": 0},
                  m["timeout_s"], m["retries"], logger, post=len(term) > 1900)
        time.sleep(pause)
        we = re.search(r"<WebEnv>(\S+?)</WebEnv>", es)
        qk = re.search(r"<QueryKey>(\d+)</QueryKey>", es)
        cnt = re.search(r"<Count>(\d+)</Count>", es)
        if not (we and qk) or (cnt and cnt.group(1) == "0"):
            logger.warning("NCBI esearch returned no records for batch starting %s", batch[0])
            continue
        txt = _get(EUTILS + "efetch.fcgi", {**base, "WebEnv": we.group(1), "query_key": qk.group(1),
                                            "rettype": "runinfo", "retmode": "csv"},
                   m["timeout_s"], m["retries"], logger)
        time.sleep(pause)
        got = 0
        for row in csv.DictReader(io.StringIO(txt.lstrip("\ufeff"))):
            run = (row.get("Run") or "").strip()
            if run in batch:  # runinfo of an experiment can list sibling runs: keep requested only
                row["Metadata_source"] = "NCBI_runinfo"
                out[run] = row
                got += 1
        if not got:
            logger.warning("NCBI efetch runinfo returned no rows for the requested runs; esearch count %s; "
                           "first 300 characters of the response: %r",
                           cnt.group(1) if cnt else "?", txt[:300])
    return out


def fetch_ena(accessions: list[str], cfg: dict, logger: logging.Logger) -> dict[str, dict]:
    m = cfg["metadata"]
    out: dict[str, dict] = {}
    for acc in accessions:
        try:
            txt = _get(ENA_FILEREPORT, {"accession": acc, "result": "read_run", "fields": ENA_FIELDS,
                                         "format": "tsv"}, m["timeout_s"], m["retries"], logger)
        except RuntimeError as exc:
            logger.warning("ENA lookup failed for %s: %s", acc, exc)
            continue
        for r in csv.DictReader(io.StringIO(txt), delimiter="\t"):
            if r.get("run_accession") != acc:
                continue
            sra_bytes = r.get("sra_bytes", "").split(";")[0]
            if not sra_bytes.isdigit():  # rough proxy for the download size
                fq = [int(x) for x in r.get("fastq_bytes", "").split(";") if x.isdigit()]
                sra_bytes = str(sum(fq)) if fq else ""
            out[acc] = {
                "Run": acc, "Metadata_source": "ENA_portal",
                "LibraryLayout": r.get("library_layout", ""), "Platform": r.get("instrument_platform", ""),
                "Model": r.get("instrument_model", ""), "LibraryStrategy": r.get("library_strategy", ""),
                "LibrarySource": r.get("library_source", ""), "LibrarySelection": r.get("library_selection", ""),
                "LibraryName": r.get("library_name", ""), "spots": r.get("read_count", ""),
                "bases": r.get("base_count", ""), "Experiment": r.get("experiment_accession", ""),
                "SRAStudy": r.get("study_accession", ""), "BioSample": r.get("sample_accession", ""),
                "Sample": r.get("secondary_sample_accession", ""), "SampleName": r.get("sample_alias", ""),
                "ScientificName": r.get("scientific_name", ""), "TaxID": r.get("tax_id", ""),
                "size_MB": f"{int(sra_bytes) / 1e6:.0f}" if sra_bytes.isdigit() else "",
            }
    return out


def retrieve_metadata(accessions: list[str], cfg: dict, logger: logging.Logger) -> dict[str, dict]:
    meta: dict[str, dict] = {}
    if not accessions or not cfg["metadata"].get("fetch_ncbi", True):
        return meta
    try:
        meta = fetch_ncbi_runinfo(accessions, cfg, logger)
        logger.info("NCBI runinfo retrieved for %d/%d accessions", len(meta), len(accessions))
    except Exception as exc:  # noqa: BLE001
        logger.warning("NCBI metadata retrieval failed: %s", exc)
    missing = [a for a in accessions if a not in meta]
    if missing and cfg["metadata"].get("fallback_ena", True):
        ena = fetch_ena(missing, cfg, logger)
        meta.update(ena)
        if ena:
            logger.info("ENA metadata retrieved for %d accessions", len(ena))
    still = [a for a in accessions if a not in meta]
    if still:
        logger.warning("No remote metadata for: %s (layout will be inferred from the extracted files)",
                       ", ".join(still))
    return meta


def metadata_row(sample) -> dict:
    nm = sample.ncbi_meta or {}
    um = sample.user_meta or {}
    row = {c: nm.get(c, "") for c in REPORT_COLUMNS}
    row["Run"] = sample.accession
    row["Sample_name"] = sample.name
    row["Metadata_source"] = nm.get("Metadata_source", "none")
    row["Organism_user"] = um.get("organism", "")
    row["Tissue_user"] = um.get("tissue", "")
    row["Condition_user"] = um.get("condition", "")
    row["Replicate_user"] = um.get("replicate", "")
    row["Layout_user"] = um.get("layout", "")
    return row
