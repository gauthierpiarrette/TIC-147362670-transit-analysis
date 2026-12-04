"""Archive response checks shared by the read-only network helpers."""
from __future__ import annotations

import csv
import io
import json
import math


def csv_rows(response, required=()):
    response.raise_for_status()
    body = response.text.lstrip("\ufeff \r\n\t")
    if not body or body.startswith(("<", "{", "[")):
        raise RuntimeError("Archive did not return a CSV table")
    reader = csv.DictReader(io.StringIO(body))
    fields = reader.fieldnames or []
    if not fields or not set(required).issubset(fields):
        raise RuntimeError(f"Unexpected CSV columns: {fields!r}; required {tuple(required)!r}")
    rows = list(reader)
    if any(None in row or any(v is None for v in row.values()) for row in rows):
        raise RuntimeError("Malformed CSV row")
    return rows


def vizier_tables(response):
    """Parse ASU-TSV tables separately so headers are not counted as matches."""
    response.raise_for_status()
    text = response.text
    if "#RESOURCE" not in text or "#ERROR" in text or "<html" in text.lower():
        raise RuntimeError("VizieR did not return a recognized TSV result")
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    tables, table = [], None
    i = 0
    while i < len(lines):
        if i + 2 < len(lines) and set(lines[i + 2].replace("\t", "").strip()) == {"-"}:
            table = dict(columns=lines[i].split("\t"), units=lines[i + 1].split("\t"), rows=[])
            tables.append(table)
            i += 3
            continue
        if table is None or len(lines[i].split("\t")) != len(table["columns"]):
            raise RuntimeError("Unrecognized VizieR TSV table layout")
        table["rows"].append(lines[i].split("\t"))
        i += 1
    return tables


def mast_rows(client, service, params, headers=None):
    """Fetch every reported page; HTTP/API errors are never interpreted as no matches.

    EXECUTING and malformed responses fail visibly instead of silently retrying an
    expensive query. The caller can record the failure and retry deliberately.
    """
    rows, seen = [], set()
    page = 1
    while True:
        req = dict(service=service, format="json", pagesize=2000, page=page, params=params)
        response = client.post("https://mast.stsci.edu/api/v0/invoke",
                               data={"request": json.dumps(req)}, headers=headers, timeout=180)
        response.raise_for_status()
        payload = response.json()
        if not isinstance(payload, dict) or payload.get("status") != "COMPLETE":
            status = payload.get("status", "missing") if isinstance(payload, dict) else "invalid response"
            raise RuntimeError(f"MAST {service}: status {status}")
        data = payload.get("data")
        if not isinstance(data, list) or not all(isinstance(row, dict) for row in data):
            raise RuntimeError(f"MAST {service}: missing or malformed data table")
        paging = payload.get("paging") or {}
        pages = paging.get("pagesFiltered", paging.get("pages"))
        if pages is None:
            if len(data) >= req["pagesize"]:
                raise RuntimeError(f"MAST {service}: full page without pagination metadata")
            pages = page
        pages = int(pages)
        signature = json.dumps(data, sort_keys=True)
        if signature in seen and data:
            raise RuntimeError(f"MAST {service}: server repeated a page")
        seen.add(signature)
        rows.extend(data)
        if page >= pages:
            return rows
        if not data or page >= 10000:
            raise RuntimeError(f"MAST {service}: incomplete pagination")
        page += 1


def json_safe(value):
    """Use JSON null for unavailable numeric diagnostics, never nonstandard NaN."""
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value
