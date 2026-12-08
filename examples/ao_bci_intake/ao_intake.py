"""Reproduce the AO-BCI v4 release intake with Python's standard library."""

from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import urllib.request
import zipfile


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, payload):
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    pending.replace(path)


def download(url):
    with urllib.request.urlopen(url, timeout=25) as response:
        return response.read()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def tables(archive):
    members = [(PurePosixPath(info.filename), info) for info in archive.infolist() if not info.is_dir()]
    if sum(info.file_size for _, info in members) > 8_000_000:
        raise ValueError("Unexpected total uncompressed event size")
    if any(name.suffix != ".tsv" for name, _ in members):
        raise ValueError("Unexpected archive members")
    return members


def audit_events(raw):
    schemas = Counter()
    rows_per_table = Counter()
    subjects = set()
    runs_per_subject = Counter()
    codes_by_columns = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        members = tables(archive)
        for name, member in members:
            subject = next((part for part in name.parts if part.startswith("sub-") and "_" not in part), None)
            if subject is None:
                raise ValueError("Unknown participant naming convention")
            subjects.add(subject)
            runs_per_subject[subject] += 1
            parsed = csv.DictReader(io.StringIO(archive.read(member).decode("utf-8-sig")), delimiter="\t")
            schemas[tuple(parsed.fieldnames or ())] += 1
            count = 0
            for row in parsed:
                if None in row:
                    raise ValueError("Unexpected extra event columns")
                count += 1
                for field, code in row.items():
                    if field in {"value", "trial_type", "event", "event_type", "phase", "stim_type", "task", "action", "stim_file"}:
                        codes_by_columns.setdefault(field, Counter())[code] += 1
            rows_per_table[count] += 1
    return {
        "event_tables": len(members),
        "participant_keys": len(subjects),
        "tables_per_participant_histogram": Counter(runs_per_subject.values()),
        "column_schema": [{"columns": fields, "tables": count} for fields, count in schemas.items()],
        "rows_per_table_histogram": rows_per_table,
        "total_rows": sum(count * tables for count, tables in rows_per_table.items()),
        "observed_codes_by_column": codes_by_columns,
    }


def audit_code(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        if sum(member.file_size for member in archive.infolist()) > 1_000_000:
            raise ValueError("Unexpected total uncompressed code size")
        return [
            {"name": member.filename, "bytes": member.file_size, "sha256": digest(archive.read(member))}
            for member in archive.infolist()
            if not member.is_dir()
        ]


def read_json_sidecar(raw):
    try:
        return {"parsed": json.loads(raw)}
    except json.JSONDecodeError as error:
        return {
            "invalid_json": error.msg,
            "line": error.lineno,
            "column": error.colno,
        }


def main():
    protocol = Path("Protocol.json").read_bytes()
    plan = json.loads(protocol)
    start = {
        "phase": "running",
        "started_utc": utc_now(),
        "pid": os.getpid(),
        "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
        "unix_start_ticks": Path("/proc/self/stat").read_text().rsplit(")", 1)[1].split()[19],
        "protocol_sha256": digest(protocol),
        "code_sha256": digest(Path(__file__).read_bytes()),
    }
    atomic_json(Path("Execution.json"), start)
    try:
        api_response = json.loads(download(plan["metadata_url"]))
        if api_response["doi"] != plan["dataset_doi"]:
            raise ValueError("Wrong data release DOI")
        release_files = {file["name"]: file for file in api_response["files"]}
        original = {}
        verified = {}
        for filename, (md5, size) in plan["files"].items():
            item = release_files[filename]
            if item["size"] != size or item["computed_md5"] != md5:
                raise ValueError(f"Register changed for {filename}")
            raw = download(item["download_url"])
            if len(raw) != size or hashlib.md5(raw).hexdigest() != md5:
                raise ValueError(f"Bytes changed for {filename}")
            original[filename] = raw
            verified[filename] = {"id": item["id"], "size": size, "md5": md5, "sha256": digest(raw)}

        channel_rows = csv.DictReader(
            io.StringIO(original["task-motor-imagery_channels.tsv"].decode("gb18030")), delimiter="\t"
        )
        result = {
            "protocol_sha256": start["protocol_sha256"],
            "code_sha256": start["code_sha256"],
            "dataset_doi": api_response["doi"],
            "license_registry": api_response["license"],
            "inputs": verified,
            "dataset_description": read_json_sidecar(original["dataset_description.json"]),
            "event_dictionary": read_json_sidecar(original["task-motor-imagery_events.json"]),
            "eeg_dictionary": read_json_sidecar(original["task-motor-imagery_eeg.json"]),
            "channel_types": Counter(row["type"] for row in channel_rows),
            "events": audit_events(original["soucedata_events.zip"]),
            "code_members": audit_code(original["code.zip"]),
        }
        atomic_json(Path("Native-Audit.json"), result)
        receipt = {
            **start,
            "phase": "completed",
            "completed_utc": utc_now(),
            "output_sha256": digest(Path("Native-Audit.json").read_bytes()),
        }
        atomic_json(Path("Completion.json"), receipt)
        atomic_json(Path("Execution.json"), receipt)
    except Exception:
        atomic_json(Path("Execution.json"), {**start, "phase": "failed", "failed_utc": utc_now()})
        raise


if __name__ == "__main__":
    main()
