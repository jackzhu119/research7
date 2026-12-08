"""Audit released BrainVision event structure with no accesses to waveform files."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import re
from urllib.request import urlopen

ACCESS = "https://phys-techsciences.datastations.nl/api/access/datafile/"


def now():
    return datetime.now(timezone.utc).isoformat()


def save(path, value):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def sections(text):
    result = {}
    current = {}
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("[") and line.endswith("]"):
            current = result.setdefault(line[1:-1], {})
        if "=" in line and not line.startswith((";", "#")):
            key, value = line.split("=", 1)
            current[key.strip()] = value.strip()
    return result


def get(entry):
    path = Path("source") / (str(entry["file_id"]) + entry["kind"])
    if not path.exists():
        with urlopen(ACCESS + str(entry["file_id"]), timeout=35) as response:
            raw = response.read(entry["bytes"] + 1)
        if len(raw) != entry["bytes"] or hashlib.sha1(raw).hexdigest() != entry["sha1"]:
            raise ValueError(f"Published bytes mismatch for file ID {entry['file_id']}")
        pending = path.with_suffix(".pending")
        pending.write_bytes(raw)
        pending.replace(path)
    raw = path.read_bytes()
    if len(raw) != entry["bytes"] or hashlib.sha1(raw).hexdigest() != entry["sha1"]:
        raise ValueError(f"Cached bytes mismatch for file ID {entry['file_id']}")
    return entry, raw


def decode(raw):
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp1252")


def audit(inputs):
    headers = {}
    marker_refs = {}
    stimulus_by_file = []
    stim = Counter()
    nonstim_types = Counter()
    stim_counts = Counter()
    raw_intervals = Counter()
    n_channels = Counter()
    named_aux = Counter()
    eog_counts = Counter()
    emg_counts = Counter()
    hashes = {}
    for entry, raw in inputs:
        file_id = entry["file_id"]
        hashes[str(file_id)] = {**entry, "sha256": hashlib.sha256(raw).hexdigest()}
        if entry["kind"] == ".pdf":
            continue
        doc = sections(decode(raw))
        common = doc["Common Infos"]
        data_ref = common["DataFile"]
        if entry["kind"] == ".vhdr":
            assert data_ref not in headers
            headers[data_ref] = common["MarkerFile"]
            raw_intervals[common["SamplingInterval"]] += 1
            n_channels[int(common["NumberOfChannels"])] += 1
            channels = [value.split(",", 1)[0].upper()
                        for value in doc["Channel Infos"].values()]
            assert len(channels) == int(common["NumberOfChannels"])
            assert len(channels) == len(set(channels))
            eog = [ch for ch in channels if re.search(r"EOG|VEO|HEO", ch)]
            emg = [ch for ch in channels if "EMG" in ch]
            eog_counts[len(eog)] += 1
            emg_counts[len(emg)] += 1
            named_aux.update(ch for ch in channels if re.search(r"TTL|TRIG|SYNC|DIODE|PHOTO|MIC|AUDIO|EOG|VEO|HEO|EMG", ch))
            continue
        assert data_ref not in marker_refs
        marker_refs[data_ref] = file_id
        ranks = Counter()
        stimulus_sequences_monotonic = True
        previous_index = -1
        for row in csv.reader(io.StringIO("\n".join(doc["Marker Infos"].values()))):
            if len(row) < 5:
                raise ValueError(f"Truncated marker in file ID {file_id}")
            kind, value, position, size, channel = row[:5]
            if kind == "Stimulus":
                code = "".join(value.split())
                index = int(position)
                stimulus_sequences_monotonic &= index >= previous_index and index > 0
                previous_index = index
                ranks[code] += 1
            else:
                nonstim_types[kind] += 1
        stim.update(ranks)
        stim_counts[sum(ranks.values())] += 1
        stimulus_by_file.append({"counts": ranks, "stimulus_index_order_positive_and_nondecreasing": stimulus_sequences_monotonic})
    if set(headers) != set(marker_refs):
        raise ValueError("Header and marker files do not refer to the same recordings")
    if not all(headers[ref].casefold().removesuffix(".vmrk") == ref.casefold().removesuffix(".eeg")
               for ref in headers):
        raise ValueError("Unexpected marker reference in channel header")
    return {
        "archive_inputs": hashes,
        "recording_pairs": len(headers),
        "sampling_interval_microseconds": raw_intervals, "channels_per_header": n_channels,
        "EOG_named_ch_count": eog_counts, "EMG_named_ch_count": emg_counts,
        "auxiliary_channel_names": named_aux,
        "stimulus_counts": stim,
        "stimuli_per_file_count_distribution": stim_counts,
        "files_with_each_stimulus": Counter(code for file in stimulus_by_file for code in file["counts"]),
        "nonstimulus_marker_types": nonstim_types,
        "files_with_sorted_positive_stimulus_samples": sum(row["stimulus_index_order_positive_and_nondecreasing"] for row in stimulus_by_file),
    }


def main():
    path = Path("Protocol.json")
    protocol = path.read_bytes()
    law = json.loads(protocol)
    initial = {
        "phase": "running", "pid": os.getpid(), "started_utc": now(),
        "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
        "unix_start_ticks": Path("/proc/self/stat").read_text().rsplit(")", 1)[1].split()[19],
        "protocol_sha256": hashlib.sha256(protocol).hexdigest(),
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    save(Path("Execution.json"), initial)
    try:
        Path("source").mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=5) as workers:
            inputs = list(workers.map(get, law["files"]))
        out = Path("Native-Mark-Audit.json")
        save(out, {"dataset": law["dataset"], "version": law["version"], **audit(inputs)})
        receipt = {**initial, "phase": "completed", "completed_utc": now(),
                   "output_sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
        save(Path("Completion.json"), receipt)
        save(Path("Execution.json"), receipt)
    except Exception:
        save(Path("Execution.json"), {**initial, "phase": "failed", "failed_utc": now()})
        raise


if __name__ == "__main__":
    main()
