"""Audit public Dresden design events and BrainVision metadata only."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import md5, sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
import struct
from urllib.request import urlopen
import zipfile
import zlib

from range_zip import RangeZip

BASE = "https://opara.zih.tu-dresden.de/server/api/core/bitstreams/"
CODES = set(range(11, 19))
KEY = re.compile(r"00-(\d{3})_T2", re.I)
MARKER = re.compile(rb"^Mk\d+=Stimulus,S\s*(\d+),(\d+),", re.M)


def stamp():
    return datetime.now(timezone.utc).isoformat()


def save(path, payload):
    temp = path.with_suffix(".pending")
    temp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def url(uid):
    return BASE + uid + "/content"


def fetch_small(identity):
    uid, extent, expected = identity
    with urlopen(url(uid), timeout=25) as response:
        raw = response.read(extent+1)
    if len(raw) != extent or md5(raw).hexdigest() != expected:
        raise ValueError("Small archive failed integrity check")
    return raw


def key(name):
    match = KEY.search(Path(name).name)
    if not match:
        raise ValueError("Filename is outside the expected recording convention")
    return match.group(1)


def unique_index(items, name_of):
    data = {}
    for item in items:
        tag = key(name_of(item))
        if tag in data:
            raise ValueError("Duplicate repository recording key")
        data[tag] = item
    return data


def member(identity, info):
    uid, extent, etag = identity
    if Path(info.filename).suffix not in {".vhdr", ".vmrk"} or info.file_size > 300_000:
        raise ValueError("Out-of-scope member")
    view = RangeZip(url(uid), extent, etag)
    view.seek(info.header_offset)
    encoded = view.read(30)
    sig, version, flags, method, tm, date, crc, compressed, raw, name_size, extra = struct.unpack("<4s5H3I2H", encoded)
    if sig != b"PK\x03\x04" or method != info.compress_type or flags != info.flag_bits or flags & 1:
        raise ValueError("Local header inconsistent with the verified central directory")
    payload = view.read(name_size + extra + info.compress_size)
    name_encoding = "utf-8" if flags & (1 << 11) else "cp437"
    if payload[:name_size].decode(name_encoding) != info.filename:
        raise ValueError("Local and central filenames differ")
    compressed = payload[name_size+extra:]
    if method == zipfile.ZIP_DEFLATED:
        data = zlib.decompress(compressed, -15)
    elif method == zipfile.ZIP_STORED:
        data = compressed
    else:
        raise ValueError("Unknown ZIP method")
    if len(data) != info.file_size or zlib.crc32(data) != info.CRC:
        raise ValueError("Member CRC or exact size mismatch")
    return data


def metadata(header, marker, tag):
    text = header.decode("cp1252")
    common = dict(match.group(0).split("=", 1)
                  for match in re.finditer(r"^(DataFile|MarkerFile|NumberOfChannels|SamplingInterval)=.+$", text, re.M))
    for field in ("DataFile", "MarkerFile"):
        if key(common[field].strip()) != tag:
            raise ValueError("BrainVision header names an unexpected recording")
    channel_info = re.search(r"^\[Channel Infos\]\r?\n([^\[]+)", text, re.M).group(1)
    documented_channels = re.findall(r"^Ch\d+=([^,\r\n]+)", channel_info, re.M)
    channels = [c.strip() for c in documented_channels]
    if len(channels) != int(common["NumberOfChannels"]):
        raise ValueError("Montage header is incomplete")
    auxiliary = re.compile("EOG|EMG|GSR|TRIG|DIODE|PHOTO|TTL|^DIN|SYNC|EYE", re.I)
    event_text = marker.decode("cp1252")
    data_ref = re.search(r"^DataFile=(.+)$", event_text, re.M).group(1).strip()
    if key(data_ref) != tag:
        raise ValueError("BrainVision marker file references an unexpected recording")
    events = [(int(code), int(sample)) for code, sample in MARKER.findall(marker) if int(code) in CODES]
    return {
        "eeg_code_order": [code for code, sample in events],
        "eeg_samples": [sample for code, sample in events],
        "sampling_interval_us": int(common["SamplingInterval"]),
        "channels": len(channels),
        "named_auxiliary_channels": [name for name in channels if auxiliary.search(name)],
        "native_segments": event_text.count("=New Segment,"),
        "header_sha256": sha256(header).hexdigest(), "marker_sha256": sha256(marker).hexdigest(),
    }


def trial_log(raw):
    rows = [line.split(b"\t") for line in raw.splitlines()]
    evidence = [(int(row[3]), int(row[4])) for row in rows
                if len(row) >= 5 and row[2] == b"Picture" and row[3].isdigit() and int(row[3]) in CODES]
    return [v for v,t in evidence], [t for v,t in evidence]


def main():
    protocol = Path("Protocol.json").read_bytes()
    start = {
        "pid":os.getpid(), "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
        "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
        "protocol_sha256":sha256(protocol).hexdigest(), "phase":"running", "started_utc":stamp(),
        "code_sha256":{name:sha256(Path(name).read_bytes()).hexdigest()
                       for name in ("audit_dresden.py","range_zip.py")},
    }
    save(Path("Execution.json"),start)
    try:
        audit(Path("Protocol.json"))
        completion = {**start,"phase":"completed","completed_utc":stamp(),
                      "output_sha256":sha256(Path("Native-Audit.json").read_bytes()).hexdigest()}
        save(Path("Completion.json"),completion)
        save(Path("Execution.json"),completion)
    except Exception:
        save(Path("Execution.json"),{**start,"phase":"failed","failed_utc":stamp()})
        raise


def audit(protocol):
    spec = json.loads(protocol.read_bytes())["sources"]
    source_dir = Path("source")
    source_dir.mkdir(exist_ok=True)
    archived = {kind:fetch_small(spec[kind]) for kind in ("behavior","author_code")}
    for kind, raw in archived.items():
        (source_dir/(kind+".zip")).write_bytes(raw)
    with zipfile.ZipFile(BytesIO(archived["author_code"])) as author:
        path, = [n for n in author.namelist() if Path(n).name.lower() == "behavioral_logfile_analysis_simon_nogo_v3.m"]
        script = author.read(path)
        if b"requires the rewritten version V3" not in script:
            raise ValueError("The referenced author codebook was not found")
    with zipfile.ZipFile(BytesIO(archived["behavior"])) as logs:
        names = unique_index([n for n in logs.namelist() if n.lower().endswith(".log")],lambda n:n)
        behavior = {}
        for tag,n in names.items():
            version = re.search(r"_v([23])(?:_|\.)",n,re.I)
            if version is None:
                raise ValueError("Behavior log name has no documented version")
            raw = logs.read(n)
            (source_dir/(tag+".log")).write_bytes(raw)
            order,times = trial_log(raw) if version.group(1) == "3" else ([],[])
            behavior[tag] = (version.group(1),order,times,sha256(raw).hexdigest())
    identity = spec["preprocessed_eeg_zip"]
    uid,extent,etag = identity
    with zipfile.ZipFile(RangeZip(url(uid),extent,etag)) as archive:
        directories = {ext:unique_index([i for i in archive.infolist() if i.filename.lower().endswith(ext)],lambda i:i.filename)
                       for ext in (".vhdr",".vmrk",".eeg")}
    if directories[".vmrk"].keys() != directories[".vhdr"].keys() or directories[".eeg"].keys() != directories[".vhdr"].keys():
        raise ValueError("Native triplet filename coverage differs")
    keys = sorted(directories[".vhdr"])

    def recording(tag):
        raw = {}
        for ext in (".vhdr",".vmrk"):
            info = directories[ext][tag]
            path = source_dir/(tag+ext)
            if path.is_file():
                cached = path.read_bytes()
                if len(cached) == info.file_size and zlib.crc32(cached) == info.CRC:
                    raw[ext] = cached
                    continue
            raw[ext] = member(identity,info)
            pending = path.with_suffix(ext + ".pending")
            pending.write_bytes(raw[ext])
            pending.replace(path)
        return metadata(raw[".vhdr"],raw[".vmrk"],tag)

    with ThreadPoolExecutor(max_workers=8) as pool:
        products = dict(zip(keys,pool.map(recording,keys)))
    result = summarize(keys,products,behavior)
    result["small_archives_sha256"] = {k:sha256(v).hexdigest() for k,v in archived.items()}
    result["author_v3_script_sha256"] = sha256(script).hexdigest()
    result["marker_header_sha256_pairs_sorted"] = sorted((v["marker_sha256"],v["header_sha256"]) for v in products.values())
    result["behavior_sha256_sorted"] = sorted(item[-1] for item in behavior.values())
    save(Path("Native-Audit.json"),result)


def summarize(keys, products, behavior):
    matched = Counter()
    support = Counter()
    format_counts = Counter()
    stages = {}
    lengths = {}
    names = set()
    agreements = Counter()
    residual = Counter()
    for tag in keys:
        doc = products[tag]
        format_counts[(doc["sampling_interval_us"],doc["channels"],doc["native_segments"])] += 1
        names.update(doc["named_auxiliary_channels"])
        version,b,bt,digest = behavior.get(tag,("absent",[],[],""))
        matched[version] += 1
        if version != "3":
            continue
        e = doc["eeg_code_order"]
        et = doc["eeg_samples"]
        for kind, order in (("behavior",b),("eeg",e)):
            stages.setdefault(kind,Counter()).update(order)
            lengths.setdefault(kind,Counter())[len(order)] += 1
            support[kind] += set(order) == CODES
        agreements["exact_code_order"] += e == b
        agreements["equal_count"] += len(e) == len(b)
        agreements["equal_cell_counts"] += Counter(e) == Counter(b)
        if e == b and len(e) > 1:
            interval_us = doc["sampling_interval_us"]
            for a,c,d,f in zip(et[:-1],et[1:],bt[:-1],bt[1:]):
                residual[(c-a)*interval_us-(f-d)*100] += 1
    return {
        "all_native_triplets":len(keys),
        "matched_behavior_version":matched,
        "behavior_logs_outside_native_roster":len(behavior.keys()-set(keys)),
        "v3_participants_with_all_eight_codes":support,
        "v3_trial_code_counts":stages,"v3_trial_length_histograms":lengths,"v3_full_order_agreement":agreements,
        "header_profile_counts":[{"sampling_interval_us":t,"n_channels":c,"segments":s,"files":n}
                                 for (t,c,s),n in sorted(format_counts.items())],
        "named_auxiliary_channels":sorted(names),
        "exact_order_matched_interval_residual_us":{
            "count":sum(residual.values()),"min":min(residual,default=None),"max":max(residual,default=None),
            "most_common":residual.most_common(10)
        },
    }


if __name__ == "__main__":
    main()
