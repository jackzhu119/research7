"""Recover matched physical probe feature coverage from the released event ledger."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import md5, sha256
from io import BytesIO
from itertools import product
import json
import os
from pathlib import Path
import re
import struct
from urllib.request import urlopen
from zipfile import ZipFile, ZIP_DEFLATED, ZIP_STORED
from zlib import crc32, decompress

import openpyxl

from range_zip import RangeZip

CODE = re.compile(rb"^Mk\d+=Stimulus,S\s*(\d+),(\d+),", re.M)


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def save(path, value):
    target = Path(path)
    temporary = target.with_suffix(".pending")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(target)


def member(source, entry):
    suffix = Path(entry.filename).suffix
    if suffix not in {".vmrk", ".vhdr"} or entry.file_size > 300_000:
        raise ValueError("Only small native metadata members are permitted")
    view = RangeZip(source["url"], source["bytes"], None)
    view.seek(entry.header_offset)
    raw = view.read(30)
    signature, _version, flags, method, _tm, _date, _crc, _co, _bytes, name_size, extra_size = struct.unpack("<4s5H3I2H", raw)
    if signature != b"PK\x03\x04" or flags != entry.flag_bits or method != entry.compress_type or flags & 1:
        raise ValueError("Central and local metadata do not agree")
    payload = view.read(name_size + extra_size + entry.compress_size)
    encoding = "utf-8" if flags & (1 << 11) else "cp437"
    assert payload[:name_size].decode(encoding) == entry.filename
    compressed = payload[name_size+extra_size:]
    if method == ZIP_DEFLATED:
        raw = decompress(compressed, -15)
    elif method == ZIP_STORED:
        raw = compressed
    else:
        raise ValueError("Unsupported ZIP compression")
    if len(raw) != entry.file_size or crc32(raw) != entry.CRC:
        raise ValueError("Member measurement does not match CRC and declared size")
    return raw


def workbook(spec):
    with urlopen(spec["url"], timeout=25) as response:
        raw = response.read(spec["bytes"]+1)
    assert len(raw) == spec["bytes"] and md5(raw).hexdigest() == spec["publisher_md5"]
    table = openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True)
    info = {}
    for row in table.active.values:
        if isinstance(row[0],int):
            code,reward,task,cue,target,distractor = row[:6]
            if task == 1:
                tilt,color = target,distractor
            elif task == 2:
                color,tilt = target,distractor
            else:
                raise ValueError("Invalid task rule code")
            info[code] = (reward,task,cue,color,tilt)
    assert set(info) == set(range(1,33))
    assert set(info.values()) == set(product((1,2),repeat=5))
    return raw,info


def read_recording(header, marker, expected):
    text = header.decode("cp1252")
    common = dict(row.split("=",1) for row in text.splitlines()
                  if row.startswith(("DataFile=","MarkerFile=","NumberOfChannels=","SamplingInterval=")))
    references = [Path(common[field]).stem for field in ("DataFile","MarkerFile")]
    if len(set(references)) != 1 or references[0] != expected:
        raise ValueError("Header refers to a different recording key")
    channel_section = re.search(r"^\[Channel Infos\]\r?\n([^\[]+)",text,re.M).group(1)
    channels = re.findall(r"^Ch\d+=([^,\r\n]+)",channel_section,re.M)
    if len(channels) != int(common["NumberOfChannels"]):
        raise ValueError("Incomplete channel names")
    marker_text = marker.decode("cp1252")
    marker_ref = re.search(r"^DataFile=(.+)$",marker_text,re.M).group(1).strip()
    if Path(marker_ref).stem != expected:
        raise ValueError("Event data reference is not the expected recording")
    sources = [name for name in channels if re.search(r"EOG|EMG|leftkey|rightkey|photo|diode|sync|trigger|TTL",name,re.I)]
    counts = {kind:Counter() for kind in ("star","rule","probe")}
    timing = Counter()
    mismatch = Counter()
    pending = None
    for k,sample in CODE.findall(marker):
        k,sample = int(k),int(sample)
        if 1 <= k <= 32:
            counts["star"][k] += 1
        elif 41 <= k <= 72:
            counts["rule"][k-40] += 1
            mismatch["orphan_rule"] += pending is not None
            pending = (k-40,sample)
        elif 81 <= k <= 112:
            counts["probe"][k-80] += 1
            if pending is None:
                mismatch["orphan_probe"] += 1
            elif pending[0] != k-80:
                mismatch["rule_probe_code_mismatch"] += 1
            else:
                timing[sample-pending[1]] += 1
            pending = None
    mismatch["orphan_rule"] += pending is not None
    return {
        "counts":counts,"timing":timing,"mismatch":mismatch,"auxiliary":sources,
        "sample_us":int(common["SamplingInterval"]),"channels":len(channels),
        "segments":marker_text.count("=New Segment,"),
        "header_sha256":sha256(header).hexdigest(),"marker_sha256":sha256(marker).hexdigest(),
    }


def summarize(products, design):
    total = {kind:Counter() for kind in ("star","rule","probe")}
    lengths = {kind:Counter() for kind in ("star","rule","probe")}
    stage_records = Counter()
    layouts = Counter()
    support = Counter()
    held_side = Counter()
    timing = Counter()
    mismatch = Counter()
    aux = Counter()
    design_cells = Counter()
    for record in products:
        layouts[(record["sample_us"],record["channels"],record["segments"])] += 1
        aux.update(record["auxiliary"])
        timing.update(record["timing"])
        mismatch.update(record["mismatch"])
        for kind,values in record["counts"].items():
            total[kind].update(values)
            lengths[kind][sum(values.values())] += 1
            stage_records[kind] += len(values)==len(design)
        probe = record["counts"]["probe"]
        cells = Counter()
        for code,n in probe.items():
            r,t,c,color,tilt = design[code]
            cells[(r,c,color,tilt,t)] += n
            design_cells[(r,c,color,tilt,t)] += n
        feature_support = sum(cells[(r,c,color,tilt,1)] > 0 and cells[(r,c,color,tilt,2)] > 0
                              for r,c,color,tilt in product((1,2),repeat=4))
        support[feature_support] += 1
        for red_effector in (1,2):
            matching = sum(cells[(r,c,color,tilt,1)]>0 and cells[(r,c,color,tilt,2)]>0
                           and (red_effector if color==1 else 3-red_effector)!=tilt
                           for r,c,color,tilt in product((1,2),repeat=4))
            held_side[(red_effector,matching)] += 1
    return {
        "native_triplets":len(products),
        "native_profile":[{"sampling_interval_us":t,"n_channels":c,"segments":s,"records":n}
                          for (t,c,s),n in sorted(layouts.items())],
        "auxiliary_named_in_native_headers":aux,
        "stage_totals":{k:sum(v.values()) for k,v in total.items()},
        "stage_length_histograms":lengths,
        "stage_records_with_all_32_cells":stage_records,
        "stage_condition_counts":total,
        "feature_support_matched_across_both_rules_histogram":support,
        "feature_groups_with_opposite_prescribed_responses_by_possible_color_mapping": [
            {"red_prescribed_key":r,"feature_groups_per_record":n,"recordings":m}
            for (r,n),m in sorted(held_side.items())],
        "rule_probe_digital_interval_samples":{"pairs":sum(timing.values()),"min":min(timing,default=None),
                                               "max":max(timing,default=None),"modal_gaps":timing.most_common(10)},
        "rule_probe_pair_mismatches":mismatch,
        "native_metadata_sha256_pairs_sorted":sorted((r["header_sha256"],r["marker_sha256"]) for r in products),
    }


def audit(plan):
    cache = Path("source")
    cache.mkdir(exist_ok=True)
    sheet, design = workbook(plan["trigger_workbook"])
    (cache/"trigger.xlsx").write_bytes(sheet)
    raw = plan["raw_archive"]
    with ZipFile(RangeZip(raw["url"],raw["bytes"],None)) as archive:
        parts = {}
        for ext in (".vhdr",".vmrk",".eeg"):
            entries = [e for e in archive.infolist() if e.filename.endswith(ext)]
            parts[ext] = {Path(e.filename).stem:e for e in entries}
            assert len(entries) == len(parts[ext])
    assert parts[".vhdr"].keys() == parts[".eeg"].keys() == parts[".vmrk"].keys()

    def one(tag):
        records = {}
        for ext in (".vhdr",".vmrk"):
            source = parts[ext][tag]
            path = cache/(tag+ext)
            old = path.read_bytes() if path.is_file() else b""
            if len(old)==source.file_size and crc32(old)==source.CRC:
                records[ext] = old
            else:
                data = member(raw,source)
                pending = path.with_suffix(ext+".pending")
                pending.write_bytes(data)
                pending.replace(path)
                records[ext] = data
        return read_recording(records[".vhdr"],records[".vmrk"],tag)

    with ThreadPoolExecutor(max_workers=6) as workers:
        data = list(workers.map(one,sorted(parts[".vhdr"])))
    out = summarize(data,design)
    out["verified_workbook_sha256"] = sha256(sheet).hexdigest()
    save("Native-Readout.json",out)


def main():
    protocol = Path("Protocol.json").read_bytes()
    opening = {
        "pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
        "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
        "phase":"running","started_utc":utcnow(),"protocol_sha256":sha256(protocol).hexdigest(),
        "code_sha256":{n:sha256(Path(n).read_bytes()).hexdigest() for n in ("audit_arnau.py","range_zip.py")},
    }
    save("Execution.json",opening)
    try:
        audit(json.loads(protocol))
        completed = {**opening,"phase":"completed","completed_utc":utcnow(),
                     "output_sha256":sha256(Path("Native-Readout.json").read_bytes()).hexdigest()}
        save("Completion.json",completed)
        save("Execution.json",completed)
    except Exception:
        save("Execution.json",{**opening,"phase":"failed","failed_utc":utcnow()})
        raise


if __name__ == "__main__":
    main()
