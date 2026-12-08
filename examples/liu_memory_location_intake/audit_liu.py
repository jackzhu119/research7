"""Audit experiment-design labels, EyeLink task messages and BioSemi headers."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
import struct
from urllib.request import Request,urlopen
from zipfile import ZipFile
import zlib

from range_zip import RangeZip,open_with_rate_limit

DIRECTIONS=("top","bot","left","right")
DIRECTION_INDEX={direction:i for i,direction in enumerate(DIRECTIONS)}
EVENT=re.compile(rb"^MSG[\t ]+([0-9]+)[\t ]+trig([0-9]+)[\t \r]*$",re.M)
PID=re.compile(r"pp(\d\d)_",re.I)


def sha(raw):
    return sha256(raw).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def save(p,value):
    path=Path(p)
    tmp=path.with_suffix(".pending")
    tmp.write_text(json.dumps(value,indent=2,sort_keys=True)+"\n")
    tmp.replace(path)


def name_key(filename):
    m=PID.search(Path(filename).name)
    if not m:
        raise ValueError("Unrecognized raw participant filename")
    return m.group(1)


def interpret_local_header(block,info):
    fields=struct.unpack("<4s5H3I2H",block[:30])
    if fields[0]!=b"PK\x03\x04" or fields[2]!=info.flag_bits or fields[3]!=info.compress_type:
        raise ValueError("Member header identity mismatch")
    name_n,extra_n=fields[-2:]
    filename=block[30:30+name_n]
    if filename.decode("utf-8" if fields[2] & (1<<11) else "cp437")!=info.filename:
        raise ValueError("Central and local member names differ")
    return 30+name_n+extra_n


def range_member(spec,info):
    if info.flag_bits & 1 or info.compress_type!=8:
        raise ValueError("Expected non-encrypted deflated member")
    v=RangeZip(spec["url"],spec["bytes"],None)
    v.seek(info.header_offset)
    size=30+len(info.filename.encode("utf-8" if info.flag_bits & (1<<11) else "cp437"))
    return info.header_offset+interpret_local_header(v.read(size),info)


def verified_chunks(spec,info):
    offset=range_member(spec,info)
    end=offset+info.compress_size-1
    range_text=f"bytes={offset}-{end}"
    request=Request(spec["url"],headers={"Range":range_text,"Accept-Encoding":"identity"})
    unzip=zlib.decompressobj(-15)
    remaining=info.compress_size
    size=0
    expected=f"bytes {offset}-{end}/{spec['bytes']}"
    crc=0
    with open_with_rate_limit(request,timeout=75) as r:
        if r.status!=206 or r.headers.get("Content-Range")!=expected:
            raise ValueError("Response not equal to frozen member range")
        while remaining:
            compressed=r.read(min(512*1024,remaining))
            if not compressed:
                raise OSError("Compressed member ended early")
            remaining-=len(compressed)
            plain=unzip.decompress(compressed)
            size+=len(plain)
            crc=zlib.crc32(plain,crc)
            yield plain
        last=unzip.flush()
        size+=len(last)
        crc=zlib.crc32(last,crc)
        yield last
    if size!=info.file_size or crc!=info.CRC or not unzip.eof or unzip.unused_data:
        raise ValueError("ZIP member CRC or exact extent failed")


def read_eyes(spec,info):
    keep=b""
    markers=[]
    consumed=0
    for chunk in verified_chunks(spec,info):
        consumed+=len(chunk)
        joined=keep+chunk
        last=joined.rfind(b"\n")
        if last<0:
            keep=joined
            continue
        view=memoryview(joined)
        for t,code in EVENT.findall(view[:last+1]):
            n=int(code)
            if 1<=n<=16 or 51<=n<=66:
                markers.append([int(t),n])
        keep=joined[last+1:]
        if len(keep)>10_000:
            raise ValueError("Truncated EyeLink text line")
    if keep:
        for t,code in EVENT.findall(keep):
            n=int(code)
            if 1<=n<=16 or 51<=n<=66:
                markers.append([int(t),n])
    return {"eye_design_messages":markers,"member_crc32":f"{info.CRC:08x}",
            "compressed_bytes":info.compress_size,"uncompressed_bytes":consumed}


def bdf_header(spec,info):
    stream=RangeZip(spec["url"],spec["bytes"],None)
    stream.seek(info.header_offset)
    block=stream.read(min(60000,info.compress_size))
    compressed=block[interpret_local_header(block,info):]
    decoder=zlib.decompressobj(-15)
    first=decoder.decompress(compressed,256)
    if len(first)!=256 or not first.startswith(b"\xffBIOSEMI"):
        raise ValueError("Unexpected BioSemi header")
    count=int(first[252:256])
    header_bytes=int(first[184:192])
    if header_bytes!=256*(count+1):
        raise ValueError("BDF header geometry mismatch")
    rest=decoder.decompress(decoder.unconsumed_tail,header_bytes-256)
    if len(rest)!=header_bytes-256:
        raise ValueError("Header prefix incomplete")
    dur=float(first[244:252])
    labels=[rest[i*16:(i+1)*16].decode("ascii").strip() for i in range(count)]
    base=216*count
    rates=[int(rest[base+i*8:base+(i+1)*8])/dur for i in range(count)]
    recording_records=int(first[236:244])
    match=re.search(r"_s([123])\.bdf$",info.filename)
    if int(match.group(1)) not in (1,2,3):
        raise ValueError("Unknown BDF session index")
    return {"session":int(match.group(1)),"native_record_count":recording_records,
            "declared_channel_count":count,"frequency_hist":Counter(rates),
            "status_present":sum(l.lower()=="status" for l in labels),
            "central_c3_cz_c4": {"C3","CZ","C4"} <= {x.upper() for x in labels},
            "explicit_aux_labels":[x for x in labels if re.search(r"EXG|EOG|EMG|PHOTO|DIODE|KEY",x,re.I)],
            "header_only_sha256":sha(first+rest)}


def behavior(spec,info):
    raw=b"".join(verified_chunks(spec,info))
    rows=csv.DictReader(raw.decode("utf-8-sig").splitlines(),delimiter="\t")
    records=[]
    status=Counter()
    for r in rows:
        inside=r["tar_encodLoc"].strip().lower()
        outside=r["tar_probeLoc"].strip().lower()
        practice=r["prac"].strip().lower()
        if inside not in DIRECTION_INDEX or outside not in DIRECTION_INDEX:
            status["missing_or_unrecognized_location"]+=1
            continue
        if practice not in {"formal","practice"}:
            raise ValueError("Unknown practice code")
        plan=4*DIRECTION_INDEX[outside]+DIRECTION_INDEX[inside]+1
        basic=int(r["basic_trig"])
        status["condition_code_agrees"]+=basic==plan
        status["condition_code_disagrees"]+=basic!=plan
        records.append([basic,int(practice=="practice"),int(r["sessionID"]),int(r["blockID"]),int(r["trialID"])])
    return {"behavior_design_rows":records,"checks":status,"member_crc32":f"{info.CRC:08x}",
            "behavior_member_sha256":sha(raw)}


def summarize(plan,ledger,headers):
    eyes={k:v["eye_design_messages"] for k,v in ledger.items()}
    raw=Counter()
    behavior_v=Counter()
    early=Counter()
    late=Counter()
    chrono=Counter()
    trial_profile=Counter()
    roster=Counter()
    timing=Counter()
    for individual,data in ledger.items():
        trial=data["behavior_design_rows"]
        messages=eyes[individual]
        raw.update(data["checks"])
        assigned=[r[0] for r in trial if r[1]==0]
        practice=[r[0] for r in trial if r[1]==1]
        paired=[]
        all_start=[c for t,c in messages if c<50]
        all_end=[c-50 for t,c in messages if c>50]
        gap=None
        for t,c in messages:
            if c<50:
                if gap is not None:
                    chrono["encoding_not_followed_by_search"]+=1
                gap=(t,c)
                continue
            if gap is None:
                chrono["search_without_encoding"]+=1
            elif c-50!=gap[1]:
                chrono["encoding_and_search_code_disagreement"]+=1
            else:
                interval=t-gap[0]
                timing[str(interval)]+=1
                paired.append(c-50)
            gap=None
        chrono["encoding_not_followed_by_search"]+=gap is not None
        early.update(all_start)
        late.update(all_end)
        behavior_v.update(assigned)
        roster["recordings_with_all_16_main_behavior_cells"]+=len(set(assigned))==16
        roster["recordings_with_96_each_main_behavior_cell"]+=set(Counter(assigned).values())=={96} and len(set(assigned))==16
        roster["recordings_with_all_16_eyelink_search_cells"]+=len(set(all_end))==16
        roster["eye_events_equal_all_behavior_rows_order"]+=all_end==[r[0] for r in trial]
        roster["eye_events_equal_only_experimental_rows_order"]+=all_end==assigned
        roster["both_eye_trigger_orders_match_each_other"]+=all_start==all_end
        roster["all_substantive_eye_pairs"]+=len(paired)==len(all_start)==len(all_end)
        trial_profile[(len(assigned),len(practice),len(all_start),len(all_end),len(paired))]+=1
    hprofiles=Counter((x["declared_channel_count"],x["status_present"],x["central_c3_cz_c4"]) for v in headers.values() for x in v)
    aux=Counter(name for v in headers.values() for x in v for name in set(x["explicit_aux_labels"]))
    return {"behavior_people":len(ledger),"eye_people":len(eyes),"eeg_people":len(headers),
            "eeg_header_files":sum(len(v) for v in headers.values()),
            "eeg_absence_count":len(set(ledger)-set(headers)),
            "header_profile":[{"channels":a,"status_count":b,"central_3":c,"files":n} for (a,b,c),n in sorted(hprofiles.items())],
            "aux_labels_in_eeg_headers":aux,
            "declared_bdf_frequency_histogram":Counter(str(hz) for v in headers.values() for x in v for hz in x["frequency_hist"]),
            "behavior_code_checks":raw,"behavior_main_code_counts":behavior_v,
            "eye_encoding_code_counts":early,"eye_search_code_counts":late,
            "eye_to_behavior_order_checks":roster,"eye_pair_breakdown":chrono,
            "event_count_profiles":[{"behavior_main":a,"behavior_practice":b,"eye_encoding":c,"eye_search":d,"paired":e,"people":n}
                                  for (a,b,c,d,e),n in sorted(trial_profile.items())],
            "eye_encoding_to_search_ms":{"pairs":sum(timing.values()),
                 "min":min(map(int,timing),default=None),"max":max(map(int,timing),default=None),"most_common":timing.most_common(12)},
            "eye_compressed_bytes_processed":sum(x["compressed_bytes"] for x in ledger.values()),
            "eeg_signal_values_interpreted":False,"optical_onset_verified":False,"status_trials_read":False}


def audit(plan):
    spec=plan["raw_archive"]
    author={}
    for key,x in plan["sources"].items():
        with urlopen(x["url"],timeout=40) as r:
            code=r.read(200_001)
        assert sha(code)==x["sha256"]
        author[key]=x["sha256"]
    with ZipFile(RangeZip(spec["url"],spec["bytes"],None)) as z:
        intervals=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith("__MACOSX/")]
    entries={e: [x for x in intervals if x.filename.endswith(e)] for e in (".asc",".csv",".bdf")}
    assert all(len(entries[e])==n for e,n in ((".asc",25),(".csv",25),(".bdf",72)))
    assert sum(x.compress_size for x in entries[".asc"])==1_049_087_000
    eyes={name_key(x.filename):x for x in entries[".asc"]}
    logs={name_key(x.filename):x for x in entries[".csv"]}
    others={name_key(x.filename) for x in entries[".bdf"]}
    assert eyes.keys()==logs.keys() and set(eyes)-others=={plan["fixed_roster"]["documented_eeg_failure"]}
    cache=Path("private_completion_parts")
    cache.mkdir(exist_ok=True)

    def once(key):
        f=cache/(key+".json")
        if f.exists():
            sealed=json.loads(f.read_bytes())
            assert sealed["source_crc32"]==[f"{logs[key].CRC:08x}",f"{eyes[key].CRC:08x}"]
            return key,sealed
        out={**behavior(spec,logs[key]),**read_eyes(spec,eyes[key]),
             "source_crc32":[f"{logs[key].CRC:08x}",f"{eyes[key].CRC:08x}"]}
        save(f,out)
        return key,out

    headers={}
    header_dir=Path("private_header_parts")
    header_dir.mkdir(exist_ok=True)

    def once_header(info):
        path=header_dir/(Path(info.filename).stem+".json")
        if path.exists():
            old=json.loads(path.read_bytes())
            assert old["source_member_crc32"]==f"{info.CRC:08x}"
            return old
        result={**bdf_header(spec,info),"source_member_crc32":f"{info.CRC:08x}"}
        save(path,result)
        return result

    with ThreadPoolExecutor(max_workers=5) as pool:
        for x,data in zip(entries[".bdf"],pool.map(once_header,entries[".bdf"])):
            headers.setdefault(name_key(x.filename),[]).append(data)
    for records in headers.values():
        assert {x["session"] for x in records}=={1,2,3}
    with ThreadPoolExecutor(max_workers=5) as pool:
        ledger=dict(pool.map(once,sorted(eyes)))
    save("Private-Marker-Ledger.json",{"records":ledger,"eeg_header_receipts":headers})
    output=summarize(plan,ledger,headers)
    output["author_source_sha256"]=author
    output["private_ledger_sha256"]=sha(Path("Private-Marker-Ledger.json").read_bytes())
    save("Design-Readout.json",output)


def main():
    protocol=Path("Protocol.json").read_bytes()
    start={"pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
           "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
           "phase":"running","started_utc":utc(),"protocol_sha256":sha(protocol),
           "code_sha256":{n:sha(Path(n).read_bytes()) for n in ("audit_liu.py","range_zip.py")}}
    save("Execution.json",start)
    try:
        audit(json.loads(protocol))
        finish={**start,"phase":"completed","completed_utc":utc(),
                "output_sha256":sha(Path("Design-Readout.json").read_bytes())}
        save("Completion.json",finish)
        save("Execution.json",finish)
    except Exception:
        save("Execution.json",{**start,"phase":"failed","failed_utc":utc()})
        raise


if __name__=="__main__":
    main()
