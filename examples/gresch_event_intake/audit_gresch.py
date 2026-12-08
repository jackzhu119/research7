"""Evaluate design cells and pre-epoch provenance via bounded metadata ranges."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from hashlib import md5,sha256
import json
import os
from pathlib import Path
import re
import struct
from urllib.request import Request,urlopen
from urllib.error import HTTPError, URLError
from http.client import RemoteDisconnected
from threading import Lock
from time import monotonic,sleep

FIF_RANGE_BYTES=1_048_576
STAGES={"retrocue":"retrocue","interfresp":"interference"}


def sha(b):
    return sha256(b).hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def save(p,v):
    path=Path(p)
    t=path.with_suffix(".pending")
    t.write_text(json.dumps(v,indent=2,sort_keys=True)+"\n")
    t.replace(path)


def name_key(item):
    return item["name"].split("_",1)[0]


_gate=Lock()
_resume_at=0.0


def fetch(resource,timeout):
    global _resume_at
    for attempt in range(7):
        with _gate:
            remaining=max(0,_resume_at-monotonic())
            if remaining:
                sleep(remaining)
            _resume_at=monotonic()+0.4
        try:
            return urlopen(resource,timeout=timeout)
        except HTTPError as e:
            if e.code not in (429,502,503,504) or attempt==6:
                raise
            raw=e.headers.get("Retry-After","60" if e.code==429 else str(2**attempt))
            try:
                pause=float(raw)
            except ValueError:
                pause=(parsedate_to_datetime(raw)-datetime.now(timezone.utc)).total_seconds()
            with _gate:
                _resume_at=max(_resume_at,monotonic()+max(1,pause)+1)
            e.close()
        except (RemoteDisconnected, TimeoutError, ConnectionResetError, URLError):
            if attempt==6:
                raise
            sleep(2**attempt)


def full(spec):
    with fetch(spec["url"],timeout=45) as r:
        data=r.read(spec["size"]+1)
    if len(data)!=spec["size"] or sha(data)!=spec["sha256"]:
        raise ValueError("File digest or size inconsistency")
    if "md5" in spec and md5(data).hexdigest()!=spec["md5"]:
        raise ValueError("Original MD5 mismatch")
    return data


class FiffMetadataRange:
    def __init__(self,spec):
        self.spec=spec
        self.receipts=[]
        self.window_start=0
        self.window=self.get(0,min(FIF_RANGE_BYTES,spec["size"]))

    def get(self,start,n):
        spec=self.spec
        if start+n>spec["size"] or n>FIF_RANGE_BYTES:
            raise ValueError("Unbounded FIF metadata request")
        end=start+n-1
        req=Request(spec["url"],headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"})
        with fetch(req,timeout=45) as r:
            if r.status!=206 or r.headers.get("Content-Range")!=f"bytes {start}-{end}/{spec['size']}":
                raise ValueError("Provider does not give an exact partial reply")
            if r.headers.get("ETag","").strip('"')!=spec["md5"]:
                raise ValueError("File ETag does not match registry")
            data=r.read(n+1)
        if len(data)!=n:
            raise ValueError("Unexpected metadata extent")
        self.receipts.append([start,n,sha(data)])
        return data

    def at(self,start,n):
        left=start-self.window_start
        if left>=0 and left+n<=len(self.window):
            return self.window[left:left+n]
        span=min(self.spec["size"]-start,max(8192,n))
        self.window=self.get(start,span)
        self.window_start=start
        return self.window[:n]


def parse_fif(stream,kind):
    p=0
    info={}
    names=[]
    events=[]
    stack=[]
    for _ in range(1500):
        tag,fmt,length,next_offset=struct.unpack(">iiii",stream.at(p,16))
        if length<0:
            raise ValueError("Invalid FIFF tag length")
        at=p+16
        end=at+length
        if tag==302:
            info["stopped_at_waveform_tag"]=True
            info["wave_tag_offset"]=p
            break
        # Only select known metadata tags. Participant/behavior annotations are skipped.
        if tag in (104,105) and length==4:
            block=struct.unpack(">i",stream.at(at,4))[0]
            if tag==104:
                stack.append(block)
            else:
                if not stack or stack[-1]!=block:
                    raise ValueError("FIFF block sequence unbalanced")
                stack.pop()
        if tag in (200,208,209) and length==4:
            field={200:"n_channels",208:"first_epoch_sample",209:"last_epoch_sample"}[tag]
            info[field]=struct.unpack(">i",stream.at(at,4))[0]
        if tag in (201,3803) and length in (4,8):
            field={201:"epoch_rate",3803:"declared_raw_rate"}[tag]
            info[field]=struct.unpack(">f" if length==4 else ">d",stream.at(at,length))[0]
        if tag==203 and fmt==30 and length==96:
            channel=stream.at(at,length)
            name=channel[80:].split(b"\0",1)[0].decode("ascii","replace")
            sensor_type=struct.unpack_from(">i",channel,8)[0]
            if 373 not in stack:
                names.append((name,sensor_type))
        if tag==3561 and fmt==3 and length%12==0:
            info["event_rows"]=length//12
            if kind=="retrocue":
                # MNE's event array is stored as consecutive sample/previous/code triples.
                events=list(struct.iter_unpack(">iii",stream.at(at,length)))
        if next_offset<0:
            break
        if next_offset!=0 and next_offset<=p:
            raise ValueError("Backward FIFF traversal")
        p=end if next_offset==0 else next_offset
    required={"n_channels","event_rows","epoch_rate","first_epoch_sample","last_epoch_sample"}
    if not required<=info.keys():
        raise ValueError(f"Missing early FIF metadata {sorted(required-info.keys())}")
    labels={a for a,_ in names}
    info["has_central_three"]=bool({"C3","CZ","C4"}<={a.upper() for a in labels})
    info["eog_labels"]=[name for name,k in names if k==202 or re.search("EOG",name,re.I)]
    info["named_physical_aux"]=[name for name,k in names if re.search(r"PHOTO|DIODE|EMG|^KEY",name,re.I)]
    info["verified_byte_ranges"]=stream.receipts
    return info,events


def read_behavior(data,codebook):
    rows=csv.DictReader(data.decode("utf-8-sig").splitlines())
    trial=[]
    notes=Counter()
    for r in rows:
        block,r0=int(r["Block"]),int(r["TrialInBlock"])
        c=r["Condition"]
        loc=r["ProbedLoc"].strip().lower()
        ori=r["ProbedOri"].strip().lower()
        inter=r["InterferenceOri"].strip().lower()
        if loc not in ("left","right") or ori not in ("left","right") or c not in codebook:
            raise ValueError("Unknown position, direction or trial condition")
        base=codebook[c]
        if base==1:
            notes["blank_direction_not_none"]+=inter!="none"
        else:
            notes["active_direction_invalid"]+=inter not in ("left","right")
        predicted=base+20*(loc=="left")+10*(ori=="left")+40*(base!=1 and inter=="left")
        seen=int(r["Retrocue_Trigger"])
        notes["retrocue_design_code_disagreement"]+=seen!=predicted
        trial.append([block,r0,base,loc,ori,inter,seen])
    notes["duplicate_block_trial_key"]+=len(trial)-len({tuple(x[:2]) for x in trial})
    return trial,notes


def activity_members(plan):
    files=plan["files"]
    behavior={name_key(f):f for f in files if f["archive_folder"]=="behavior"}
    gaze={name_key(f):f for f in files if f["archive_folder"]=="gaze"}
    eeg={kind:{} for kind in STAGES.values()}
    moved=0
    for f in files:
        if not f["name"].endswith(".fif"):
            continue
        stage=f["name"].split("_")[1]
        role=STAGES[stage]
        tag=name_key(f)
        if tag in eeg[role]:
            raise ValueError("Duplicate role for a recording label")
        eeg[role][tag]=f
        moved+=f["archive_folder"]!=role+"_folder"
    if len(behavior)!=34 or not all(group.keys()==behavior.keys() for group in eeg.values()):
        raise ValueError("Expected released EEG and behavioral rosters differ")
    return behavior,gaze,eeg,moved


def analyze(plan):
    author=full(plan["source_script"])
    assert b"trigWMVisMotDict" in author and b"trigBlockDict" in author
    behavior,gaze,eeg,moved=activity_members(plan)
    folder=Path("private_parts")
    folder.mkdir(exist_ok=True)

    def one(tag):
        path=folder/(tag+".json")
        input_shas={k:f["sha256"] for k,f in (("behavior",behavior[tag]),("retrocue",eeg["retrocue"][tag]),("interference",eeg["interference"][tag]))}
        if path.exists():
            old=json.loads(path.read_bytes())
            if old["inputs"]!=input_shas:
                raise ValueError("Stale checkpoint")
            return tag,old
        trials,checks=read_behavior(full(behavior[tag]),plan["source_block_codes"])
        info,events=parse_fif(FiffMetadataRange(eeg["retrocue"][tag]),"retrocue")
        inter,_=parse_fif(FiffMetadataRange(eeg["interference"][tag]),"interference")
        artifact={"inputs":input_shas,"design_trials":trials,"behavior_validation":checks,
                  "retrocue_metadata":info,"interference_metadata":inter,"retrocue_events":events}
        save(path,artifact)
        return tag,artifact

    with ThreadPoolExecutor(max_workers=4) as workers:
        records=dict(workers.map(one,sorted(behavior)))
    save("Private-Evidence.json",{"records":records,"gaze_labels":sorted(gaze)})
    return summarize(records,gaze,moved)


def summarize(registry,gaze,mismatch):
    support_behavior=Counter()
    support_retrocue=Counter()
    notes=Counter()
    rates=defaultdict(Counter)
    ranges=defaultdict(Counter)
    lengths=defaultdict(Counter)
    eeg_code_family=Counter()
    behavior_codes=Counter()
    retro_codes=Counter()
    for item in registry.values():
        rows=item["design_trials"]
        counts=Counter(r[-1] for r in rows)
        events=[x[2] for x in item["retrocue_events"]]
        tab=Counter((x[2],x[3],x[4]) for x in rows)
        notes.update(item["behavior_validation"])
        behavior_codes.update(counts)
        retro_codes.update(events)
        notes["retrocue_no_more_than_behavior_each_code"]+=all(n<=counts[k] for k,n in Counter(events).items())
        notes["retrocue_records_all_codes_in_behavior"]+=set(events)<=set(counts)
        notes["retrocue_codes_absent_from_behavior"]+=sum(k not in counts for k in events)
        notes["retrocue_equal_code_sets"]+=set(counts)==set(events)
        for b in range(1,8):
            support_behavior[b]+=len([1 for k in tab if k[0]==b])==4
            c=[j for j in set(events) if j in counts and j%10==b]
            support_retrocue[b]+=len({j%40 for j in c})==4
            eeg_code_family[b]+=sum(n for k,n in Counter(events).items() if k in counts and k%10==b)
        lengths["behavior"][len(rows)]+=1
        for kind in ("retrocue","interference"):
            meta=item[kind+"_metadata"]
            rates[kind][str(meta["epoch_rate"])]+=1
            ranges[kind][(meta["first_epoch_sample"],meta["last_epoch_sample"])]+=1
            lengths[kind][meta["event_rows"]]+=1
            notes[kind+"_header_with_optical_key_or_emg_label"]+=bool(meta["named_physical_aux"])
            notes[kind+"_header_with_eog_names"]+=bool(meta["eog_labels"])
            notes[kind+"_header_with_central_three"]+=meta["has_central_three"]
    return {
        "released_labels":len(registry),"gaze_labels":len(gaze),"files_in_other_role_folder":mismatch,
        "full_behavior_four_cells_people_by_condition":support_behavior,
        "full_retrocue_four_cells_people_by_condition":support_retrocue,
        "behavior_and_epoch_eligibility_notes":notes,"counts_by_role":{k:sum(a*b for a,b in n.items()) for k,n in lengths.items()},
        "behavior_retrocue_code_counts":behavior_codes,"fif_retrocue_code_counts":retro_codes,
        "fif_retrocue_condition_counts":eeg_code_family,
        "per_role_epoch_rate":rates,"per_role_epoch_relative_sample_limits":{k:[{"first":a,"last":b,"files":n}
           for (a,b),n in sorted(v.items())] for k,v in ranges.items()},
        "per_role_row_counts":lengths,
        "actual_signal_or_response_values_used":False,
        "private_evidence_sha256":sha(Path("Private-Evidence.json").read_bytes()),
    }


def main():
    protocol=Path("Protocol.json").read_bytes()
    initial={"phase":"running","pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
             "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
             "protocol_sha256":sha(protocol),"code_sha256":sha(Path(__file__).read_bytes()),"started_utc":now()}
    save("Execution.json",initial)
    try:
        save("Event-Readout.json",analyze(json.loads(protocol)))
        closed={**initial,"phase":"completed","completed_utc":now(),"output_sha256":sha(Path("Event-Readout.json").read_bytes())}
        save("Completion.json",closed)
        save("Execution.json",closed)
    except Exception:
        save("Execution.json",{**initial,"phase":"failed","failed_utc":now()})
        raise


if __name__=="__main__":
    main()
