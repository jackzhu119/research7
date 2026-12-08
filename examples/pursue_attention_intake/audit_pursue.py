"""Check the complete PURSUE release's task design and clocks without waveforms."""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation, ROUND_HALF_UP
from hashlib import sha1,sha256
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
import re
from tarfile import open as tar_open
from urllib.request import urlopen

ROOTS=("dataset_description.json","README","task-VisualSearch_events.json","participants.tsv")
SUFFIXES=("_events.tsv","_channels.tsv","_eeg.json")
CODES={111,112,121,122,211,212,221,222}
RULE=re.compile(r"sub-[0-9]{4}/eeg/sub-[0-9]{4}_task-VisualSearch_(?:events\.tsv|channels\.tsv|eeg\.json)$")
HARDWARE=re.compile(r"TTL|TRIG|PHOTO|DIODE|HARDWARE|SYNC|^DIN|EMG|KEY",re.I)
EOG=re.compile(r"EOG",re.I)


def sha(data):
    return sha256(data).hexdigest()


def atomic(path,value):
    p=Path(path)
    tmp=p.with_suffix(".pending")
    tmp.write_text(json.dumps(value,indent=2,sort_keys=True)+"\n")
    tmp.replace(p)


def utc():
    return datetime.now(timezone.utc).isoformat()


def fetch(url,maximum):
    with urlopen(url,timeout=40) as r:
        data=r.read(maximum+1)
    if len(data)>maximum:
        raise ValueError("Archive exceeds frozen metadata size")
    return data


def blob_digest(data):
    return sha1(b"blob "+str(len(data)).encode("ascii")+b"\0"+data).hexdigest()


def get_sources(plan):
    repo,rev=plan["repository"],plan["upstream_commit"]
    tree=fetch(f"https://api.github.com/repos/{repo}/git/trees/{rev}?recursive=1",1_000_000)
    native=json.loads(tree)
    assert native["sha"]==rev and not native["truncated"]
    entries={x["path"]:x for x in native["tree"] if x["type"]=="blob"}
    pointers={n for n,g in entries.items() if n.endswith("_eeg.set") and g["mode"]=="120000" and g["size"]<512}
    assert sum(n.endswith("_eeg.set") for n in entries)==len(pointers)
    selected={n for n in entries if n in ROOTS or RULE.fullmatch(n)}
    assert len(set(ROOTS)&selected)==len(ROOTS)
    raw=fetch(f"https://codeload.github.com/{repo}/tar.gz/{rev}",8_000_000)
    available={}
    with tar_open(fileobj=BytesIO(raw),mode="r:gz") as tar:
        for member in tar:
            names=PurePosixPath(member.name).parts
            relative="/".join(names[1:])
            if relative not in selected:
                continue
            if not member.isfile() or member.size!=entries[relative]["size"] or relative in available:
                raise ValueError("Unexpected archive manifest record")
            payload=tar.extractfile(member).read(member.size+1)
            assert len(payload)==member.size and blob_digest(payload)==entries[relative]["sha"]
            available[relative]=payload
    assert available.keys()==selected
    Path("Verified-Metadata-Archive.tar.gz").write_bytes(raw)
    Path("Verified-Tree.json").write_bytes(tree)
    return available,pointers,{"metadata_archive_sha256":sha(raw),"git_tree_response_sha256":sha(tree),
                               "input_digest_manifest_sha256":sha(
                                   json.dumps({n:sha(v) for n,v in available.items()},sort_keys=True).encode())}


def prefix(key):
    return key[4]


def recording_tables(inputs):
    d=defaultdict(dict)
    for name,data in inputs.items():
        if RULE.fullmatch(name):
            tag=name.split("/")[0]
            kind=name.rsplit("_",1)[-1]
            d[tag][kind]=data
    return d


def process(plan):
    inputs,pointers,hashes=get_sources(plan)
    d=json.loads(inputs["dataset_description.json"])
    assert d["DatasetDOI"].removeprefix("doi:")==plan["dataset"] and d["License"].upper()=="CC0"
    codebook=json.loads(inputs["task-VisualSearch_events.json"])["value"]["Levels"]
    for n in CODES:
        c,s,g=map(int,str(n))
        assert codebook[str(n)]==f"Target {('Blue','Pink')[c-1]} {('Left','Right')[s-1]} {('Top','Bottom')[g-1]}"
    rows=csv.DictReader(inputs["participants.tsv"].decode("utf8").splitlines(),delimiter="\t")
    subject_list=[r["participant_id"] for r in rows if r["participant_id"]]
    assert len(set(subject_list))==len(subject_list)
    recordings=recording_tables(inputs)
    assert set(subject_list)==set(recordings)=={name.split("/")[0] for name in pointers}
    profile=Counter()
    codes=Counter()
    by_prefix=defaultdict(Counter)
    misfit_samples=Counter()
    counts_per_file=Counter()
    named_hardware=Counter()
    named_eog=Counter()
    condition_support=Counter()
    within_color=Counter()
    eog_and_central=0
    no_event_files=0
    largest_diff=Decimal(0)

    for tag,native in sorted(recordings.items()):
        side=json.loads(native["eeg.json"])
        channels=[r["name"].strip() for r in csv.DictReader(native["channels.tsv"].decode("utf8").splitlines(),delimiter="\t")]
        sample_rate=Decimal(str(side["SamplingFrequency"]))
        profile[(str(sample_rate),side["EEGChannelCount"],side.get("EOGChannelCount",0))]+=1
        named_hardware.update(set(n for n in channels if HARDWARE.search(n)))
        named_eog.update(set(n for n in channels if EOG.search(n)))
        eog_and_central += {"C3","CZ","C4"}<={x.upper() for x in channels} and any(EOG.search(n) for n in channels)
        group=by_prefix[prefix(tag)]
        group["registrations"] += 1
        if "events.tsv" not in native:
            no_event_files+=1
            group["missing_table"]+=1
            continue
        group["event_tables"]+=1
        r=csv.DictReader(native["events.tsv"].decode("utf8").splitlines(),delimiter="\t")
        cell=Counter()
        for row in r:
            k=row["value"].strip()
            if not k.isdecimal() or int(k) not in CODES:
                continue
            c=int(k)
            cell[c]+=1
            try:
                pos=Decimal(row["sample"])
                onset=Decimal(row["onset"])
                nearest=(onset*sample_rate).to_integral_value(rounding=ROUND_HALF_UP)
                delta=pos-nearest
                if not delta.is_finite():
                    raise InvalidOperation
                misfit_samples[str(delta)]+=1
            except (InvalidOperation,TypeError):
                misfit_samples["missing_or_invalid"]+=1
        counts_per_file[sum(cell.values())]+=1
        codes.update(cell)
        group["design_events"]+=sum(cell.values())
        full=set(cell)==CODES
        condition_support[len(cell)]+=1
        group["all_eight_cells"]+=full
        full_and_balanced=True
        for baseline in (100,200):
            a,b,c,d0=(cell[baseline+offset] for offset in (11,12,21,22))
            if min(a,b,c,d0)>0:
                within_color["full_color_blocks"]+=1
                within_color["exactly_independent_color_blocks"]+=a*d0==b*c
                largest_diff=max(largest_diff,abs(Decimal(a)/(a+b)-Decimal(c)/(c+d0)))
            else:
                full_and_balanced=False
            full_and_balanced &= a*d0==b*c
        group["all_cells_and_both_colors_exactly_independent"]+=full_and_balanced
    return {
        **hashes,"release_doi":plan["dataset"],"license":d["License"],"participant_ids":len(subject_list),
        "hardware_coverage":{"eeg_waveform_pointers":len(pointers),"header_and_channel_sidecars":len(recordings),
                             "native_event_tables":len(recordings)-no_event_files,
                             "missing_separate_event_tables":no_event_files,"central_c3_cz_c4_and_named_eog":eog_and_central,
                             "acquisition_profiles":[{"frequency_hz":a,"eeg_channels":b,"declared_eog_channels":c,"records":n}
                                                     for (a,b,c),n in sorted(profile.items())],
                             "named_auxiliary_hardware_channels":named_hardware,"named_eog_channels":named_eog},
        "stimulus_code_counts":codes,"recognized_event_count":sum(codes.values()),
        "recording_prefix_groups":by_prefix,"records_by_number_of_codes":condition_support,
        "target_event_counts_per_table":counts_per_file,
        "per_color_crossing":{**within_color,"max_absolute_gap_report_imbalance_between_hemifields":float(largest_diff)},
        "sample_minus_rounded_onset_in_samples":misfit_samples,
        "behavior_and_waveform_values_used":False,
    }


def main():
    source=Path("Protocol.json").read_bytes()
    start={"phase":"running","pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
           "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
           "started_utc":utc(),"protocol_sha256":sha(source),"code_sha256":sha(Path(__file__).read_bytes())}
    atomic("Execution.json",start)
    try:
        atomic("Design-Readout.json",process(json.loads(source)))
        completion={**start,"phase":"completed","completed_utc":utc(),"output_sha256":sha(Path("Design-Readout.json").read_bytes())}
        atomic("Completion.json",completion)
        atomic("Execution.json",completion)
    except Exception:
        atomic("Execution.json",{**start,"phase":"failed","failed_utc":utc()})
        raise


if __name__=="__main__":
    main()
