from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

url = "https://phys-techsciences.datastations.nl/api/datasets/:persistentId/?persistentId=doi:10.17026/dans-xvr-ngsj"
with urlopen(url, timeout=20) as response:
    register = response.read()
version = json.loads(register)["data"]["latestVersion"]
assert version["versionNumber"] == 2 and version["versionMinorNumber"] == 0
entries = [entry["dataFile"] for entry in version["files"] if not entry["restricted"]]
files = []
for item in entries:
    name = item["filename"]
    if name.endswith((".vmrk", ".vhdr")) or name.startswith("Description of the "):
        files.append({"file_id": item["id"], "kind": Path(name).suffix,
                      "bytes": item["filesize"], "sha1": item["checksum"]["value"]})
assert len(files) == 30
plan = {
    "question": "Does the released sequential movement EEG provide a genuine design contrast of instructed imagery versus a matched active retention of a separately assigned left/right target, and which timing claims can its native markers support?",
    "dataset": "10.17026/dans-xvr-ngsj",
    "paper": "10.1007/s00221-016-4794-2",
    "version": "2.0",
    "metadata_url": url,
    "metadata_sha256_at_freeze": sha256(register).hexdigest(),
    "license": version["license"]["name"],
    "files": sorted(files, key=lambda item: item["file_id"]),
    "read_scope": "Two official data manuals, plus all released BrainVision headers and marker files. Read header structure, all stimulus categories and their sample positions at the aggregate level. Omit responses, artifact scores, individual marker rows and filenames from exported results. No waveform bytes, participant-level results, scoring, or model weights.",
    "fixed_checks": [
        "All header-marker pairs, native sampling rate, montage with EOG or EMG evidence and named timing channels.",
        "Stimulus-code dictionary, trial-stage presence, conditions, target hand or fingers, how operation is instructed and actual trigger source.",
        "Number originally recruited and released, and whether the release selection affects independence.",
        "Match of covert retention, target hand, the visual or auditory cues, prior actual movement and response expectations to the frozen design.",
    ],
    "decision": "If released data do not establish independently assigned target hand and matched retention or calibrated native cue timing, do not score the frozen test or use this as a substitute. A distinct secondary contrast needs its own scientific basis and a later, separate protocol."
}
path = Path("Protocol.json")
with path.open("x") as handle:
    json.dump(plan, handle, indent=2, ensure_ascii=False)
    handle.write("\n")
print(sha256(path.read_bytes()).hexdigest(), len(files))
