"""Seal versioned OSF design metadata without reading participant tables."""
import json
from pathlib import Path
from urllib.request import urlopen

ROOT="https://api.osf.io/v2/nodes/c56eb/files/osfstorage/"
FOLDERS={"behavior":"674e3175bf43ab099ff37693","retrocue_folder":"674f35b5622f22779bf45c51",
         "interference_folder":"674f359ae52e8b16cbd5a159","gaze":"67afc5fe61b37b24b80dca17"}


def listing(link):
    while link:
        d=json.load(urlopen(link,timeout=14))
        yield from d["data"]
        link=d["links"]["next"]


def freeze():
    files=[]
    for folder,id0 in FOLDERS.items():
        for o in listing(ROOT+id0+"/"):
            a=o["attributes"]
            if a["kind"]!="file":
                continue
            if not a["name"].endswith((".csv",".fif",".Rda")):
                continue
            files.append({"archive_folder":folder,"name":a["name"],"id":o["id"],
                          "url":o["links"]["download"],"size":a["size"],"version":a["current_version"],
                          **a["extra"]["hashes"]})
    plan={
        "question":"Does the public Gresch archive preserve within-person crossing of remembered target hemifield and prescribed index finger, and can the released pre-epoched EEG events be tied to the task's explicit retrocue coding?",
        "paper_doi":"10.1523/JNEUROSCI.2347-24.2025","archive":"https://osf.io/c56eb/","license":"CC BY 4.0",
        "source_script":{"url":"https://osf.io/download/5ynek/","size":52169,
                         "sha256":"0f99cbcb70e133a358a7a2ddca2ee49b4b03dcafb1ca57656ee9d0302b16e5e7"},
        "analysis_roster_reference":"Published 30 of 34, identified by author's Figure2/Figure4 subject-list cell only. Source inventory and counts retain all released IDs. No effectiveness/accuracy decision.",
        "scope":"Behavior design columns only: Block/TrialInBlock, Condition, ProbedLoc, ProbedOri, Retrocue_Trigger and scheduled interruption direction. EEG: bounded HTTP ranges for FIF information and numerical event headers only. Never decode waveform, trial performance, reaction time, individual report or gaze series. Archive gaze filenames only. From interference-response FIF files inspect event-list length and timing/header structure only, since event labels may encode actual response.",
        "source_block_codes": {"NoInterference":1,"FixedEarly":2,"FixedMid":3,"FixedLate":4,"RandomEarly":5,"RandomMid":6,"RandomLate":7},
        "fixed_checks":[
            "Enumerate 34 behavior tables, EEG retrocue and interruption-response files by contained role, and gaze manifests. Treat moved files by their documented name. Preserve the 34 released roster independently of the published 30.",
            "Check the four nominal sides by orientation/finger cells, across seven delay and predictability conditions. Cross-check the base code, +0/+10/+20/+30 visual and orientation offset, and +40 for a scheduled left interference when delivered. Report any uncovered cell, including blank delay.",
            "Use origin-matching partial HTTP ranges and content length/ETag. Skip waveform data by tag size. Extract event IDs and sample-rate/epoch metadata within explicit limits. Do not use fields that record an actual key or reaction time from behavioral outcomes. FIF event IDs are source metadata and may be transformed labels.",
            "Compare retrocue design event counts to the planned behavior cells. Report event transformations, mismatch and unknown provenance rather than equating stored epochs to a verified raw recording."
        ],
        "decision":"Event-level support may separate remembered location from orientation-linked prescribed index finger. Orientation and hand are collinear. No independent optical, mechanical press, true muscle onset or causal preprocessing claims. No EEG scoring. No change to the original frozen studies.",
        "files":sorted(files,key=lambda o:(o["archive_folder"],o["name"]))
    }
    with Path("Protocol.json").open("x") as handle:
        json.dump(plan,handle,indent=2)
        handle.write("\n")
if __name__=="__main__":freeze()
