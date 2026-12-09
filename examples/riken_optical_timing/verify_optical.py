import fcntl
import hashlib
import json
import os
import struct
import urllib.request
from datetime import datetime, timezone
from math import fsum
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def save(file, item):
    f = ROOT / file
    t = f.with_suffix(".tmp")
    with t.open("x") as output:
        output.write(json.dumps(item, indent=2, sort_keys=True)+"\n")
        output.flush()
        os.fsync(output.fileno())
    t.replace(f)


def anchor_by_direct_mean(x, candidates, local):
    def difference(i):
        if local:
            return abs(fsum(x[i-local:i])-fsum(x[i:i+local]))/local
        n = len(x)
        delta = fsum(x[:i])/i - fsum(x[i:])/(n-i)
        return delta**2 * i * (n-i)
    return max(candidates, key=difference)


def verify():
    load = lambda name: json.loads((ROOT/name).read_text())
    plan = load("Protocol.json")
    check = load("Verification-Protocol.json")
    rows = load("Private-Edge-Readout.json")
    observed = load("Readout.json")
    photos = (ROOT/"Photosensor-Only.f32").read_bytes()
    assert len(rows)==400
    win = plan["windows"]
    start = win["native_relative_inclusive_start"]
    count = win["native_relative_exclusive_end"] - start
    payload_size = 4 * count
    assert len(photos)==payload_size*len(rows)
    rered = []
    for j,row in enumerate(rows):
        light = photos[j*payload_size:(j+1)*payload_size]
        assert sha(light)==row["photosensor_sha256"]
        if j not in check["window_ordinals_zero_based"]:
            continue
        a,b = row["byte_start"],row["byte_end"]
        independent_url = plan["url"] + f"?verify_span={a}-{b}"
        ask = urllib.request.Request(independent_url,headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"})
        with urllib.request.urlopen(ask,timeout=25) as result:
            assert result.status == 206
            assert result.headers["Content-Range"] == f"bytes {a}-{b}/{plan['container_bytes']}"
            package = result.read(b-a+2)
        assert len(package) == b-a+1
        stride = (b-a+1)//count
        assert stride == 268
        independently_extracted = b"".join(package[k+264:k+268] for k in range(0,len(package),stride))
        assert independently_extracted == light
        volts = struct.unpack("<"+"f"*count, light)
        p = win["search_interior_min_samps_each_side"]
        possible = range(p,count-p+1)
        assert anchor_by_direct_mean(volts,possible,0)+start == row["global_delay_samples"]
        assert anchor_by_direct_mean(volts,possible,win["secondary_half_filter_span_samples"])+start == row["local_delay_samples"]
        rered.append(j)
    for kind in ("onset","offset"):
        group = [row for row in rows if row["kind"] == kind]
        scored = [row for row in group if row["global_delay_samples"] is not None]
        cluster = observed["summary"][kind]
        delays = sorted(row["global_delay_samples"] for row in scored)
        diffs = sorted(abs(row["global_delay_samples"]-row["local_delay_samples"]) for row in scored)
        assert (len(group),len(scored)) == (cluster["planned"],cluster["measured"])
        assert cluster["unresolved"]==len(group)-len(scored)
        assert cluster["positive_polarity"]==sum(x["polarity"]>0 for x in scored)
        assert cluster["negative_polarity"]==sum(x["polarity"]<0 for x in scored)
        for label, candidates in (("digital_to_light_delay_samples", delays),("absolute_algorithm_difference_samples", diffs)):
            assert cluster[label] == dict(minimum=candidates[0],median=median(candidates),maximum=candidates[-1])
    return {"same_auxiliary_window_shas":len(rows),"independent_native_ranges_compared":rered,
            "full_summary_matches":True,"native_neural_values_decoded":False}


if __name__ == "__main__":
    with (ROOT/".verify.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Independent-Completion.json").exists()
        for row in (ROOT/"Verification-Manifest.sha256").read_text().splitlines():
            digest, name = row.split(maxsplit=1)
            assert sha((ROOT/name).read_bytes())==digest
        started = datetime.now(timezone.utc).isoformat()
        save("Independent-Readout.json",verify())
        save("Independent-Completion.json",{
            "phase":"completed","started_utc":started,"finished_utc":datetime.now(timezone.utc).isoformat(),
            "pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
            "plan_sha256":sha((ROOT/"Verification-Protocol.json").read_bytes()),
            "input_manifest_sha256":sha((ROOT/"Verification-Manifest.sha256").read_bytes()),
            "code_sha256":sha(Path(__file__).read_bytes()),
            "output_sha256":sha((ROOT/"Independent-Readout.json").read_bytes())
        })
        print("400 auxiliary-window SHA checks. Six independent native-range and estimator checks.")
