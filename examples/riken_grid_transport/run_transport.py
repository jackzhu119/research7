import fcntl
import hashlib
import json
import os
import urllib.error
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from time import sleep

from frozen_detector import ONSET_CODES, digital_markers, ranged_photosensor, two_algorithms
from grid_transport import summarize

ROOT = Path(__file__).resolve().parent
REQUIRED_DETECTOR_SHA = "80cba1fee234546022fd23badf8d5cf08ef2a471178a9f18ccdae2a299a7d91b"
WINDOWS = {
    "native_relative_inclusive_start": -150,
    "native_relative_exclusive_end": 600,
    "search_interior_min_samps_each_side": 50,
    "secondary_half_filter_span_samples": 10,
}


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256((ROOT/path).read_bytes()).hexdigest()


def write(name, data):
    final = ROOT/name
    temporary = final.with_suffix(".tmp")
    with temporary.open("x") as output:
        output.write(json.dumps(data, indent=2, sort_keys=True) + "\n")
        output.flush()
        os.fsync(output.fileno())
    temporary.replace(final)


def record_identity():
    return {"phase":"running","started_utc":now(),"pid":os.getpid(),
            "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
            "plan_sha256":sha("Protocol.json"),"runner_sha256":sha("run_transport.py"),
            "source_manifest_sha256":sha("Source-Manifest.json"),
            "detector_sha256":sha("frozen_detector.py"),
            "analysis_sha256":sha("grid_transport.py"),"input_manifest_sha256":sha("Input-Manifest.sha256")}


def one(job):
    run, event = job
    source = {"url":run["binary_url"],"container_bytes":run["binary_size"],
              "channels":67,"photosensor_zero_based_channel":66,"windows":WINDOWS}
    row = {"run":run["run"],"sample":event[0],"code":event[1]}
    try:
        receipt, trace, photo = ranged_photosensor(source, event)
    except (TimeoutError, OSError, RuntimeError) as error:
        row.update(global_delay_samples=None,local_delay_samples=None,polarity=0,
                   unobserved_reason=type(error).__name__)
        return row, b""
    start = WINDOWS["native_relative_inclusive_start"]
    minimum = WINDOWS["search_interior_min_samps_each_side"]
    primary, alternate, polarity = two_algorithms(trace, minimum, WINDOWS["secondary_half_filter_span_samples"])
    bounds = (minimum, len(trace)-minimum)
    row.update(receipt)
    row.update(global_delay_samples=None if primary is None else start + primary,
               local_delay_samples=None if alternate is None else start + alternate,
               polarity=polarity, estimate_on_search_boundary=primary in bounds or alternate in bounds,
               unobserved_reason="flat_or_nonfinite_sensor" if primary is None else None)
    return row, photo


def experiment():
    settings = json.loads((ROOT/"Protocol.json").read_text())["frozen_calibration"]
    sources = json.loads((ROOT/"Source-Manifest.json").read_text())["available_runs"]
    assert sha("frozen_detector.py")==REQUIRED_DETECTOR_SHA
    assert len(sources)==8 and len({x["run"] for x in sources})==8
    readout = []
    overall = []
    with ThreadPoolExecutor(max_workers=8) as pool, (ROOT/"Auxiliary.tmp").open("xb") as sensor:
        for source in sources:
            rows = []
            native = ROOT/source["native_header_and_events"]["vmrk"]["relative"]
            events = [x for x in digital_markers(native) if x[1] in ONSET_CODES]
            assert len(events)==source["planned_onsets"]==200
            for row, photo in pool.map(one, ((source,e) for e in events)):
                row.update(storage_start=sensor.tell(),storage_bytes=len(photo))
                sensor.write(photo)
                rows.append(row)
            overall.extend(rows)
            state = summarize(rows,settings)
            state.update(source_run=source["run"],
                         boundary_estimates=sum(r.get("estimate_on_search_boundary",False) for r in rows))
            readout.append(state)
            print(source["run"],state["planned"],state["measured"],state.get("median_delay_samples"),flush=True)
        sensor.flush()
        os.fsync(sensor.fileno())
    (ROOT/"Auxiliary.tmp").replace(ROOT/"Auxiliary.f32")
    write("Private-Edges.json", overall)
    write("Readout.json", {"by_run":readout,"totals":summarize(overall,settings),
                           "fixed_subject_runs":len(sources),"total_planned":sum(x["planned_onsets"] for x in sources),
                           "decoded_neural_or_behavior_values":False,"decoder_scoring_run":False})


if __name__ == "__main__":
    with (ROOT/".run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Completion.json").exists()
        for line in (ROOT/"Input-Manifest.sha256").read_text().splitlines():
            digest,name=line.split(maxsplit=1)
            assert sha(name)==digest
        receipt=record_identity()
        write("Execution.json",receipt)
        try:
            experiment()
        except Exception:
            receipt.update(phase="failed",finished_utc=now())
            write("Execution.json",receipt)
            raise
        receipt.update(phase="completed",finished_utc=now(),output_sha256=sha("Readout.json"),
                       auxiliary_sha256=sha("Auxiliary.f32"),private_rows_sha256=sha("Private-Edges.json"))
        write("Completion.json",receipt)
        write("Execution.json",receipt)
