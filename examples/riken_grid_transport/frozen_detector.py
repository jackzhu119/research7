import csv
import hashlib
import io
import json
import math
import re
import struct
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
from statistics import median

ONSET_CODES = frozenset({2, 4, 8, 16, 130, 132, 136, 144})
OFFSET_CODES = frozenset(code + 1 for code in ONSET_CODES)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digital_markers(path):
    markers = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        m = re.fullmatch(r"Mk\d+=Stimulus,S\s*(\d+),(\d+),\d+,\d+", line)
        if not m:
            continue
        code, sample = map(int, m.groups())
        if code in ONSET_CODES | OFFSET_CODES:
            markers.append((sample - 1, code))
    assert len(markers) == 400 and len(set(markers)) == 400
    assert all(b[1] == a[1] + 1 for a, b in zip(markers[::2], markers[1::2], strict=True))
    assert all(left[0] < right[0] for left, right in zip(markers, markers[1:]))
    return markers


def verify_events(path, markers, fs):
    reader = csv.DictReader(io.StringIO(path.read_text(encoding="utf-8-sig")), delimiter="\t")
    events = []
    for row in reader:
        code = int(row["trigger_value"])
        if code in ONSET_CODES | OFFSET_CODES:
            sample = Fraction(row["onset"]) * fs
            assert sample.denominator == 1
            events.append((int(sample), code))
    assert events == markers


def ranged_photosensor(plan, marker):
    sample, code = marker
    w = plan["windows"]
    start = sample + w["native_relative_inclusive_start"]
    stop = sample + w["native_relative_exclusive_end"]
    stride = plan["channels"] * 4
    ch = plan["photosensor_zero_based_channel"] * 4
    lo, hi = start*stride, stop*stride - 1
    count = stop - start
    assert lo >= 0 and hi < plan["container_bytes"]
    url = plan["url"] + f"?native_span={lo}-{hi}"
    request = urllib.request.Request(url, headers={"Range":f"bytes={lo}-{hi}", "Accept-Encoding":"identity"})
    expected = f"bytes {lo}-{hi}/{plan['container_bytes']}"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                if response.status != 206 or response.headers.get("Content-Range") != expected:
                    raise RuntimeError("Server did not supply the exact frozen byte span")
                payload = response.read(hi - lo + 2)
            if len(payload) != hi - lo + 1:
                raise RuntimeError("Truncated bounded response")
            signal = [struct.unpack_from("<f", payload, i*stride + ch)[0] for i in range(count)]
            photo_only = struct.pack(f"<{count}f", *signal)
            return {"sample": sample, "code": code, "anchor_window_start": start,
                    "byte_start": lo, "byte_end": hi, "photosensor_sha256": sha(photo_only)}, signal, photo_only
        except (OSError, TimeoutError):
            if attempt == 2:
                raise
            time.sleep(attempt + 1)


def two_algorithms(window, left, filter_span):
    if not all(math.isfinite(v) for v in window) or max(window) == min(window):
        return None, None, 0
    series = [0.0]
    for val in window:
        series.append(series[-1] + (val - window[0]))
    n = len(window)
    allowed = range(left, n-left+1)

    def global_step(i):
        # This is the SSE improvement of a split relative to a single mean.
        signed = (series[n]-series[i]) / (n-i) - series[i] / i
        return signed * signed * i * (n-i) / n

    def local_step(i):
        return abs(series[i+filter_span] - 2*series[i] + series[i-filter_span])

    best = max(allowed, key=global_step)
    alternate = max(allowed, key=local_step)
    sign = (series[n] - series[best])/(n-best) - series[best]/best
    return best, alternate, (sign > 0) - (sign < 0)


def audit(root):
    plan = json.loads((root/"Protocol.json").read_text())
    header = (root/"headers"/"Native.vhdr").read_text(encoding="utf-8-sig")
    assert all(s in header for s in ("NumberOfChannels=67","Ch67=PhotoSensor","SamplingInterval=100",
                                   "DataOrientation=MULTIPLEXED","IEEE_FLOAT_32","UseBigEndianOrder=NO"))
    markers = digital_markers(root/"headers"/"Native.vmrk")
    verify_events(root/"headers"/"Events.tsv", markers, plan["sample_hz"])
    win = plan["windows"]
    withheld = root/"Photosensor-Only.f32"
    with ThreadPoolExecutor(max_workers=6) as pool, withheld.with_suffix(".tmp").open("xb") as output:
        measurements = list(pool.map(lambda mark: ranged_photosensor(plan, mark), markers))
        rows = []
        for row, trace, normalized in measurements:
            output.write(normalized)
            step, alt, sign = two_algorithms(trace, win["search_interior_min_samps_each_side"],
                                             win["secondary_half_filter_span_samples"])
            anchor = win["native_relative_inclusive_start"]
            row.update(kind="onset" if row["code"] in ONSET_CODES else "offset",
                       global_delay_samples=None if step is None else anchor+step,
                       local_delay_samples=None if alt is None else anchor+alt,
                       polarity=sign)
            rows.append(row)
    withheld.with_suffix(".tmp").replace(withheld)

    def stats(values):
        return {"minimum":min(values),"median":median(values),"maximum":max(values)} if values else None

    summary = {}
    for kind in ("onset","offset"):
        group = [row for row in rows if row["kind"] == kind]
        measurable = [r for r in group if r["global_delay_samples"] is not None]
        summary[kind] = {"planned":len(group),"measured":len(measurable),"unresolved":len(group)-len(measurable),
                         "digital_to_light_delay_samples":stats([r["global_delay_samples"] for r in measurable]),
                         "absolute_algorithm_difference_samples":stats([abs(r["global_delay_samples"]-r["local_delay_samples"]) for r in measurable]),
                         "positive_polarity":sum(r["polarity"]==1 for r in measurable),
                         "negative_polarity":sum(r["polarity"]==-1 for r in measurable)}
    result = {"clock_hz":plan["sample_hz"],"full_marker_and_bids_agreement":len(markers),
              "summary":summary,"native_neural_values_decoded":False,
              "scoring_run":False,"bounded_photo_only_binary_sha256":sha(withheld.read_bytes())}
    (root/"Readout.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    (root/"Private-Edge-Readout.json").write_text(json.dumps(rows,indent=2,sort_keys=True)+"\n")
    print(json.dumps(result))
