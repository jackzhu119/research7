import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from fractions import Fraction
from itertools import groupby, product
from pathlib import Path

root = Path(__file__).resolve().parent


def histogram_candidates(d, cap):
    histograms = [(a, b, d - a - b) for a in range(d + 1) for b in range(d + 1 - a)]
    return [(p, q) for p, q in product(histograms, repeat=2)
            if sum(abs(x - y) for x, y in zip(p, q, strict=True)) <= 2 * cap]


def strength(pair):
    r, l = pair
    return (False, Fraction(r, l)) if l else (True, Fraction(0))


def twice_rank_wins(weighted):
    negative_below = 0
    wins = 0
    for _, equivalent_iter in groupby(sorted(weighted, key=strength), key=strength):
        equivalent = list(equivalent_iter)
        positive = sum(p for p, _ in equivalent)
        negative = sum(n for _, n in equivalent)
        wins += positive * (2 * negative_below + negative)
        negative_below += negative
    return wins


def audit(plan):
    d = plan["denominator"]
    findings = []
    for case in plan["cases"]:
        r, l = case["positive"], case["negative"]
        pools = [histogram_candidates(d, cap) for cap in case["caps"]]
        result = -1
        inspected = 0
        for conditional in product(*pools):
            weighted = [(r[index] * x, l[index] * y)
                        for index, (xs, ys) in enumerate(conditional)
                        for x, y in zip(xs, ys, strict=True) if r[index] * x or l[index] * y]
            result = max(result, twice_rank_wins(weighted))
            inspected += 1
        value = Fraction(result, 2 * d**4)
        assert str(value) == case["expected_auc"] and inspected == case["expected_tables"]
        findings.append({**case, "checked_tables": inspected, "sharp_rank_auc": str(value)})
    return findings


def write(name, result):
    path = root / name
    tmp = path.with_suffix(".tmp")
    with tmp.open("x") as out:
        out.write(json.dumps(result, indent=2, sort_keys=True) + "\n")
        out.flush()
        os.fsync(out.fileno())
    tmp.replace(path)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    with (root / ".independent.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (root / "Independent-Completion.json").exists()
        for line in (root / "Independent-Manifest.sha256").read_text().splitlines():
            checksum, path = line.split(maxsplit=1)
            assert sha(root / path) == checksum
        start = datetime.now(timezone.utc).isoformat()
        plan = root / "Independent-Protocol.json"
        write("Independent-Readout.json", {"row_distributions": audit(json.loads(plan.read_text())),
                                          "participant_data_used": False})
        finished = datetime.now(timezone.utc).isoformat()
        write("Independent-Completion.json", {
            "phase": "completed", "started_utc": start, "finished_utc": finished,
            "pid": os.getpid(), "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks": Path("/proc/self/stat").read_text().split(") ", 1)[1].split()[19],
            "plan_sha256": sha(plan), "code_sha256": sha(Path(__file__)),
            "input_manifest_sha256": sha(root / "Independent-Manifest.sha256"),
            "output_sha256": sha(root / "Independent-Readout.json"),
        })
        print("Verified", len(json.loads(plan.read_text())["cases"]), "independent rank grids")
