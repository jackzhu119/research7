"""Exact support, nuisance invariance, and future-key selection checks."""
import argparse
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path

BIT=(0,1)


def digest(data):
    return sha256(data).hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name,data):
    dest=Path(name)
    pending=dest.with_suffix(".pending")
    pending.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    pending.replace(dest)


def auc(rows):
    high=[score for label,score in rows if label==1]
    low=[score for label,score in rows if label==0]
    win=sum(2*(a>b)+(a==b) for a in high for b in low)
    return Fraction(win,2*len(high)*len(low))


def early_schedule(p):
    for a,b,r,key in product(BIT,repeat=4):
        u=r^a
        mapping=key^p[r]
        v=mapping^b
        yield (a,b,r,key,u,v,mapping)


def finite_design(anchor,plan):
    sha0=digest((anchor/"Geometry-Readout.json").read_bytes())
    sha1=digest((anchor/"Independent-Verification.json").read_bytes())
    assert sha0==plan["anchor"]["arnau_equal_horizontal_receipt_sha256"]
    assert sha1==plan["anchor"]["arnau_equal_horizontal_independent_sha256"]
    observed=json.loads((anchor/"Geometry-Readout.json").read_bytes())
    equal=observed["configuration_counts"]["equal_x"]
    assert equal["configurations"]==86 and equal["people_with_both_directions_in_a_stratum"]==1
    locations=((1,7),(7,1),(2,6),(6,2),(3,5),(5,3))
    observed_overlap=Counter()
    context_overlap=Counter()
    counts=Counter()
    for pos,p in product(locations,product(BIT,repeat=2)):
        schedule=list(early_schedule(p))
        assert len(schedule)==16 and len({tuple(row[:4]) for row in schedule})==16
        assert len({(r,m,u,v) for _,_,r,_,u,v,m in schedule})==16
        for a,b,r,key,u,v,m in schedule:
            assert a==r^u and b==m^v and key==m^p[r]
            observed_overlap[pos,p,r,a,b,key]+=1
            context_overlap[pos,p,r,a,b,u,v,key]+=1
        for r in BIT:
            context=[(a,b,k,v) for a,b,rr,k,u,v,m in schedule if r==rr]
            for rating in product(range(4),repeat=4):
                result=auc([(k,rating[2*a+b]) for a,b,k,v in context])
                assert result==Fraction(1,2)
                counts["current_symbol_nuisance_auc_checks"]+=1
            context_ratings=[(k,b^v^p[r]) for a,b,k,v in context]
            assert auc(context_ratings)==1
            counts["context_oracle_auc_checks"]+=1
    observed=Counter(sum(observed_overlap[(*s,k)]>0 for k in BIT) for s in {t[:-1] for t in observed_overlap})
    full=Counter(sum(context_overlap[(*s,k)]>0 for k in BIT) for s in {t[:-1] for t in context_overlap})
    assert observed=={2:192} and full=={1:384}
    return {
        "ordered_equal_horizontal_positions":len(locations),
        "physical_feature_sets_per_positions":4,
        "exact_physical_probes":len(locations)*4,
        "rows_required_per_fixed_probe_for_full_current_symbol_cross":16,
        "design_rows_across_all_probe_definitions":sum(observed_overlap.values()),
        "current_symbol_cells_by_key_state_count":observed,
        "current_and_context_symbol_cells_by_key_state_count":full,
        "tested_current_symbol_score_assignments_per_probe_rule":256,
        "current_symbol_nuisance_auc_exact":"1/2",
        "observable_context_parity_oracle_auc_exact":"1",
        "case_counts":counts,
    }


def late_cases():
    cells=Counter()
    for f0,f1,r,u,v,other,m in product(BIT,repeat=7):
        cue=r^u
        history=(f0,f1,r,cue,u,v,other)
        key=(f0 if r==0 else f1)^m
        cells[history,key]+=1
    for history,key in cells:
        assert cells[history,key]==cells[history,1-key]==1
    rows=[(key,history[-1]) for (history,key),count in cells.items() for _ in range(count)]
    assert auc(rows)==Fraction(1,2)
    # Uniform pre score, independent future key, and four future noise states.
    complete=[]
    selected=[]
    for score,key,u in product(BIT,BIT,range(4)):
        complete.append((key,score))
        if u<(3 if score==key else 1):
            selected.append((key,score))
    retention_by_key=Counter(k for k,s in selected)
    retention_by_score=Counter(s for k,s in selected)
    assert retention_by_score==retention_by_key=={0:4,1:4}
    assert auc(complete)==Fraction(1,2) and auc(selected)==Fraction(3,4)
    return {
        "balanced_fixed_pre_histories":len(cells)//2,
        "fair_late_key_cases":len(cells),
        "full_auc_exact":str(auc(complete)),
        "selected_auc_exact":str(auc(selected)),
        "selected_out_of":len(complete),"selected_n":len(selected),
        "kept_counts_by_key":retention_by_key,"kept_counts_by_pre_score":retention_by_score,
    }


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("anchor",type=Path)
    args=cli.parse_args()
    protocol=Path("Protocol.json").read_bytes()
    start={"pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
           "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
           "protocol_sha256":digest(protocol),"code_sha256":digest(Path(__file__).read_bytes()),
           "phase":"running","started_utc":now()}
    save("Execution.json",start)
    try:
        data={"early":finite_design(args.anchor,json.loads(protocol)),"late":late_cases(),
              "participant_data_or_frozen_scores_used":False}
        save("Factorial-Readout.json",data)
        done={**start,"phase":"completed","completed_utc":now(),
              "output_sha256":digest(Path("Factorial-Readout.json").read_bytes())}
        save("Completion.json",done)
        save("Execution.json",done)
    except Exception:
        save("Execution.json",{**start,"phase":"failed","failed_utc":now()})
        raise


if __name__=="__main__":
    main()
