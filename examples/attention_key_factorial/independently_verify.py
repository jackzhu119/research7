"""Independent forward design enumeration and exact retention sensitivity."""
from collections import Counter
from datetime import datetime,timezone
from fractions import Fraction
from hashlib import sha256
from itertools import combinations,product
import json
import os
from pathlib import Path

BITS=(0,1)


def sha(b):
    return sha256(b).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def out(name,value):
    p=Path(name)
    q=p.with_suffix(".pending")
    q.write_text(json.dumps(value,indent=2,sort_keys=True)+"\n")
    q.replace(p)


def sharp(right,left):
    overlap=max(Fraction(0),right+left-1)
    return 1-overlap*overlap/(2*right*left)


def check_grids():
    rows=[]
    for n in (6,7):
        masks=[subset for k in range(1,n+1) for subset in combinations(range(n),k)]
        maxima={}
        for right,left in product(masks,repeat=2):
            pair=(len(right),len(left))
            wins=sum(int(x>y)*2+int(x==y) for x in right for y in left)
            maxima[pair]=max(maxima.get(pair,Fraction(0)),Fraction(wins,2*pair[0]*pair[1]))
        assert all(s==sharp(Fraction(a,n),Fraction(b,n)) for (a,b),s in maxima.items())
        rows.append({"scores":n,"subset_pairs":len(masks)**2,"retention_classes":len(maxima)})
    return rows


def confirm_forward(primary):
    visible=Counter()
    combined=Counter()
    late_histories=Counter()
    locations=((1,7),(7,1),(3,5),(5,3),(2,6),(6,2))
    for pos in locations:
        for c,t,r,m,u,v in product(BITS,repeat=6):
            letter_rule=(r+u)%2
            letter_map=(m+v)%2
            feature=c if r==0 else t
            key=(feature+m)%2
            visible[(pos,c,t,r,letter_rule,letter_map,key)]+=1
            combined[(pos,c,t,r,letter_rule,letter_map,u,v,key)]+=1
    for c,t,r,u,v,noise,m in product(BITS,repeat=7):
        target=c if r==0 else t
        late_histories[(c,t,r,u,v,noise,(r+u)%2,(m+target)%2)]+=1
    assert visible and all(n==1 for n in visible.values())
    assert len(visible)==len(combined)==primary["early"]["design_rows_across_all_probe_definitions"]
    assert sum(t[:-1]+(1-t[-1],) in visible for t in visible)==len(visible)
    assert all(t[:-1]+(1-t[-1],) not in combined for t in combined)
    assert all(t[:-1]+(1-t[-1],) in late_histories for t in late_histories)
    # For a binary score, AUC is half of (1 + TPR - FPR).
    finite=Fraction(1,2)*(1+Fraction(3,4)-Fraction(1,4))
    assert finite==Fraction(primary["late"]["selected_auc_exact"])
    return {"independent_schedule_rows":len(visible),"current_cue_cells":len(visible)//2,
            "full_context_cells":len(combined),"late_fixed_histories":len(late_histories)//2,
            "binary_selection_counterexample_auc":str(finite)}


def main():
    plan=Path("Selection-Protocol.json").read_bytes()
    code=sha(Path(__file__).read_bytes())
    opening={"phase":"running","pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
             "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
             "protocol_sha256":sha(plan),"code_sha256":code,"started_utc":utc()}
    out("Selection-Execution.json",opening)
    try:
        sample=Path("Factorial-Readout.json").read_bytes()
        assert sha(sample)==json.loads(plan)["parent_output_sha256"]
        known=confirm_forward(json.loads(sample))
        examples=[(n,n) for n in (100,95,90,80,50)]+[(80,90),(90,100)]
        bound_examples=[]
        for a,b in examples:
            bound=sharp(Fraction(a,100),Fraction(b,100))
            bound_examples.append({"retention_right_pct":a,"retention_left_pct":b,
                                   "sharp_auc_fraction":str(bound),"sharp_auc_decimal":float(bound)})
        report={"parent_sha256":sha(sample),"independence_checks":known,
                "exact_score_grid_verification":check_grids(),"sensitivity_examples":bound_examples,
                "participant_data_used":False}
        out("Selection-Readout.json",report)
        end={**opening,"phase":"completed","completed_utc":utc(),
             "output_sha256":sha(Path("Selection-Readout.json").read_bytes())}
        out("Selection-Completion.json",end)
        out("Selection-Execution.json",end)
    except Exception:
        out("Selection-Execution.json",{**opening,"phase":"failed","failed_utc":utc()})
        raise


if __name__=="__main__":
    main()
