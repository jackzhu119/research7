"""Verify cycle ambiguity count, two-sided margins, and a noisy sufficient certificate."""
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np


def circular_products(x):
    return np.sum(x * np.roll(x, 1, axis=1), axis=0)


def signed_assignments(n):
    return np.array([(1, *tail) for tail in product((-1, 1), repeat=n-1)])


def exact_example(name, data, signs):
    x = np.array([data], dtype=np.int64)
    x = x * np.array(signs)
    edges = circular_products(x)
    weights = np.abs(edges)
    target = int(sum(edges))
    total = int(sum(weights))
    parity = int(np.prod(np.sign(edges)))
    budget = (total - target) // 2
    matches = []
    for size in range(len(data) + 1):
        if (-1)**size == parity:
            matches.extend(edge_set for edge_set in combinations(range(len(data)), size)
                           if sum(weights[list(edge_set)]) == budget)
    assignments = signed_assignments(len(data))
    delta = np.array([abs(target - sum(circular_products(x*s))) for s in assignments])
    assert len(matches) == int(np.sum(delta == 0))
    alternative_min = int(min(d for s,d in zip(assignments,delta) if np.any(s!=1)))
    certificate = int(2 * (sum(np.sort(weights)[:2]) - (total - abs(target))))
    if certificate > 0:
        assert alternative_min >= certificate
    return dict(name=name, R=target,total_weight=total,edge_parity=parity,
                number_of_solutions_mod_sign=len(matches),negative_edge_subsets=[list(x) for x in matches],
                minimum_alternative_gap=alternative_min,two_sided_bound=certificate)


def noisy_check(name, orientation):
    n=6
    theta=2*np.pi*np.arange(n)/n
    x=np.vstack([np.cos(theta), np.sin(theta), .1*np.cos(2*theta)]) * orientation**np.arange(n)
    q=np.einsum("it,jt->tij",x,x)
    R=sum(circular_products(x))
    eta=.001
    rho=.003
    noise=np.zeros_like(q)
    noise[:,0,0]=np.linspace(-eta/3,eta/3,n)
    M=q+noise
    r_hat=R+rho/2
    norms=np.linalg.norm(M,axis=(1,2))
    lower=norms-eta
    upper=norms+eta
    d=2*eta
    assert np.min(lower)>d
    radius=d/np.sqrt(lower+np.sqrt(lower**2-d**2))
    dot=np.einsum("tij,tij->t",M,np.roll(M,1,axis=0))
    edge_upper=np.sqrt(np.maximum(0,dot+eta*(norms+np.roll(norms,1))+eta**2))
    assert np.all(edge_upper>=np.abs(circular_products(x)))
    complement_bound=sum(np.sort(edge_upper)[2:])
    drift=2*np.sqrt(sum(upper))*np.linalg.norm(radius)
    margin=2*(abs(r_hat)-rho-complement_bound)
    assert margin>drift
    # Apply all nonconstant signs to independently perturbed local factors.
    rng=np.random.default_rng(173)
    base=x+rng.normal(size=x.shape)*1e-4
    actual_dyad=np.einsum("it,jt->tij",base,base)
    # Compare to the same shared measurements, preserving e validity.
    allowed=np.all(np.linalg.norm(actual_dyad-M,axis=(1,2)) <= eta)
    assert allowed and abs(sum(circular_products(base))-r_hat)<=rho
    gaps=[abs(sum(circular_products(base*s))-r_hat)
          for s in signed_assignments(n) if np.any(s!=1)]
    assert min(gaps)>rho
    return dict(name=name, R=float(R), sign_margin=float(margin), drift_bound=float(drift),
                no_wrong_sign_pattern_fits=bool(min(gaps)>rho), minimum_wrong_sign_R_error=float(min(gaps)),
                allowed_perturbed_factors=bool(allowed))


def main(dest):
    variants=[
        exact_example("unique_while_cut_is_inconclusive",[2,3,5,7,11,13],[1,1,-1,-1,1,1]),
        exact_example("negative_coherence",[2,3,5,7,11,13],[1,-1,1,-1,1,-1]),
        exact_example("equal_weights_have_collisions",[2]*6,[1,1,-1,-1,1,1]),
    ]
    assert [x["number_of_solutions_mod_sign"] for x in variants]==[1,1,15]
    assert variants[0]["two_sided_bound"]<0 and variants[0]["minimum_alternative_gap"]>0
    assert variants[1]["two_sided_bound"]==variants[1]["minimum_alternative_gap"]>0
    checks=[noisy_check("positive",1),noisy_check("negative",-1)]
    result=dict(exact_ring_cases=variants,noise_measurement_tube_checks=checks,scope="constructed inputs only")
    with Path(dest).open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print(json.dumps(result))


if __name__=="__main__":
    main(sys.argv[1])
