"""Independent finite arithmetic checks, excluding any trained decoder."""
from itertools import permutations
from math import gcd,isqrt
import json
from finite_orbit import check, trace_set
from regularity import harmonic_certificate

# Literal time samples, independent of the parameter generator.
REFERENCE=((25,7,-23,-9),(32,8,-32,-8),(48,8,-48,-8))


def projection(old,new):
    # Cross-correlate at lags 0 and 1 after subtracting opposite time points.
    w=[new[t]-new[(t+2)%4] for t in range(4)]
    p=sum(old[t]*w[t] for t in range(4))
    q=sum(old[t]*w[(t-1)%4] for t in range(4))
    return p,q


def reduced(a,b):
    if a==b==0:
        return (1,0)
    g=gcd(abs(a),abs(b))
    return (a//g,b//g)


def candidate_set():
    vals={(0,0)}
    for row in REFERENCE:
        summands={projection(row,v) for v in permutations(row)}
        vals={(x+u,y+v) for x,y in vals for u,v in summands}
    return {reduced(*pair) for pair in vals}


def order_exact(old,angle):
    # Work in cut coordinates. Two times each sample after a phase
    # rotation is ((x[t]-x[t+2])*p+(x[t+1]-x[t-1])*q)/norm
    # plus x[t]+x[t+2]. Bracket norm on a dyadic rational interval.
    p,q=angle
    r=p*p+q*q
    scale=1<<60
    lo=isqrt(r*scale*scale)
    hi=lo+int(lo*lo!=r*scale*scale)
    bounds=[]
    for t in range(4):
        a=(old[t]-old[t-2])*p+(old[(t+1)%4]-old[t-1])*q
        b=old[t]+old[t-2]
        bounds.append(tuple(sorted((a*scale+b*lo,a*scale+b*hi))))
    def ahead(i,j):
        u,v=bounds[i]
        x,y=bounds[j]
        if v<x:
            return True
        if y<u:
            return False
        # Equal endpoints imply equal coefficients since the bracket
        # width is one integer, or the norm itself is exact.
        assert u==x and v==y
        return i<j
    ranks=[sum(ahead(i,j) for i in range(4)) for j in range(4)]
    assert sorted(ranks)==list(range(4))
    return tuple(sorted(old)[j] for j in ranks),4-len(set(bounds))


def reset(direction,cut):
    p=q=ties=0
    for ref in REFERENCE:
        old=ref[cut:]+ref[:cut]
        new,t=order_exact(old,direction)
        a,b=projection(old,new)
        p+=a
        q+=b
        ties+=t
    return reduced(p,q),ties


def initial_cell():
    # Twice the initial sample divided by positive cos(theta)
    # equals A + r B + C sqrt(1+r*r). Check every adjacent gap
    # on the full open interval by a linear lower bound at both ends.
    for row,order in zip(REFERENCE,((2,3,1,0),(2,1,3,0),(2,1,3,0))):
        for i,j in zip(order,order[1:]):
            a,b,c=[f(j)-f(i) for f in (lambda t:row[t]-row[t-2],
                    lambda t:row[(t+1)%4]-row[t-1],lambda t:row[t]+row[t-2])]
            bounds=[3*(p*a+b)-4*p*abs(c) for p in (3,4)]
            assert min(bounds)>=0 and max(bounds)>0


def test():
    assert __debug__
    initial_cell()
    choices,maps,results=check()
    assert choices==candidate_set()
    count=0
    for cut,mapping in enumerate(maps):
        other={z:reset(z,cut) for z in choices}
        assert mapping==other
        assert reset((7,2),cut)==((3,1),0)
        history=trace_set(choices,mapping)
        # Verify all image sets backwards by preimage depth, including cycles.
        predecessors={z:set() for z in choices}
        for key,(dest,_) in other.items():
            predecessors[dest].add(key)
        depths={z:1 for z in choices}
        for i in range(2,25):
            depths={z:1+max((depths[u] for u in predecessors[z]),default=0)
                    for z in choices}
            assert {k for k,v in depths.items() if v>=i}==history[i-1]
        count+=len(mapping)
    # Verify the hand-calculated direction and the sign of the DFT rotation.
    assert projection(REFERENCE[0],(25,-9,-23,7))==(2048,1536)
    return dict(checked_transitions=count,exact=results,
                witness=[harmonic_certificate(n) for n in (4,6,8,16,500)],
                scope='Exact finite state and auxiliary numeric certificates. No participant or model data.',
                passed=True)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,allow_nan=False))
