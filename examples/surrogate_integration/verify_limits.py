"""Independent rational enumeration and synthetic checks for finite_limits."""
import json
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, exp
from finite_limits import margin_bias, signed_step_rank, rare_event, matching_proxy, radius


def rank(x):
    return F(1) if x>0 else F(0) if x<0 else F(1,2)


def counts(D,p):
    return [comb(D,i)*p**i*(1-p)**(D-i) for i in range(D+1)]


def binomial_check(D,p,q):
    u, v = counts(D,p), counts(D,q)
    return sum(x*y*rank(i+j-D) for i,x in enumerate(u) for j,y in enumerate(v))


def testing_bound(D,delta):
    # Independent two-count likelihood overlap, original R and L coordinates.
    u, v = counts(D,(1+delta)/2), counts(D,(1-delta)/2)
    return sum(min(a*b,c*d) for (a,c),(d,b) in product(zip(u,v),repeat=2))/2


def matching_check():
    # Heterogeneous independent trial scores, deliberately unequal group sizes.
    # First two are right, last three left. The weighted MGF check uses one block.
    probabilities = [F(i,7) for i in (1,6,2,3,5)]
    values = [(0,5),(2,4),(0,3),(1,6),(3,5)]
    law = []
    for bits in product((0,1),repeat=5):
        x=[v[j] for v,j in zip(values,bits)]
        prob=F(1)
        for p,z in zip(probabilities,bits):
            prob*=p if z else 1-p
        h=[rank(x[i]-x[j]) for i in range(2) for j in range(2,5)]
        law.append((prob,h))
    pairs=[(i,3+j) for i,j in permutations(range(3),2)]
    means=[sum(prob*h[k] for prob,h in law) for k in range(6)]
    assert len({means[i]+means[j] for i,j in pairs})>1
    centered=[]
    for prob,h in law:
        residual=[x-m for x,m in zip(h,means)]
        vals=[(residual[i]+residual[j])/2 for i,j in pairs]
        t=sum(residual)/6
        assert t==sum(vals)/len(vals)
        centered.append((prob,t,vals))
    V=matching_proxy([(F(1),2,3)],1)
    assert V==F(1,2)
    for k in range(-8,9):
        full=sum(float(p)*exp(k*float(t)) for p,t,_ in centered)
        avg=sum(float(p)*sum(exp(k*float(v)) for v in a)/len(a) for p,_,a in centered)
        assert full<=avg+1e-10 and avg<=exp(k*k*float(V)/8)+1e-10
    assert matching_proxy([(F(1,3),2,3),(F(2,3),5,4)],4)==F(1,24)
    # One common fair bit for the entire cohort violates trial independence.
    wrong_radius=radius(matching_proxy([(F(1),100,100)],4),1)
    assert wrong_radius<.5    # actual absolute error is always 1/2
    return dict(configurations=len(law),assignments=len(pairs),mgf_checks=17,
                global_bit_absolute_error=.5,invalid_independence_radius=wrong_radius)


def run():
    if not __debug__:
        raise RuntimeError('Assertions required')
    checked=0
    moments={}
    for D in (1,2,3,4,8,16,32):
        for p,q in product([F(i,8) for i in range(9)],repeat=2):
            diff=p+q-1
            v=binomial_check(D,p,q)
            assert v==signed_step_rank(D,p,q)
            assert abs(v-rank(diff))<=margin_bias(D,abs(diff))
            if diff==0:
                assert v==F(1,2)
            if p==q and diff!=0:
                assert abs(v-rank(diff))==margin_bias(D,abs(diff))
            checked+=1
        table={}
        for delta in [F(0),F(1,50),F(1,10),F(1,4),F(1,2),F(1)]:
            e=testing_bound(D,delta)
            assert e==margin_bias(D,delta)
            if delta:
                assert 1-binomial_check(D,(1+delta)/2,(1+delta)/2)==e
            table[str(delta)]=float(e)
        r=rare_event(D)
        p=r['p']
        for left,bias in [(p/2,'positive_gap_rank_bias'),(p,'tie_rank_bias')]:
            direct=sum(w*rank(F(k,D)-left) for k,w in enumerate(counts(D,p)))
            assert direct-rank(p-left)==r[bias]
        assert r['positive_gap_rank_bias']==r['finite_order_expectation']-r['positive_gap_order_limit']
        moments[D]=dict(minimax_abs_bias=table,rare={k:float(v) for k,v in r.items()})
    return dict(assumption='Independent bounded score laws, finite draws',
                independent_grid_checks=checked,testing_overlap_checks=len(moments)*6,
                rare_checks=2*len(moments),by_draws=moments,matching=matching_check(),passed=True)


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
