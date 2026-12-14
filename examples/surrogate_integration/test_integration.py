"""Run with Python, NumPy and SciPy. No EEG or model weights are needed."""
from itertools import product
import json
import numpy as np
from integration import block, diagnostics
from direct import direct, verify

def check():
    # All independent sign combinations, with the fundamental phase moving alone.
    t = 2*np.pi*np.arange(20)/20
    def wave(a, phi):
        return a*np.cos(t+phi) + 0.4*np.cos(3*t)
    def score(w):
        v = np.fft.rfft(w)[1]/10
        return .5+.2*(abs(v)-1.5)+.2*np.sin(np.angle(v))
    shifts, err, panel = [], [], []
    for left, right in product([-np.pi/2, np.pi/2], repeat=2):
        pair = []
        for amp, phi in [(1,left),(2,right)]:
            base, alt = wave(amp,0), wave(amp,phi)
            err.append(abs(abs(np.fft.rfft(base))**2-abs(np.fft.rfft(alt))**2).max())
            shifts.append(min(np.linalg.norm(alt-q*np.roll(base,d))/np.linalg.norm(base)
                              for q in [-1,1] for d in range(20)))
            pair.append(score(alt))
        panel.append(pair)
    w = block([0,1],[score(wave(1,0)),score(wave(2,0))],np.transpose(panel))
    assert w["total"] == .25 and w["residual"] == 0 and min(shifts) > .1 and max(err)<1e-10
    # AUC need not increase when the scores are integrated.
    neg = block([0,1],[.4,.6],[[.5]*4,[.51,.51,.51,.05]])
    assert neg["order_effect"] == -.75
    mx = 0.
    # Exact small grids with ties, then larger fixed synthetic panels.
    for vals in product([0.,.5,1.],repeat=6):
        x, z = vals[:2], np.array(vals[2:]).reshape(2,2)
        a,b = block([0,1],x,z),direct([0,1],x,z)
        mx = max(mx,max(abs(a[k]-b[k]) for k in a))
    g = np.random.default_rng(20261214)
    for n in (5,45,80,120):
        y = np.arange(n)%2
        x, z = g.random(n).astype('f'), g.random((n,32)).astype('f')
        for scores in (z,z.round(1),np.repeat(x[:,None],32,1)):
            a,b = diagnostics(y,x,scores),verify(y,x,scores)
            mx = max(mx,max(abs(a[k]-b[k]) for k in a))
            assert abs(a['brier_randomized']-a['brier_integrated']-31*a['brier_draw_variance']/32)<1e-12
    assert mx < 1e-12
    return dict(grid_cases=729,full_panels=12,max_discrepancy=mx,
                positive_order_effect=w["order_effect"],negative_order_effect=neg["order_effect"],
                min_distance_signed_roll=min(shifts),max_periodogram_error=max(err),
                zero_label_increment_example_residual=w['residual'])

if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
