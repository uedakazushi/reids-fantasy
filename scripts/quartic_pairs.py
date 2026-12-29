"""Finite inequalities for pairs of rational normal curves. Python 3.8+."""
from quartic_folds import TYPES


def distinct_spans(degrees, v):
    u = 4
    r = len(degrees)
    n = r+3
    for m in range(max(0,u+v-n),v+1):
        k,l = u-m,v-m
        base = (m+1)*(n-u-v+m)
        if l == 0:
            if k == 0:
                continue
            for p in ([4] if k==1 else range(v+2)):
                for s in range(1,p+1):
                    h = p if s==p else p-1
                    if v==1 and s!=p:
                        continue
                    cost = base+(k-1)*p+(v-1)*s
                    loss = sum(h if a==2 else s for a in degrees)
                    yield cost-loss, (m,'contained',p,s,h)
            continue
        for p in ([u] if k==1 else range(m+2)):
            for q in ([v] if l==1 else range(m+2)):
                init = base+(k-1)*p+(l-1)*q
                for h in range(1,min(p,q)+1):
                    for s in range(h+1):
                        if s==0 and (v!=u or 2 not in degrees):
                            continue
                        if s<h and min(p,q)==h:
                            continue
                        for t in range(1,min(p,q)+1):
                            if t<h or (t==h and s<h):
                                continue
                            rel = max(m*s,h+(m-1)*t-t*(t-1)//2)
                            loss = sum(h if a==2 else s for a in degrees)
                            yield init+rel-loss, (m,p,q,s,h,t)


def same_span(degrees):
    if len(degrees)==4: # Four independent quadrics rule out common spans.
        return
    for z in range(4):
        for s in range(z+4):
            cost = 5*(len(degrees)-1)+max(2*min(s,5),2*z if z>=2 else 0)
            loss = sum(3+z if a==2 else max(z-1,s) if a==3 else s for a in degrees)
            if len(degrees)==1 and s==0:
                continue
            yield cost-loss, ('equal',z,s)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    for degrees in TYPES:
        pairs = list(same_span(degrees))
        for v in range(1,5):
            pairs.extend((b,(v,)+data) for b,data in distinct_spans(degrees,v))
        bad = [(b,data) for b,data in pairs if b<=0]
        assert not bad, bad
        print(degrees, len(pairs), min(b for b,data in pairs))
