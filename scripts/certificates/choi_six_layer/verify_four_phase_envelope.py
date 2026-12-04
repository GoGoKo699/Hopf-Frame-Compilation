"""Recheck the local witnesses with output phases restricted to fourth roots.

Run local_envelope.cpp to (re)generate the list of all exceptional support
planes, then run this file. The supplied TSV obviates all angle optimization.
"""
from collections import Counter, defaultdict
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
R = 16
Q = 1105
SCALE = 10000
DEN = Q**4


def span(labels):
    out = [0]
    for x in labels:
        out += [v ^ x for v in out]
    return out


def coordinates(labels):
    orig = span(labels)
    current = []
    values = [0]
    def add(v):
        if v not in values:
            current.append(v)
            values.extend([w ^ v for w in values])
    for v in orig:
        if v & 15 == 0:
            add(v)
    u = len(current)
    for v in orig:
        if v < 16:
            add(v)
    c = len(current)-u
    for v in labels:
        add(v)
    assert set(values)==set(orig)
    return u,c,values


def circle():
    pts=[]
    for x in range(-Q,Q+1):
        y=isqrt(Q*Q-x*x)
        if x*x+y*y==Q*Q:
            pts.append((x,y))
            if y:
                pts.append((x,-y))
    return pts


def ceiling_sqrt_ratio(m2,d):
    q=isqrt(m2)//d
    return q + int((q*d)**2<m2)


def exact_score(phase, rotations):
    rows=[]
    for y in range(R):
        coeff={0:1}
        for d in range(4):
            p=y>>(4-d)
            new=(p<<(4-d))+(1<<(3-d))
            c,s=rotations[(1<<d)-1+p]
            a,b=(s,c) if y>>(3-d)&1 else (c,-s)
            coeff={i:z*a for i,z in coeff.items()}
            coeff[new]=b*Q**d
        z0=z1=0
        for i,f in coeff.items():
            e=phase.get((y<<4)+i)
            if e==0:z0+=f
            elif e==1:z1+=f
            elif e==2:z0-=f
            elif e==3:z1-=f
        if z0 or z1:
            rows.append((z0,z1))
    # Take the Minkowski sum of the row quadrilaterals. All vertices and
    # the largest norm are exact integers before the final square root.
    hull=[(0,0)]
    for a,b in rows:
        rot=((a,b),(-b,a),(-a,-b),(b,-a))
        points=sorted({(x+u,y+v) for x,y in hull for u,v in rot})
        def half(order):
            out=[]
            for p in order:
                while len(out)>=2:
                    ax,ay=out[-2]
                    bx,by=out[-1]
                    if (bx-ax)*(p[1]-ay)-(by-ay)*(p[0]-ax)>0: break
                    out.pop()
                out.append(p)
            return out
        hull=half(points)[:-1]+half(reversed(points))[:-1]
    square=max(x*x+y*y for x,y in hull)
    return isqrt(square*SCALE**2)//DEN


def verify():
    records=(ROOT/'local_envelope.txt').read_text().splitlines()
    planes={tuple(map(int,r.split()[3:])) for r in records if r.startswith('EX ')}
    assert len(planes)==29
    counts=[int(r.split()[3]) for r in records if r.startswith('dim ')]
    # Gaussian binomial coefficients [8 choose d]_2, independent arithmetic.
    gaussian=[1]
    for d in range(8):
        gaussian.append(gaussian[-1]*((1<<(8-d))-1)//((1<<(d+1))-1))
    assert counts==gaussian and sum(counts)==417199
    basis_data={}
    for basis in planes:
        u,v,values=coordinates(basis)
        reps={min(j^w for w in values) for j in range(256)}
        basis_data[basis]=(u,v,values,reps)
    expected={(b,mu,c) for b,(u,v,vals,reps) in basis_data.items()
              for mu in range(1<<(v+u*v)) for c in reps}

    pts=circle()
    totals=defaultdict(int)
    ranks={}
    seen=set()
    for line in (ROOT/'local_envelope_witness.tsv').read_text().splitlines()[1:]:
        ba,mus,cs,ls,ids=line.split()
        b=tuple(bytes.fromhex(ba))
        mu,c,l=map(int,(mus,cs,ls))
        key=(b,mu,c)
        assert key in expected and key not in seen
        seen.add(key)
        u,v,values,_=basis_data[b]
        phase={}
        for w,delta in enumerate(values):
            U=w&((1<<u)-1)
            V=(w>>u)&((1<<v)-1)
            cross=sum((U>>k&1)*((V&(mu>>(v*(k+1)))).bit_count()&1) for k in range(u))%2
            phase[c^delta]=2*cross+((V&mu).bit_count()%2)
        rot=[pts[j] for j in bytes.fromhex(ids)]
        assert len(rot)==15 and all(a*a+b*b==Q*Q for a,b in rot)
        actual=exact_score(phase,rot)
        assert 0<=actual<=l+R
        l=actual
        rv=[(mu>>(v*(k+1)))&((1<<v)-1) for k in range(u)]
        # A full binary cross-character table has exactly |rowspan| distinct rows.
        schmidt=(1<<(len(b)-u-v))*len(set(span(rv)))
        ranks[b,mu]=schmidt
        correction=ceiling_sqrt_ratio(schmidt*len(values)*SCALE**2,64)
        totals[b,mu]+=max(0,l-correction)**2
    assert seen==expected
    by_rank = {h:min(total for key,total in totals.items() if ranks[key]==h)
               for h in set(ranks.values())}
    assert by_rank == {1:4078720258,2:3515617905,4:3930227262}
    for h,v in sorted(by_rank.items()):
        print("EXCEPTION_GRID",h,v)
    floor=min(totals.values())
    assert floor==3515617905 and floor>32*SCALE**2
    print("Four-phase totals above 32:",sum(x>32*SCALE**2 for x in totals.values()),"of",len(totals))
    print(f'Verified {len(seen)} rational frames for {len(totals)} phase forms '
          f'on {len(planes)} exceptional binary support directions.')
    print(f'Minimum integer normalized lower bound: {floor}/{SCALE**2} > 32.')
    print(f'First-pass coverage counts by dimension: {gaussian}.')
    print('No floating-point operation or optimizer is used in checking the witnesses.')


if __name__=='__main__':
    verify()
