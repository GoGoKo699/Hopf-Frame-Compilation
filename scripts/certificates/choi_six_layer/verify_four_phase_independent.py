"""Independent integer audit of all fourth-root witnesses.

Build the full 16-by-16 circuit product, obtain Schmidt ranks from Gaussian-
integer Gram matrices, and maximize each row-phase choice by an angular
support-function sweep. This program does not import the primary verifier.
"""
from collections import defaultdict
from functools import cmp_to_key
from math import gcd, isqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parent
DIM=16
RADIUS=1105
SCALE=10000
DEN=RADIUS**4
PHASES=((1,0),(0,1),(-1,0),(0,-1))

def linear(mask,basis):
    result=0
    for i,b in enumerate(basis):
        if mask>>i&1: result^=b
    return result

def plane_info(basis):
    original=[linear(m,basis) for m in range(1<<len(basis))]
    coords=[]
    available={0}
    def add(x):
        if x not in available:
            coords.append(x)
            available.update([v^x for v in available])
    for x in original:
        if x%16==0:add(x)
    nr=len(coords)
    for x in original:
        if x<16:add(x)
    nc=len(coords)-nr
    for x in basis:add(x)
    assert len(coords)==len(basis) and set(original)==available
    representatives={min(z^x for z in original) for x in range(256)}
    return nr,nc,coords,representatives

def support_rows(nr,nc,coords,typ,coset):
    rows=[{} for _ in range(DIM)]
    mask=(1<<nc)-1
    for address in range(1<<len(coords)):
        U=address% (1<<nr)
        V=(address>>nr)&mask
        imag=((typ&mask)&V).bit_count()%2
        bits=typ>>nc
        sign=0
        for i in range(nr):
            if U>>i&1:sign^=(V&bits&mask).bit_count()%2
            bits>>=nc
        y,i=divmod(linear(address,coords)^coset,DIM)
        rows[y][i]=2*sign+imag
    return rows

def schmidt_rank(rows):
    gram=[]
    for a in rows:
        line=[]
        for b in rows:
            re=im=0
            for i in a.keys() & b.keys():
                u,v=PHASES[(a[i]-b[i])%4]
                re+=u; im+=v
            line.append((re,im))
        gram.append(line)
    entries=sum(len(r) for r in rows)
    purity_num=sum(re*re+im*im for line in gram for re,im in line)
    h,remainder=divmod(entries**2,purity_num)
    assert not remainder and entries%h==0
    # Equal Schmidt numbers follow independently from the projector identity.
    eig=entries//h
    for j in range(DIM):
        for k in range(DIM):
            re=im=0
            for v in range(DIM):
                a,b=gram[j][v]; c,d=gram[v][k]
                re+=a*c-b*d; im+=a*d+b*c
            assert (re,im)==(eig*gram[j][k][0],eig*gram[j][k][1])
    return h

def integer_frame(rotations):
    mat=[[int(i==j) for j in range(DIM)] for i in range(DIM)]
    for level in range(4):
        new=[[RADIUS*x for x in row] for row in mat]
        for prefix in range(1<<level):
            a=prefix<<(4-level)
            b=a+(1<<(3-level))
            c,s=rotations[(1<<level)-1+prefix]
            new[a]=[c*u-s*v for u,v in zip(mat[a],mat[b])]
            new[b]=[s*u+c*v for u,v in zip(mat[a],mat[b])]
        mat=new
    return mat

def largest_sum_square(vectors):
    if not vectors:return 0
    # Fourth-root symmetry lets us scan all maximizing directions in [0,pi/2].
    rays={(1,0),(0,1)}
    options=[]
    for x,y in vectors:
        options.append(((x,y),(-y,x),(-x,-y),(y,-x)))
        a,b=x-y,x+y
        while a<0 or b<0:
            a,b=-b,a
        d=gcd(a,b)
        rays.add((a//d,b//d))
    def order(v,w):
        det=v[0]*w[1]-v[1]*w[0]
        return -1 if det>0 else int(det<0)
    ordered=sorted(rays,key=cmp_to_key(order))
    best=0
    for (a,b),(c,d) in zip(ordered,ordered[1:]):
        nx,ny=a+c,b+d
        sx=sy=0
        for pointset in options:
            x,y=max(pointset,key=lambda z:nx*z[0]+ny*z[1])
            sx+=x;sy+=y
        best=max(best,sx*sx+sy*sy)
    return best

def exact_score(rows,rotations):
    mat=integer_frame(rotations)
    vec=[]
    for y,items in enumerate(rows):
        re=im=0
        for i,e in items.items():
            u,v=PHASES[e]
            re+=u*mat[y][i]; im+=v*mat[y][i]
        if re or im:vec.append((re,im))
    return isqrt(largest_sum_square(vec)*SCALE*SCALE)//DEN

def main():
    bases={}
    for line in (ROOT/'local_envelope.txt').read_text().splitlines():
        if line.startswith('EX '):
            b=tuple(map(int,line.split()[3:]))
            bases[b]=plane_info(b)
    assert len(bases)==29
    expected={(b,f,c) for b,(nr,nc,_,cs) in bases.items()
              for f in range(1<<(nc+nr*nc)) for c in cs}
    circle=[]
    for a in range(-RADIUS,RADIUS+1):
        b=isqrt(RADIUS*RADIUS-a*a)
        if a*a+b*b==RADIUS*RADIUS:
            circle.append((a,b))
            if b:circle.append((a,-b))
    totals=defaultdict(int)
    ranks={}
    nrows=0
    for line in (ROOT/'local_envelope_witness.tsv').read_text().splitlines()[1:]:
        bs,fs,cs,_,indices=line.split()
        b=tuple(bytes.fromhex(bs)); f=int(fs);c=int(cs)
        expected.remove((b,f,c))
        nr,nc,coords,_=bases[b]
        if (b,f) not in ranks:
            ranks[b,f]=schmidt_rank(support_rows(nr,nc,coords,f,0))
        h=ranks[b,f]
        rots=[circle[z] for z in bytes.fromhex(indices)]
        assert len(rots)==15
        value=exact_score(support_rows(nr,nc,coords,f,c),rots)
        radicand=h*(1<<len(b))*SCALE**2
        corr=isqrt(radicand)//64
        if (64*corr)**2<radicand:corr+=1
        totals[b,f]+=max(value-corr,0)**2
        nrows+=1
    by_rank={h:min(t for key,t in totals.items() if ranks[key]==h) for h in set(ranks.values())}
    assert nrows==14848 and len(totals)==1112 and not expected
    assert by_rank=={1:4078720258,2:3515617905,4:3930227262}
    print('Independent full-matrix, Gram-projector and angular-sweep replay:',nrows,'witnesses;',len(totals),'chirps.')
    print('Exact corrected minima in 1/100000000 units by Schmidt rank:',by_rank)

if __name__=='__main__':main()
