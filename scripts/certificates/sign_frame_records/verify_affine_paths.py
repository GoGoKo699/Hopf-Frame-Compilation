"""Finite replay. Requires Python 3 and NumPy. No network or input files."""
import itertools
import random
import numpy as np

rng = random.Random(0xAFF103)
root = np.exp(1j*np.pi/4)

def path(q, gates, x, u):
    j = 0
    phase = 0
    for op, a, b in gates:
        bit = (x >> a) & 1
        if op == 'H':
            new = (u >> j) & 1
            phase += 4*bit*new
            x ^= (new ^ bit) << a
            j += 1
        elif op == 'X':
            x ^= 1 << a
        elif op == 'C':
            x ^= bit << b
        elif op == 'Z':
            phase += 4*bit*((x >> b) & 1)
        else:
            phase += {'S': 2, 'T': 1, 't': -1}[op]*bit
    return x, phase % 8

def dense(q, gates):
    size = 1 << q
    U = np.eye(size, dtype=complex)
    for op, a, b in gates:
        G = np.zeros_like(U)
        for x in range(size):
            if op == 'H':
                for new in (0,1):
                    out = (x & ~(1<<a)) | (new<<a)
                    G[out,x] = (-1)**(((x>>a)&1)*new)/np.sqrt(2)
            else:
                out, p = path(q, [(op,a,b)], x, 0)
                G[out,x] = root**p
        U = G @ U
    return U

def random_monomial(q):
    order = list(range(1<<q))
    rng.shuffle(order)
    phase = [rng.randrange(8) for _ in order]
    mat = np.zeros((len(order),len(order)),dtype=complex)
    mat[order,np.arange(len(order))] = root**np.array(phase)
    return order,phase,mat

max_error = 0.
count = 0
max_s = 0
infeasible = 0
for test in range(144):
    q = 1 + test%4
    size = 1<<q
    gates = []
    h = 0
    for _ in range(15):
        op = rng.choice('HHXXSTt'+('CCZZ' if q>1 else ''))
        a = rng.randrange(q)
        b = (a + rng.randrange(1,q))%q if q>1 else 0
        if op=='H' and h>=5:
            op='T'
        h += op=='H'
        gates.append((op,a,b))
    U = dense(q,gates)
    base = path(q,gates,0,0)[0]
    M = [path(q,gates,0,v)[0]^base for v in range(1<<h)]
    sections = {m:v for v,m in enumerate(M)}
    kernels = [v for v,m in enumerate(M) if not m]
    max_s = max(max_s,len(kernels).bit_length()-1)
    P,alpha,Pmat = random_monomial(q)
    Q,beta,Qmat = random_monomial(q)
    Pinv = {out:i for i,out in enumerate(P)}
    hist = [0]*8
    for x,u in itertools.product(range(size),range(1<<h)):
        z,p = path(q,gates,x,u)
        middle = Pinv[z]
        in2 = Q[x]
        match = middle ^ path(q,gates,in2,0)[0]
        if match not in sections:
            infeasible += 1
            continue
        for w in kernels:
            z2,p2 = path(q,gates,in2,sections[match]^w)
            assert z2 == middle
            hist[(p2-p+alpha[middle]+beta[x])%8] += 1
    computed = sum(v*root**j for j,v in enumerate(hist))/(size*(1<<h))
    exact = np.trace(Pmat @ U @ Qmat @ U.conj().T)/size
    err = abs(computed-exact)
    assert err < 1e-11, (err,gates)
    max_error = max(max_error,err)
    count += 1
print(f'{count} random decorated central circuits passed, maximum s={max_s}, unmatched path inputs={infeasible}, maximum complex discrepancy={max_error:.3g}')

# Random address signs with fully arbitrary unitary on the unused clean sector.
# Bit layout from low to high is address, a, clean, one dirty bit.
tests_tomo = 0
error_tomo = 0.
for p in (1,2,3):
    zcount = 1 << p
    dim = 8*zcount
    rows = np.arange(dim)
    clean = ((rows >> (p+1)) & 1).astype(bool)
    a = (rows >> p) & 1
    xa = rows ^ (1<<p)
    X = np.eye(dim)[xa]
    for trial in range(6):
        f = np.array([rng.randrange(2) for _ in range(zcount)])
        V = np.diag(((-1.) ** (a*f[rows%zcount])).astype(complex))
        for _ in range(2):
            ids = np.flatnonzero(clean)
            perm = ids.copy()
            xrand = list(perm)
            rng.shuffle(xrand)
            phases = np.array([root ** rng.randrange(8) for _ in ids])
            V[ids] = phases[:,None]*V[xrand]
        delta = 0.006 if trial%2 else 0.
        # Small coherent leakage to the dirty complement.
        flip = rows ^ (1<<(p+1))
        V = np.cos(delta)*V + 1j*np.sin(delta)*V[flip]
        Ddiag = np.diag(X@V.conj().T@X@V)
        ft = []
        for t in range(2*zcount):
            mask = (t%zcount) | ((t//zcount)<<(p+1))
            zphase = np.array([(-1)**int(x&mask).bit_count() for x in rows])
            ft.append(np.mean(zphase*Ddiag))
        for x in range(zcount):
            rec = sum(((-1)**int(t&x).bit_count())*ft[t] for t in range(2*zcount))
            cond = np.mean(Ddiag[(rows%zcount==x)&~clean])
            assert abs(rec-cond)<1e-11
            assert abs(rec-(-1)**int(f[x])) < 2*delta + 1e-11
            error_tomo = max(error_tomo,abs(rec-cond))
            tests_tomo+=1
print(f'{tests_tomo} conditional clean-input address reconstructions passed, maximum discrepancy={error_tomo:.3g}')
