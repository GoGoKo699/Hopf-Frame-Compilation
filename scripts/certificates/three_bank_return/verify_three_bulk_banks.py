#!/usr/bin/env python3
"""Check native two-bank Clifford correlations and the thin comparison."""
import itertools
import numpy as np

from verify_all_bank_novelty import rank_f2


OMEGA = np.exp(1j*np.pi/4)
COSINE = np.cos(np.pi/8)
GAMMA = COSINE + np.sin(np.pi/8)


def pairing(a: int, b: int, q: int) -> int:
    mask = (1 << q) - 1
    return ((a & ((b >> q) & mask)) ^ (b & ((a >> q) & mask))).bit_count() & 1


def uniform_chart(q: int, rng: np.random.Generator) -> np.ndarray:
    complement = list(range(1 << (2 * q)))
    xs, zs = [], []
    for _ in range(q):
        x = int(rng.choice(complement[1:]))
        z = int(rng.choice([w for w in complement if pairing(x, w, q)]))
        complement = [w for w in complement if not (pairing(x, w, q) or pairing(z, w, q))]
        xs.append(x)
        zs.append(z)
    image = np.zeros(1 << (2 * q), dtype=np.int64)
    for index, column in enumerate(xs + zs):
        image[(1 << index) : (2 << index)] = image[: (1 << index)] ^ column
    return image



def pauli_matrices(q):
    single = (
        np.eye(2, dtype=complex),
        np.array([[0, 1], [1, 0]]),
        np.diag([1, -1]),
        np.array([[0, -1j], [1j, 0]]),
    )
    matrices=[]
    for label in range(4**q):
        value=np.ones((1, 1), dtype=complex)
        for i in reversed(range(q)):
            index=((label >> i) & 1)+2*((label >> (q+i)) & 1)
            value=np.kron(value,single[index])
        matrices.append(value)
    return matrices


def dagger(matrix):
    return matrix.conj().T


def trace(matrix):
    return np.trace(matrix)/matrix.shape[0]


def axis_table(labels,q):
    return (np.array(labels, dtype=int)[:,None] >> np.arange(2*q)) & 1


def band(q,r,rng):
    symp=uniform_chart(q,rng)
    return [(int(symp[1<<(q+i)]),int(rng.choice([-1,1]))) for i in range(r)]


def emit(axes,paulis):
    matrix=paulis[0]
    for a,sign in axes:
        value=((1+OMEGA**sign)*paulis[0]+(1-OMEGA**sign)*paulis[a])/2
        matrix=value@matrix
    return matrix


def expand(axes,paulis):
    choices=[]
    for label,sign in axes:
        choices.append([((1+OMEGA**sign)/2,0),((1-OMEGA**sign)/2,label)])
    for branch in itertools.product(*choices):
        matrix=paulis[0]
        coefficient=1
        for weight,label in branch:
            matrix=paulis[label]@matrix
            coefficient*=weight
        yield coefficient,matrix


def image_labels(first,probe,axes,q):
    answer=[]
    for axis,_ in axes:
        updated=axis
        for a,_ in first:
            if pairing(a,probe,q) and pairing(a,axis,q):
                updated^=a
        answer.append(updated)
    return answer


def main():
    rng=np.random.default_rng(17112026)
    trace_checks=expansion_checks=gram_checks=0
    for q in range(2,6):
        paulis=pauli_matrices(q)
        for tile in range(72):
            axis_lists=[band(q,int(rng.integers(1,q+1)),rng) for _ in range(3)]
            r1,r2,r3=(emit(a,paulis) for a in axis_lists)
            a,b,c=axis_lists
            q2=[x for x,_ in b]
            ar=int(rng.integers(4**q))
            p=paulis[ar]
            k1=r1@p@dagger(r1)
            q2_image=image_labels(a,ar,b,q)
            for before,after in zip(q2,q2_image,strict=True):
                assert abs(abs(trace(k1@paulis[before]@dagger(k1)@paulis[after]))-1)<2e-12
            delta=rank_f2(axis_table(q2+q2_image,q))-len(b)
            b_cross=np.array([[pairing(x,y,q) for y,_ in b] for x,_ in a],dtype=np.uint8)
            activates=np.array([pairing(x,ar,q) for x,_ in a])[:,None]
            gram=(b_cross.T @ (activates*b_cross))%2
            assert rank_f2(gram)<=delta
            gram_checks+=1
            k3=r3@paulis[int(rng.integers(4**q))]@dagger(r3)
            kc=r3@paulis[int(rng.integers(4**q))]@dagger(r3)
            for comparator in (k3,kc@k3):
                value=trace(dagger(comparator)@r2@k1@dagger(r2))
                assert abs(value)<=COSINE**(2*delta)+2e-12
                trace_checks+=1
            if q>3 or tile>=16:
                continue
            thins=[band(q,1,rng) for _ in range(3)]
            a1,a2,a3=(emit(x,paulis) for x in thins)
            z_clean=paulis[1<<(2*q-1)]
            unitary=a3@r3@a2@r2@a1@r1
            scalar=trace((paulis[0]+z_clean)@p@unitary@p@dagger(unitary))
            expanded=0j
            for z in (paulis[0],z_clean):
                pz=z@p
                for branch in itertools.product(*(tuple(expand(t,paulis)) for t in thins),repeat=2):
                    (w1,b1),(w2,b2),(w3,b3),(v1,d1),(v2,d2),(v3,d3)=branch
                    weight=w1*w2*w3*np.conj(v1*v2*v3)
                    right=dagger(r3)@dagger(d3)@pz@b3@r3
                    term=right@b2@r2@b1@k1@dagger(d1)@dagger(r2)@dagger(d2)
                    expanded+=weight*trace(term)
            assert abs(expanded-scalar)<2e-12
            assert abs(expanded)<=2*GAMMA**(2*len(thins))*COSINE**(2*delta)+2e-12
            expansion_checks+=1
    print(f"PASS {trace_checks} Clifford-trace bounds, {gram_checks} quotient ranks,"
          f" {expansion_checks} complete thin-branch sums")


if __name__=="__main__":
    main()
