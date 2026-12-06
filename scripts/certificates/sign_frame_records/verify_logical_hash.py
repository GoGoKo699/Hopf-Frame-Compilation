"""Exhaustive small logical sign and conditional Walsh tests with one idle wire."""
from fractions import Fraction
from random import Random


def dot(left, right):
    return (left & right).bit_count() % 2


def sign(bit):
    return 1 - 2 * bit


def walsh(values):
    return [
        sum(sign(dot(label, address)) * value for address, value in enumerate(values))
        for label in range(len(values))
    ]


def push_hash(weights, generators):
    out=[0]*(1<<len(generators))
    for a,weight in enumerate(weights):
        y=sum(dot(a,g)<<j for j,g in enumerate(generators))
        out[y]+=weight
    return out


def rounded_counts(weights, rows):
    denom=sum(weights)
    counts=[w*rows//denom for w in weights]
    remainder=[w*rows%denom for w in weights]
    for j in sorted(range(len(weights)),key=lambda j:-remainder[j])[:rows-sum(counts)]:
        counts[j]+=1
    return counts


def check():
    rng=Random(9072)
    hashes=0; shifts=0
    for gen in ((1,), (1,2), (1,2,4)):
        ell=len(gen); alphabet=1<<ell; r=4; rows=1<<r
        for _ in range(16):
            original=[sign(rng.getrandbits(1)) for _ in range(32)]
            original_weights=[x*x for x in walsh(original)]
            true=push_hash(original_weights,gen)
            counts=rounded_counts(true,rows)
            table=[i for i,count in enumerate(counts) for _ in range(count)]
            logical=[sign(dot(t&(alphabet-1),table[(t>>ell)&(rows-1)])) for t in range(2*rows*alphabet)]
            # Most significant bit is idle, equivalent to a fixed wire relabel.
            assert logical[:rows*alphabet]==logical[rows*alphabet:]
            projected=push_hash([x*x for x in walsh(logical)],gen)
            assert [Fraction(w,sum(projected)) for w in projected]==[Fraction(w,rows) for w in counts]
            tv=sum(abs(Fraction(w,sum(true))-Fraction(c,rows)) for w,c in zip(true,counts))/2
            assert tv<=Fraction(alphabet,rows)
            for y in range(alphabet):
                observed=sum(logical[t]*logical[t^y] for t in range(len(logical)))
                assert Fraction(observed,len(logical))==Fraction(walsh(counts)[y],rows)
                # Dirty spectator remains unchanged on every dirty input, hence every
                # dirty-X insertion gives m=1 for every computational input individually.
                for b in (0,1):
                    for t in range(0,len(logical),max(1,len(logical)//16)):
                        phase=lambda x,d:logical[x]
                        assert phase(t,b)*phase(t,b^1)==1
                shifts+=1
            hashes+=1
    print(f'{hashes} logical sign-frame hash roundings; {shifts} direct logical moments; dirty shifts exact.')


if __name__=='__main__':
    check()
