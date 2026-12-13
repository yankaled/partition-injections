"""Round trips for inputs in the images of both injections. Run python3 inverse.py."""
from collections import Counter
from functools import lru_cache
from math import isqrt
from check import first, second, partitions, tri


def decode_odd(parts):
    # Equal pairs account for the odd parts of nu. Unpaired residues
    # determine both dimensions of the rectangle and its two extensions.
    m = Counter(parts)
    odd = [a for a in m for _ in range(m[a]//2)]
    clean = sorted(a for a in m if m[a] % 2)
    r = [(a-1)//4 for a in clean if a % 4 == 1]
    s = [(a-3)//4 for a in clean if a % 4 == 3]
    u, v = len(r), len(s)
    c = u-v
    l = 2*c-1 if c > 0 else -2*c
    top = [v+a-i for i, a in enumerate(r)]
    cols = [a-i for i, a in enumerate(s)]
    bottom = [sum(a >= i for a in cols) for i in range(1, max(cols, default=0)+1)]
    nu = sorted(odd+[2*a for a in top+bottom if a], reverse=True)
    assert tri(l) + 2*sum(nu) == sum(parts)
    return l, nu


def remove_ones(nu, count):
    assert 0 <= count <= nu.count(1)
    return nu[:len(nu)-count]


def recover_first(target):
    if any(a%2 == 0 for a in target):
        k = 2
        if len(target) == 1:
            mu = [(target[0]-4)//2] if target[0] > 4 else []
        else:
            odds = list(target[:-1])
            if 5 in odds:
                odds.remove(5)
                increment = len(odds)-3
            else:
                increment = len(odds)+2
            odds[0] -= increment
            mu = [(a+1)//2 for a in odds]
    else:
        l, nu = decode_odd(target)
        if l == 3:
            k, mu = 2, nu+[1]
        elif l == 4 and 1 not in nu:
            k, mu = 2, sorted(nu+[3], reverse=True)
        else:
            k = l+(0,0,1,-1)[l%4]
            mu = remove_ones(nu, (k*k-tri(l))//2)
    mu.extend([0]*max(0,k-len(mu)))
    return tuple(2*a+max(0,2*k-2*i-1) for i,a in enumerate(mu))


@lru_cache(None)
def rank(j, l):
    # Count earlier pairs by the discriminants of triangular numbers.
    b = j*j + tri(l)
    before = 0
    for a in range(isqrt(b)+1):
        last = b-a*a-int(a>=j)
        if last < 0:
            continue
        top = (isqrt(8*last+1)-1)//2
        residues = (1,2) if (b-a*a)%2 else (0,3)
        before += sum((top-r)//4+1 for r in residues)
    return 2*before+b%2


def recover_second(target):
    j = sum(a%2 == 0 for a in target)
    residual = tuple(a-max(0,2*j-2*i-1) for i,a in enumerate(target))
    l, nu = decode_odd(residual)
    k = rank(j,l)
    mu = remove_ones(nu, (k-j*j-tri(l))//2)
    mu += [0]*max(0,k-len(mu))
    return tuple(2*a+int(i<k) for i,a in enumerate(mu))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so all checks are active.')
    totals = []
    for f, g, square in [(first, recover_first, True), (second, recover_second, False)]:
        count = 0
        # Generate sources using the staircase coordinates in the proof.
        for k in range(61):
            fixed = k*k if square else k
            for weight in range((60-fixed)//2+1):
                for mu in partitions(weight, weight):
                    padded = mu+(0,)*max(0,k-len(mu))
                    source = tuple(2*x+(2*(k-i)-1 if square else 1) if i<k else 2*x
                                   for i,x in enumerate(padded))
                    assert g(f(source)) == source
                    count += 1
        totals.append(count)
        print(f.__name__, count, 'round trips through size 60 passed', flush=True)
    assert totals == [85421, 247329]
    for k in (1022,1023,1024,1025,4096,4097,10000,10001):
        for head in ((), (5,5,3)):
            source = head+(1,)*(k-len(head))
            assert recover_second(second(source)) == source
    print('16 additional round trips near and beyond the finite cutoff passed.')
