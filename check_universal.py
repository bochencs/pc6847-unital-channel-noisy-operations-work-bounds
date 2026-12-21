"""Reproduce algebraic checks for UNIVERSAL and EXACT-UNIVERSAL.

Only the Python 3 standard library is needed. These are finite checks.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from itertools import permutations
from collections import Counter
from functools import lru_cache


def cycles(p):
    seen=set()
    c=0
    for i in range(len(p)):
        if i in seen:
            continue
        c+=1
        while i not in seen:
            seen.add(i)
            i=p[i]
    return c


def erase(p):
    # Dagger in position i is paired to plain p[i].
    word=[(p[j//2],True) if j%2==0 else (j//2,False) for j in range(2*len(p))]
    count=0
    while word:
        for j in range(len(word)-1):
            if word[j][0]==word[j+1][0]:
                assert word[j][1]!=word[j+1][1]
                count += int(word[j+1][1])
                del word[j:j+2]
                break
        else:
            return None
    return count


@lru_cache(None)
def moment(p,h):
    if p==0:
        return Q(1)
    return sum(Q(comb(p,j)*comb(p,j+1),p)*h**j for j in range(p))


@lru_cache(None)
def pairings(n):
    if n==0:
        return ((),)
    result=[]
    for j in range(1,n,2):
        for left in pairings(j-1):
            for right in pairings(n-j-1):
                result.append(((0,j),)+tuple((a+1,b+1) for a,b in left)
                              +tuple((a+j+1,b+j+1) for a,b in right))
    return tuple(result)


def root_bounds(q, digits=20):
    scale=10**digits
    lo=isqrt(q.numerator*scale*scale//q.denominator)
    return Q(lo,scale),Q(lo+1,scale)


def pi_bounds():
    def at(x):
        s=sum(Q((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(25))
        return s-Q(1,51*x**51),s
    a,b=at(5)
    c,d=at(239)
    return 16*a-4*d,16*b-4*c


def curve(k):
    # Integral of sqrt(x) under MP(1/k) equals the semicircle average
    # of 1/sqrt(1+h+sqrt(h) t), t in [-2,2].
    if k==1:
        a,b=pi_bounds()
        return Q(8,3)/b,Q(8,3)/a
    h=Q(1,k)
    w=h/(1+h)**2
    ratio=4*w
    s=Q(0)
    for j in range(512):
        term=Q(comb(4*j,2*j)*comb(2*j,j),16**j*(j+1))*w**j
        s+=term
        tail=term*ratio/(1-ratio)
        if tail < Q(1,10**25):
            break
    assert tail<Q(1,10**25)
    lo,hi=root_bounds(1+h)
    return s/hi,(s+tail)/lo


def main():
    assert all(sum(Q(w,30)*x**j for x,w in [(0,9),(1,15),(2,5),(5,1)])
               ==factorial(j) for j in range(5))
    print("Exact discrete radial moments through order four")
    for p in range(1,8):
        table=Counter()
        other=Counter()
        for pi in permutations(range(p)):
            a=cycles(pi)
            b=cycles(tuple((j+1)%p for j in pi))
            rank=erase(pi)
            assert (rank is not None)==(a+b==p+1)
            if rank is not None:
                assert rank==p-a
                table[rank]+=1
            else:
                assert a+b<=p-1
                other[a+b]+=1
        assert [table[j] for j in range(p)]==[comb(p,j)*comb(p,j+1)//p for j in range(p)]
        print("Wick order",p,"leading counts",list(table[j] for j in range(p)),
              "other cycle sums",dict(other))

    # Linked cubic terms in (3), without using the unrestricted subtraction
    # on the left side of the test. Positions are dagger, plain, ...
    for p in range(9):
        n=2*p+4
        linked=Counter()
        for pairing in pairings(n):
            assert all((b-a)%2==1 for a,b in pairing)
            if any(a>=n-3 for a,b in pairing):
                continue
            ends=[b for a,b in pairing if b>=n-3]
            assert ends==[n-1,n-2,n-3]
            linked[sum(a%2 for a,b in pairing)]+=1
        for h in (Q(1),Q(1,2),Q(1,4),Q(1,9),Q(3,2)):
            x=sum(count*h**j for j,count in linked.items())
            assert x==moment(p+2,h)-(1+h)*moment(p+1,h)
    print("Linked cubic Wick identities through p=8 and five aspect ratios")

    # Equality checks for the possible length-six free words.
    labels=range(4)
    edges=list(permutations(labels,2))
    count=0
    for i,j in edges:
        for u,v in edges:
            for s,t in edges:
                stack=[]
                for a in (-i-1,j+1,-u-1,v+1,-s-1,t+1):
                    if stack and stack[-1]==-a:
                        stack.pop()
                    else:
                        stack.append(a)
                assert (not stack)==(j==u and v==s and i==t and len({i,j,v})==3)
                count+=1
    print("Free word checks",count)

    print("w       k          root fidelity       purified error      sqrt(k) times error")
    for w in range(13):
        k=2**w
        lo,hi=curve(k)
        assert hi-lo<Q(1,10**18) and 0<lo<hi<1
        err_lo=root_bounds(1-hi**2)[0]
        err_hi=root_bounds(1-lo**2)[1]
        assert err_hi-err_lo<Q(1,10**15)
        assert err_hi**2<Q(1,k+1)
        print(f"{w:2d} {k:7d} {float(lo):22.13f} {float(err_lo):20.13f}"
              f" {float(k*err_lo**2)**0.5:23.13f}")

if __name__=="__main__":
    main()
