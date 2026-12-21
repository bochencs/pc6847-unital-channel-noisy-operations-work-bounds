"""Exact finite diagram checks for Sections B.2 and B.6.
Each position has a row port and a column port. Partial words join
like ports across bath factors and across prescribed matchings.
No array sizes or floating point are needed.
"""
from itertools import permutations
from functools import lru_cache
from collections import Counter

totals=Counter()

@lru_cache(None)
def length(pi):
    seen=set()
    cycles=0
    for i in range(len(pi)):
        if i in seen:
            continue
        cycles+=1
        while i not in seen:
            seen.add(i)
            i=pi[i]
    return len(pi)-cycles

def dist(pi,sigma):
    return length(tuple(pi.index(a) for a in sigma))

@lru_cache(None)
def edges(pi):
    e=[None]*(2*len(pi))
    for i,a in enumerate(pi):
        e[2*i+1]=2*a
        e[2*a]=2*i+1
    return tuple(e)

@lru_cache(None)
def add_dummy_edge(pair,slot):
    y=list(pair)
    y[slot:slot]=[-1,-1]
    y=[i+2 if i>=slot else i for i in y]
    y[slot:slot+2]=[slot+1,slot]
    return tuple(i//2 for i in y[1::2])

def mixed_mask(order,edges):
    seen=set()
    mixed={}
    for x in order:
        mixed[x]=(edges[0][x] in seen) != (edges[1][x] in seen)
        seen.add(x)
    return mixed

def canonical_segment(order,edge):
    # Distinct exposed endpoint roles use integer keys 2*p+0 and 2*p+1.
    m=len(order)
    n=len(edge[0])
    members=set(order)
    loops=pairs=0
    bath_pairs={}
    for kind,matching in enumerate(edge):
        # Each port has two incident edges. The matching edge is internal
        # or leads to an open leg. The other edge is internal or a bath end.
        adj={x:[] for x in order}
        for i,x in enumerate(order):
            if matching[x] in members:
                adj[x].append(matching[x])
            else:
                adj[x].append(n+2+matching[x])
            if x%2==kind:
                adj[x].append(order[i+1] if i+1<m else n+1)
            else:
                adj[x].append(order[i-1] if i else n)
        seen=set()
        for x in order:
            if x in seen:
                continue
            stack=[x]
            ends=[]
            while stack:
                a=stack.pop()
                if a>=n:
                    ends.append(a)
                elif a not in seen:
                    seen.add(a)
                    stack.extend(adj[a])
            if not ends:
                loops+=1
                continue
            assert len(ends)==2
            u,v=sorted(ends)
            if u>=n+2:
                pairs+=1
            bath_pairs[kind,u]=v
            bath_pairs[kind,v]=u
    endpoints=[(k,u,v) for (k,u),v in bath_pairs.items() if u<n+2]
    assert len(endpoints)==2
    assert endpoints[0][1]!=endpoints[1][1]
    attach=all(v>=n+2 for k,u,v in endpoints)
    assert attach or all(v<n+2 for k,u,v in endpoints)
    cost=sum(mixed_mask(order,edge).values())
    assert 2*loops+pairs+int(attach)<=m+cost
    totals['open segments']+=1
    return bath_pairs

for p in range(1,6):
    cycle=tuple(range(1,p))+(0,)
    longer=tuple(range(1,p+1))+(0,)
    for pi in permutations(range(p)):
        row=edges(pi)
        for sigma in permutations(range(p)):
            col=edges(sigma)
            d=dist(pi,sigma)
            slack=length(pi)+d+dist(sigma,cycle)-(p-1)
            for slot in range(2*p+1):
                r=add_dummy_edge(row,slot)
                c=add_dummy_edge(col,slot)
                assert dist(r,c)==d
                assert length(r)==length(pi)+slot%2
                assert length(r)+d+dist(c,longer)-p==slack
                totals['dummy insertions']+=1
            for i in range(2*p):
                order=[(i+j)%(2*p) for j in range(2*p)]
                edge=(row,col)
                # Verify the split mixed indices on the residual and on the
                # adjoint of the independent remainder, including open ports.
                f=mixed_mask(order,edge)
                remainder=order[2:]
                b=mixed_mask(list(reversed(remainder)),edge)
                assert b=={x:f[x] for x in remainder}
                totals['split reversals']+=1
                if p<=4:
                    for m in range(1,2*p+1):
                        canonical_segment(order[:m],edge)
                j=order[1]
                k=i%2
                if edge[k][i]!=j:
                    pairing=canonical_segment(remainder,edge)
                    assert pairing[k,2*p+2+i]==2*p+2+j
                    assert f[i]+f[j]==int(edge[1-k][i]==j)
                    totals['exposed residual cancellations']+=1
print(dict(totals))
