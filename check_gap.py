"""Exact structural checks for GAP and numerical identities for DECISION.

    python3 check_gap.py

NumPy is required. No decision problem is evaluated by the script.
"""
from fractions import Fraction as Q
from itertools import combinations
import numpy as np

rng = np.random.default_rng(230596)
a,b=Q(3,5),Q(4,5)
assert a*a+b*b == 1
assert 2*a*b == Q(24,25)
assert (1+a+b)**2/(2*a*b) == 6
assert 3 < 2**2 and 6 < 3**2 and 2**2*6 < 5**2
assert (1+8*2)*6*12 == 1224

def fallback(n, constraints):
    j_color=[0]*n
    j_edges=set()
    for u,v in constraints:
        w=len(j_color)
        p,q=w+1,w+2
        j_color.extend([1,2,3])
        j_edges.update([(u,w),(v,p),(v,q),(w,p),(w,q),(p,q)])
    h_color=[(x+c)%4 for x in j_color for c in range(3)]+[4]
    anchor=len(h_color)-1
    h_edges=[(i,anchor) for i in range(anchor)]
    h_edges.extend((3*v+c,3*v+d) for v in range(len(j_color))
                   for c,d in combinations(range(3),2))
    h_edges.extend((3*u+c,3*v+c) for u,v in j_edges for c in range(3))
    assert len(h_edges)==len(set(tuple(sorted(x)) for x in h_edges))
    assert len(h_edges)==6*n+36*len(constraints)
    assert all(h_color[i]!=h_color[j] for i,j in h_edges)
    return len(h_edges)

cases=edges=0
for n in range(1,6):
    source=list(combinations(range(n),2))
    for mask in range(1<<len(source)):
        subset=[edge for j,edge in enumerate(source) if mask>>j&1]
        edges+=fallback(n,subset)
        cases+=1
edges+=fallback(2,[(1,1),(1,1),(0,1),(1,0)])
print("Exact graph fallback cases and checked edges",cases+1,edges)

def mat(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)

def iso(d,r):
    return np.linalg.qr(mat(d,r))[0]

def hs(x,dim):
    return np.linalg.norm(x)/np.sqrt(dim)

def positive_sqrt(x):
    vals,u=np.linalg.eigh((x+x.conj().T)/2)
    return (u*np.sqrt(np.maximum(vals,0)))@u.conj().T

def polar(x):
    u,_,v=np.linalg.svd(x,full_matrices=False)
    return u@v

def loss(p,q):
    return sum(hs(x@y,x.shape[0])**2 for x,y in zip(p,q))

def measurement(d):
    u=iso(d,d)
    return [u[:,c::3]@u[:,c::3].conj().T for c in range(3)]

def lift(p,c):
    return np.vstack([np.zeros_like(p[0])]+[p[(c+x)%3] for x in range(3)])

def recovered(us,anchor,d):
    x=np.hstack(us)
    y=anchor.conj().T@x
    u=anchor@polar(y)
    return [u[:,d*c:d*(c+1)] for c in range(3)]

for d in range(1,10):
    for scale in (0,1e-7,1e-4,1e-2,.2):
        p,q,r=[measurement(d) for _ in range(3)]
        i=np.eye(d)
        lhs=sum(hs(x+y+z-i,d)**2 for x,y,z in zip(p,q,r))
        rhs=2*(loss(p,q)+loss(q,r)+loss(p,r))
        np.testing.assert_allclose(lhs,rhs,atol=1e-12)
        for c in range(3):
            np.testing.assert_allclose(
                hs(lift(p,c).conj().T@lift(q,c),d)**2,loss(p,q),atol=1e-12)
        y=[polar(lift(p,c)+scale*mat(4*d,d)) for c in range(3)]
        anchor=np.eye(4*d)[:,:d]
        defect=max(hs(u.conj().T@v,d) for u,v in combinations(y+[anchor],2))
        u=recovered(y,np.eye(4*d)[:,d:],d)
        assert hs(np.hstack(u)-np.hstack(y),d)<=8*defect+1e-12
        assert hs(np.hstack(u).conj().T@np.hstack(u)-np.eye(3*d),d)<1e-12
print("Measurement, trace and polar checks",45)

# Unfold the isometry on a purification with a nondiagonal complex reference state.
count=0
for n,m,k,d in [(2,3,2,3),(3,2,1,2),(2,2,4,2),(3,4,2,4),(4,1,2,1)]:
    e=n*k*d//m
    assert m*e==n*k*d
    for _ in range(15):
        W=iso(m*e*d,n).reshape(m,e,d,n)
        T=W.transpose(0,1,3,2).reshape(m*e,n*d)
        vec=mat(n,n)
        vec/=np.linalg.norm(vec)
        rho=vec@vec.conj().T
        ref=vec.T@vec.conj()
        psi=np.einsum("meja,ar->mejr",W,vec).reshape(m*e,d*n)
        target=np.kron(np.eye(d)/d,ref)
        f1=np.linalg.svd(psi@positive_sqrt(target.T),compute_uv=False).sum()
        A=T@np.kron(rho,np.eye(d))
        f2=np.linalg.svd(A,compute_uv=False).sum()/np.sqrt(d)
        np.testing.assert_allclose(f1,f2,atol=1e-10)
        S=polar(A)
        actual=np.einsum("meaj,ar->mejr",S.reshape(m,e,n,d),vec).reshape(m*e,d*n)/np.sqrt(d)
        np.testing.assert_allclose(np.vdot(actual,psi),f2,atol=1e-10)
        vals=rng.uniform(.001,.999,n*d)
        u=iso(n*d,n*d)
        s0=S@(u*vals)@u.conj().T
        plus_minus=[S@(u*(vals+z*np.sqrt(1-vals**2)))@u.conj().T for z in (1j,-1j)]
        for s in plus_minus:
            np.testing.assert_allclose(s.conj().T@s,np.eye(n*d),atol=1e-11)
        np.testing.assert_allclose(sum(plus_minus)/2,s0,atol=1e-11)
        count+=1
print("Purification, unfolding and free-bit decomposition checks",count)
