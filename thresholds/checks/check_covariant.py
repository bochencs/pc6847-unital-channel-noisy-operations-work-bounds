"""Finite checks for Appendix A.4 through A.6. No asymptotic statement is tested here."""
from itertools import product
from math import factorial
import numpy as np


def pairings(points):
    if not points:
        yield ()
        return
    for i, x in enumerate(points[1:], 1):
        for rest in pairings(points[1:i] + points[i+1:]):
            yield ((points[0], x),) + rest


def check_chords():
    # Twice the Weyl exponent in independent formal brackets [a_j, a_k].
    # The coefficient matrix automatically includes all reversed orientations
    # by flipping signs on the corresponding rows and columns.
    total = 0
    for p in range(1, 7):
        planar = 0
        for pairs in pairings(tuple(range(2*p))):
            word = [None] * (2*p)
            for j, (start, end) in enumerate(pairs):
                word[start] = (j, 1)
                word[end] = (j, -1)
            coeff = [[0] * p for _ in range(p)]
            for i, (j, sign) in enumerate(word):
                for k, other in word[i+1:]:
                    coeff[j][k] += sign * other
            crossing = False
            for j, (x, y) in enumerate(pairs):
                for k in range(j+1, p):
                    a, b = pairs[k]
                    assert x < a
                    expected = x < a < y < b
                    assert coeff[j][k] - coeff[k][j] == 2 * expected
                    crossing |= expected
            planar += not crossing
            total += 1
        assert planar == factorial(2*p) // (factorial(p) * factorial(p+1))
    print("formal Weyl chord expansions", total)


def sample_blocks(prime, rng):
    d = prime
    r = d*d
    labels = list(product(range(d), repeat=2))
    t = np.arange(d)
    z = np.exp(2j*np.pi/d)
    half = (d+1)//2
    w = np.zeros((r, d, d), dtype=complex)
    for a, (u, v) in enumerate(labels):
        w[a, (t+u)%d, t] = z**((v*(t+u*half))%d)
    chars = np.array([[z**((v*x-u*y)%d) for x, y in labels] for u, v in labels])
    phases = z**rng.integers(d, size=r)
    s = np.einsum('xa,a,auv->xuv', chars, phases, w) / np.sqrt(r)
    np.testing.assert_allclose(s.reshape(r,r) @ s.conj().reshape(r,r).T, d*np.eye(r), atol=1e-11)
    for g, (u, v) in enumerate(labels):
        shift = [((x+u)%d)*d+((y+v)%d) for x, y in labels]
        np.testing.assert_allclose(w[g] @ s @ w[g].conj().T, s[shift], atol=1e-11)
    # Use common Kraus indices on three different blocks including coherences.
    perm = rng.permutation(r)
    root = z**rng.integers(d, size=r)
    blocks = [s[rng.permutation(r)]*(z**rng.integers(d, size=r))[:,None,None] for _ in range(3)]
    kraus = np.zeros((r, 3*d, 3*d), dtype=complex)
    for i, block in enumerate(blocks):
        kraus[:, i*d:(i+1)*d, i*d:(i+1)*d] = block / d
    cross = rng.normal(size=(3*d,3*d))+1j*rng.normal(size=(3*d,3*d))
    adj = kraus.conj().transpose(0,2,1)
    for mat in (kraus @ adj, adj @ kraus):
        np.testing.assert_allclose(mat.sum(0), np.eye(3*d), atol=1e-11)
    changed = kraus[perm] * root[:,None,None]
    ref = (kraus @ cross @ adj).sum(0)
    assert np.linalg.norm(ref[:d,d:2*d]) > 1e-5
    np.testing.assert_allclose((changed @ cross @ changed.conj().transpose(0,2,1)).sum(0),
                               ref, atol=1e-11)
    return blocks[0]


def check_cut(block, rng):
    for k, b in [(1,7), (2,5), (4,4)]:
        shape = (len(block), k*b, b)
        bath = rng.normal(size=shape)+1j*rng.normal(size=shape)
        bath[:,0] *= 3
        bath[:,:,0] *= 2
        bath *= np.sqrt(b)/np.linalg.norm(bath)
        def coeff(stack):
            adj = stack.conj().transpose(0,2,1)
            return (adj @ stack).sum(0), (stack @ adj).sum(0)
        left, right = coeff(bath)
        x = sum(np.kron(s, bmat) for s, bmat in zip(block,bath))
        assert abs(np.linalg.norm(x)**2 / x.shape[1] - 1) < 2e-12
        for limit in [1, 1.5, 2.5, b+1]:
            cuts = []
            for mat in (left,right):
                value, unitary = np.linalg.eigh(mat)
                low = unitary[:, value<=limit]
                cuts.append(low @ low.conj().T)
            clipped = cuts[1] @ bath @ cuts[0]
            a, c = coeff(clipped)
            assert max(np.linalg.eigvalsh(a)[-1], np.linalg.eigvalsh(c)[-1]) <= limit + 1e-11
            assert np.trace(a).real <= b+1e-11
            y = sum(np.kron(s, bmat) for s, bmat in zip(block,clipped))
            assert np.linalg.norm(x-y,ord='nuc') / x.shape[1] <= 2/np.sqrt(limit)+1e-11


def check_patterns(rng):
    # Aggregate by the exact equality partition of the word before taking norms.
    # Compare with independent (allowing collisions) matrix sums by expansion.
    n, b, k = 4, 3, 2
    shape = n, k*b, b
    raw = rng.normal(size=shape)+1j*rng.normal(size=shape)
    adj = raw.conj().transpose(0,2,1)
    raw /= np.sqrt(max(np.linalg.norm((adj @ raw).sum(0), ord=2),
                       np.linalg.norm((raw @ adj).sum(0), ord=2)))
    product2 = raw.conj().transpose(0,2,1)[:,None] @ raw[None,:]
    count = 0
    for p in range(1,5):
        sums = {}
        for seq in product(range(n), repeat=2*p):
            index = {}
            label = tuple(index.setdefault(u,len(index)) for u in seq)
            if any(label.count(c)==1 for c in range(len(index))):
                continue
            term = np.eye(b)
            for i in range(0, 2*p, 2):
                term = term @ product2[seq[i],seq[i+1]]
            sums[label] = sums.get(label,0)+term
        for pattern, exact in sums.items():
            m = 1+max(pattern)
            assert np.linalg.norm(exact,2) <= factorial(m)+1e-10
            nonexclusive = np.zeros_like(exact)
            for seq in product(range(n), repeat=m):
                term = np.eye(b)
                for i in range(0, 2*p, 2):
                    term = term @ product2[seq[pattern[i]],seq[pattern[i+1]]]
                nonexclusive += term
            assert np.linalg.norm(nonexclusive,2) <= 1+1e-10
            count += 1
    print("bath equality patterns", count)


def check_fidelity(rng):
    def state(n,rank):
        a = rng.normal(size=(n,rank))+1j*rng.normal(size=(n,rank))
        return (a @ a.conj().T)/np.linalg.norm(a)**2
    def power(mat,exponent=0.5):
        vals, basis = np.linalg.eigh(mat)
        assert vals.min() > -1e-10
        good = vals>1e-11
        return (basis[:,good] * vals[good]**exponent) @ basis[:,good].conj().T
    def fidelity(a,b):
        return np.linalg.norm(power(a) @ power(b), ord="nuc")
    cases = 0
    for n in (2,3,4):
        for rank in range(1,n+1):
            for brank in (1,2,3):
                a = (state(n,n)+np.eye(n)/n)/2
                b = state(3,brank)
                target = np.kron(a,b)
                root = power(target)
                for correlated in (False, True):
                    joint = state(3*n,rank) if correlated else np.kron(state(n,rank), b)
                    d = np.trace(joint.reshape(n,3,n,3),axis1=1,axis2=3)
                    low = power(a,-0.5)
                    m = low @ power(power(a) @ d @ power(a)) @ low
                    np.testing.assert_allclose(m @ a @ m, d, atol=1e-10)
                    h = np.kron(m,np.eye(3))
                    y0 = power(joint)
                    l, _, rh = np.linalg.svd(root @ y0)
                    y = y0 @ rh.conj().T @ l.conj().T
                    defect = np.linalg.norm(power(h) @ root - power(h,-0.5) @ y)**2
                    loss = fidelity(a,d)-fidelity(target,joint)
                    assert abs(defect-2*loss) < 1e-9
                    if correlated:
                        assert loss > 1e-6
                    else:
                        assert abs(loss)<1e-10
                        np.testing.assert_allclose(y,h @ root,atol=1e-9)
                    cases += 1
    print("root-fidelity equalities and strict losses", cases)


if __name__ == "__main__":
    rng = np.random.default_rng(6847)
    check_chords()
    for d in [3,5,7]:
        check_cut(sample_blocks(d,rng),rng)
        print("Weyl covariance and both spectral cuts, d =",d)
    check_patterns(rng)
    check_fidelity(rng)

