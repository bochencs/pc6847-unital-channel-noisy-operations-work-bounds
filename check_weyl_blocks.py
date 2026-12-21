"""Finite numerical sanity checks for section 8 in the local manuscript.

The independent script check_weyl_audit.py uses exact arithmetic on all supports.
These additional tests implement finite unitaries directly and require NumPy.
"""
import numpy as np

rng = np.random.default_rng(3426847)
zeta = np.exp(2j*np.pi/3)
X = np.roll(np.eye(3),1,axis=0)
Z = np.diag(zeta**np.arange(3))
W = np.array([np.linalg.matrix_power(X,i)@np.linalg.matrix_power(Z,j)
              for i in range(3) for j in range(3)])

def law(U):
    b = len(U)//3
    assert np.linalg.norm(U.conj().T@U-np.eye(3*b)) < 1e-9
    M = U.reshape(3,b,3,b)
    C = np.einsum("sij,iajc->sac",W.conj(),M)/3
    return np.einsum("sij,tij->st",C,C.conj())/b

def direct_diagonal(u):
    diag = np.diag(u)
    out = np.zeros((9,9),complex)
    for t in range(3):
        z = np.linalg.matrix_power(X,t)
        out += np.kron(z@diag@z.T,np.diag(np.eye(3)[t]))
    return out

def verify_line(r):
    z = r @ (zeta**np.arange(3))
    roots = np.roots([1,-3*z,3*z.conjugate(),-1])
    u = np.array([1,roots[0],roots[0]*roots[1]])
    desired = np.r_[r,np.zeros(6)]
    assert np.linalg.norm(law(direct_diagonal(u))-np.diag(desired)) < 1e-10

def verify_parallelogram(s,sign):
    U = np.zeros((3,2,3,2),complex)
    t = 1-s
    for j in range(3):
        U[j,:,j,0] = [np.sqrt(s), zeta**(sign*j)*np.sqrt(t)]
        U[(j+1)%3,:,j,1] = [np.sqrt(t),-zeta**(sign*(j+1))*np.sqrt(s)]
    desired = np.zeros(9)
    desired[[0,sign%3,3,3+sign%3]] = np.array([s,t,t,s])/2
    assert np.linalg.norm(law(U.reshape(6,6))-np.diag(desired)) < 1e-10

def check_lines(p,b):
    x,y,z = p.reshape(3,3).sum(axis=1)
    assert abs(x-round(b*x)/b) <= 13*z+1e-11
    assert abs(y-round(b*y)/b) <= 13*z+1e-11

def verify_band(b,angle):
    # Start at an exact two-band unitary. Insert small controlled rotations
    # on the output, including the low-leakage regime.
    d = 3*b
    r = rng.integers(0,b+1)
    P = np.diag(np.arange(b)<r).astype(float)
    U = np.kron(np.eye(3),P)+np.kron(X,np.eye(b)-P)
    B = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    V = np.linalg.qr(B)[0]
    R = (V*np.exp(1j*angle*rng.normal(size=d)))@V.conj().T
    check_lines(np.diag(law(R@U)).real,b)

for t in np.linspace(-.5,.5,21):
    for j in range(3):
        verify_line(np.roll((np.array([1+t,1-t,1]))/3,j))
    for sign in [1,-1]:
        verify_parallelogram(t+.5,sign)
for b in range(1,14):
    for a in np.geomspace(1e-7,1,10):
        verify_band(b,a)
print("63 line blocks, 42 parallelogram blocks and 130 band perturbations passed")
