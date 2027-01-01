"""Finite synthetic diagnostics. Python 3 + NumPy, no arithmetic zeros used."""
import numpy as np
from itertools import combinations

def run():
    t = np.array([0.8,1.6,2.5,3.25,4.2,5.75,6.15,7.1,8.8,9.25,10.7,11.4,12.8,13.7,14.65,16.])
    m = np.array([1,3,2,4,1,2,1,5,2,1,4,1,3,2,1,2])
    # Even real scalar Fourier features: paired time-shifts of a fixed box.
    # The negative ordinate duplicates the positive sample; half-energy cancels the two.
    X = np.sinc(0.12*t[:,None]/np.pi)*np.cos(t[:,None]*np.array([0.,0.21,0.54,0.96,1.47,1.92]))
    W = np.sqrt(m[:,None])*X
    U,_ = np.linalg.qr(W, mode='reduced')
    P = U@U.T
    ratios = (U*U).sum(1)
    assert np.linalg.matrix_rank(W)==6 and np.max(ratios)<1
    for i in range(len(t)):
        y = np.eye(len(t))[i]
        dist2 = np.linalg.norm(y-P@y)**2
        assert abs(dist2-(1-ratios[i]))<1e-12
    dists = []
    for i,j in combinations(range(len(t)),2):
        V=U[[i,j]]
        e=np.linalg.eigvalsh(V@V.T)[-1]
        mask=np.ones(len(t), dtype=bool); mask[[i,j]]=False
        v=np.linalg.eigvalsh(U[mask].T@U[mask])[0]
        assert abs(v-(1-e))<1e-12
        dists.append(v)
    e_unweighted=np.diag(np.linalg.qr(X, mode='reduced')[0]@np.linalg.qr(X, mode='reduced')[0].T)
    assert np.max(np.abs(e_unweighted-ratios))>0.1
    print('Synthetic weighted spectrum: 16 pairs; profile basis rank 6.')
    print(f'Sharp one-pair concentration in finite basis: {max(ratios):.6f}.')
    print(f'Minimum surviving fraction after two pairs erased (120 masks): {min(dists):.6f}.')
    print(f'Largest change if multiplicities are discarded: {np.max(abs(e_unweighted-ratios)):.6f}.')
    print('PASS. Synthetic diagnostics only; no numerical arithmetic-sampling constant is certified.')

if __name__=='__main__': run()
