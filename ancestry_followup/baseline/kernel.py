"""Numerical tests and Python bindings for the one-dimensional JC69 fits."""
import ctypes as ct
from pathlib import Path
import numpy as np

D = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
I = np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS")
fit = ct.CDLL(str(Path(__file__).resolve().with_name('jc69.so'))).fit_pairs
fit.argtypes = [D,D,ct.c_int,ct.c_int,ct.c_int,ct.c_double,D,I,I]
fit.restype = None


def estimate(contrasts, weights):
    c = np.ascontiguousarray(np.clip(contrasts, -1., 3.),dtype=np.float64)
    w = np.ascontiguousarray(weights,dtype=np.float64)
    m = c.shape[1]
    assert m==w.shape[1]
    out=np.empty((len(w),len(c)))
    it=np.empty_like(out,dtype=np.int32)
    flags=np.empty_like(it)
    fit(c,w,len(c),len(w),m,1/m,out,it,flags)
    if np.any(flags==4) or not np.all((out>=1/m)&(out<=1.)):
        raise ArithmeticError("solver did not converge")
    return out,it,flags


def test():
    from scipy.optimize import brentq
    rng = np.random.default_rng(1032)
    m=1000
    trials=32
    w=rng.exponential(size=(trials,m))
    w/=w.sum(axis=1,keepdims=True)
    hard=np.where(rng.random((11,m))<np.linspace(.1,.999,11)[:,None],3.,-1.)
    lam,_,f=estimate(hard,w)
    assert np.max(np.abs(lam-np.clip(w@hard.T/3,1./m,1))) < 2.e-13
    t=np.array([np.zeros(m),np.ones(m),np.full(m,-1.),np.r_[np.ones(m-1),-1.]])
    ell,_,flag=estimate(t,w)
    assert np.all(flag[:,:3]==[3,2,1]) and (ell[:,3]<1.).all()
    values=[]
    for p in [.03,.25,.75,3.]:
        l=rng.dirichlet(np.ones(4)*p,size=(15,m))
        r=rng.dirichlet(np.ones(4)*p,size=(15,m))
        paste=rng.random((15,m)) < np.linspace(.02,.95,15)[:,None]
        r[paste]=l[paste]
        values.extend(4.*np.einsum('ijb,ijb->ij',l,r)-1)
    values=np.clip(np.array(values),-1.,3.)
    z,it,flags=estimate(values,w)
    worst=0.
    for i,row in enumerate(values):
        for j,weight in enumerate(w):
            def score(x):
                return np.sum(weight*row/(1.+x*row))
            if score(1/m)<=0:
                best=1/m
            elif not (row==-1.).any() and score(1.)>=0:
                best=1.
            else:
                best=brentq(score,1/m,np.nextafter(1.,0.),xtol=1.e-15)
            worst=max(worst,abs(z[j,i]-best))
    assert worst<1.e-12
    print('hard checks',lam.size,'boundary checks',ell.size,'soft checks',it.size,
          'maximum difference from brent',worst,'maximum iterations',it.max(),
          'more than eight steps',int((it>8).sum()))


if __name__=='__main__':
    test()
