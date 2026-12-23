"""Verify the finite-range inequalities and Schur certificate by exact integers."""
from bisect import bisect_right
from itertools import accumulate,pairwise
from fractions import Fraction
from pathlib import Path
import runpy,sys
def verify(path):
    if not __debug__: raise RuntimeError('Assertions must be enabled.')
    mod=runpy.run_path(str(Path(__file__).with_name('local6.py')))
    mod['check']()
    B,E=mod['B'],mod['E']
    with open(path,encoding='ascii') as f:
        S,*cs=map(int,f.readline().split())
        n,m=map(int,f.readline().split())
        assert S>0 and len(cs)==len(E)-1 and min(n,m)>0
        assert all(y>x for x,y in pairwise([0]+cs[::-1]+[S]))
        T,K=zip(*(map(int,f.readline().split()) for _ in range(n)))
        X,U=zip(*(map(int,f.readline().split()) for _ in range(m)))
        assert f.read().strip()==''
    assert T[-1]==S and 2*X[-1]==S and min(K)>=4 and min(U)>0
    assert all(l<r for points in (T,X) for l,r in pairwise((0,)+points))
    assert all(i>=j for i,j in pairwise(K))
    def ab(k):
        return B[k-4] if k<=7 else (5*(2*k+1),5*k*(k+1))
    # multiply all coefficients by 10
    A=8*sum((r-l)*ab(k)[0] for (l,r),k in zip(pairwise((0,)+T),K))
    A-=2*sum(w*(e[1]-d[1]) for w,(d,e) in zip(cs,pairwise(E)))
    assert A>0 and E[0][1]==0 and 2*min(ab(k)[1] for k in K)>E[-1][0]
    b=[2*ab(k)[1] for k in K]+[0]
    D=[(t,v-w) for t,(v,w) in zip(T,pairwise(b)) if v>w]
    assert all(v>=w for v,w in pairwise(b))
    Y=(0,)+X+tuple(S-x for x in reversed((0,)+X[:-1]))
    V=U+U[::-1]
    P=list(accumulate((u*(y-x) for u,(x,y) in zip(V,pairwise(Y))),initial=0))
    def F(z):
        if z<=0:return 0
        if z>=S:return P[-1]
        j=bisect_right(Y,z)-1
        return P[j]+V[j]*(z-Y[j])
    assert len(V)==2*m and len(Y)==len(P)==2*m+1
    best=None
    for (l,r),u in zip(pairwise((0,)+X),U):
        assert r-l<=2*cs[-1]
        hi=sum(w*(F(t-l)+F(t-S+r)) for t,w in D if t>l)
        lo=E[0][0]*P[-1]+sum((e[0]-d[0])*(F(l+s)-F(r-s)) for s,(d,e) in zip(cs,pairwise(E)))
        value=A*u-hi+lo
        best=value if best is None else min(best,value)
    C=Fraction(best,10*P[-1])
    print(f'{n} kernel intervals, {m} test intervals per half. Exact minimum {C} ~ {float(C):.12f}.')
    assert C==Fraction(152910491032464648367873346597,4999999999999991210001021150)
    return C
if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('six40000.txt'))

