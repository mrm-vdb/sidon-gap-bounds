"""Exact integer minimum-cycle tests on six bits. Standard library only."""
W=(40,26,8,-4,-6,-2)
B=((47,104),(51,124),(63,196),(75,280))
E=((-6,0),(4,2),(36,10),(41,12),(83,33),(88,36),(120,60),(130,68))
def pot(n,arcs):
    d=[0]*n
    for _ in range(n):
        old=d.copy()
        for u,v,w in arcs:
            d[v]=min(d[v],old[u]+w)
        if old==d:break
    assert all(w>=d[v]-d[u] for u,v,w in arcs)
    return max(d)-min(d)
def check():
    if not __debug__: raise RuntimeError("Enable assertions")
    def score(bits):
        return sum(w for j,w in enumerate(W) if bits>>j&1)
    def eslope(c,d):
        return pot(64,[(u,(2*u+b)%64,b*(score(u)-c)+d) for u in range(64) for b in (0,1)])
    def bslope(a,b):
        # State bit i means there is a point i units behind the current one.
        return pot(64,[(u,((u<<g)+1)%64,5*g*g-a*g+b-score(u<<(g-1)))
                     for u in range(1,64,2) for g in range(1,10)])
    assert all(a<=75 for a,b in B)  # all g>=10 dominated by g=9
    # For larger ordinary tangents and g <=6 minimum slack occurs at k=7.
    assert all(5*(g-7)*(g-8)>=score(u<<(g-1)) for g in range(1,7) for u in range(1,64,2))
    return [bslope(a,b) for a,b in B],[eslope(c,d) for c,d in E]
if __name__=="__main__":print("Certified potential ranges:",check())

