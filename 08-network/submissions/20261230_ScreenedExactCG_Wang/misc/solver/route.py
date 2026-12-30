import sys, math, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
SC=1000
def load_demand(fn,n):
    T=np.zeros((n,n),dtype=np.int64)
    for l in open(fn):
        if l.startswith('|'):
            p=l.split('|')
            try: r=int(p[1])
            except ValueError: continue
            if r<=n: T[r-1]=[int(x) for x in p[2].split(',')][:n]
    return T
def arcs_of(heads):
    return [(e//2, int(h)) for e,h in enumerate(heads)]
def build(T,arcs,integral):
    n=len(T); m=len(arcs)
    # var index: col(k,a)=k*m+a for arcs whose head != k ; last col = z
    cols={}; nv=0
    for k in range(n):
        for a,(u,v) in enumerate(arcs):
            if v!=k: cols[(k,a)]=nv; nv+=1
    zi=nv; nv+=1
    R=[];C=[];V=[];b=[]
    row=0
    for k in range(n):
        for i in range(n):
            if i==k: continue
            for a,(u,v) in enumerate(arcs):
                if v==i and (k,a) in cols: R.append(row);C.append(cols[(k,a)]);V.append(1.0)
                if u==i and (k,a) in cols: R.append(row);C.append(cols[(k,a)]);V.append(-1.0)
            b.append(float(T[k][i])*SC); row+=1
    A=sp.csr_matrix((V,(R,C)),shape=(row,nv))
    R=[];C=[];V=[]
    for a in range(m):
        for k in range(n):
            if (k,a) in cols: R.append(a);C.append(cols[(k,a)]);V.append(1.0)
        R.append(a);C.append(zi);V.append(-1.0)
    G=sp.csr_matrix((V,(R,C)),shape=(m,nv))
    c=np.zeros(nv); c[zi]=1.0
    return c,A,np.array(b),G,cols,zi,nv
def solve_lp(T,arcs):
    c,A,b,G,cols,zi,nv=build(T,arcs,False)
    r=linprog(c,A_ub=G,b_ub=np.zeros(G.shape[0]),A_eq=A,b_eq=b,method='highs')
    assert r.status==0, r.message
    return r.fun, r
def solve_int(T,arcs,zub=None,tl=120):
    c,A,b,G,cols,zi,nv=build(T,arcs,True)
    integ=np.ones(nv); integ[zi]=0
    lo=np.zeros(nv); hi=np.full(nv,np.inf)
    if zub is not None: hi[zi]=zub
    cons=[LinearConstraint(A,b,b),LinearConstraint(G,-np.inf,0.0)]
    r=milp(c=c,constraints=cons,integrality=integ,bounds=Bounds(lo,hi),
           options=dict(time_limit=tl,mip_rel_gap=0.0,presolve=True))
    if r.x is None: return None,None,r
    f={}
    for (k,a),j in cols.items():
        v=int(round(r.x[j]))
        if v: f[(k,arcs[a][0],arcs[a][1])]=v
    return int(round(r.x[zi])), f, r
def write_sol(path,n,arcs,f,z):
    aset=set(arcs)
    with open(path,'w') as o:
        o.write("# Solution for model obj\n# Objective value = %d\n"%z)
        o.write("z %d\n"%z)
        for i in range(n):
            for j in range(n):
                if i!=j: o.write("x#%d#%d %d\n"%(i+1,j+1,1 if (i,j) in aset else 0))
        for (k,i,j),v in sorted(f.items()):
            o.write("f#%d#%d#%d %d\n"%(k+1,i+1,j+1,v))
def check_local(n,T,arcs,f,z):
    """independent checker: degrees, conservation, arc support, objective"""
    msgs=[]
    od=[0]*n; idg=[0]*n
    for (u,v) in arcs:
        od[u]+=1; idg[v]+=1
        if u==v: msgs.append("loop arc")
    if len(set(arcs))!=len(arcs): msgs.append("parallel arcs")
    if any(x!=2 for x in od) or any(x!=2 for x in idg): msgs.append("degree != 2")
    aset=set(arcs)
    for (k,i,j),v in f.items():
        if (i,j) not in aset: msgs.append("flow on non-arc")
        if v<0: msgs.append("negative flow")
        if j==k: msgs.append("flow into own source counted")
    for k in range(n):
        for i in range(n):
            if i==k: continue
            fin=sum(v for (kk,ii,jj),v in f.items() if kk==k and jj==i)
            fout=sum(v for (kk,ii,jj),v in f.items() if kk==k and ii==i and jj!=k)
            if fin-fout!=int(T[k][i])*SC: msgs.append("conservation k=%d i=%d: %d vs %d"%(k,i,fin-fout,int(T[k][i])*SC))
    load={}
    for (k,i,j),v in f.items():
        if k!=j: load[(i,j)]=load.get((i,j),0)+v
    mx=max(load.values()) if load else 0
    if mx!=z: msgs.append("objective mismatch computed %d stated %d"%(mx,z))
    # connectivity of digraph
    seen={0}; st=[0]
    adj={}
    for (u,v) in arcs: adj.setdefault(u,[]).append(v)
    while st:
        u=st.pop()
        for v in adj.get(u,[]):
            if v not in seen: seen.add(v); st.append(v)
    if len(seen)!=n: msgs.append("not reachable from 0")
    return mx, msgs
if __name__=="__main__":
    n=int(sys.argv[1]); heads=[int(x) for x in sys.argv[2].split(',')]
    T=load_demand(sys.argv[3],n); arcs=arcs_of(heads)
    zlp,_=solve_lp(T,arcs)
    print("LP %.6f  scaled %.3f  ceil %d"%(zlp,zlp*SC,math.ceil(zlp*SC-1e-6)))
    zi,f,r=solve_int(T,arcs,zub=None,tl=float(sys.argv[5]) if len(sys.argv)>5 else 120)
    print("MILP z=%s status=%s"%(zi,r.status))
    if zi is not None:
        mx,msgs=check_local(n,T,arcs,f,zi)
        print("own check: max load %d, issues: %s"%(mx,msgs or "none"))
        write_sol(sys.argv[4],n,arcs,f,zi)
