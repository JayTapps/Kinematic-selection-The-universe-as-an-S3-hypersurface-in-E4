"""test_786 (o68c; §111.9). J for a leaf glued from flat tetrahedra. At each vertex the link is a spherical cone metric; it is realised as a convex polyhedron in S^3 (Alexandrov), and the vertex's
share of J is the volume of the polar dual. Schlaefli: dJ = -(1/2) sum over (vertex, triangle) beta * d(alpha), alpha the triangle's angle at the vertex, beta the bend across it there."""
import numpy as np, itertools
from scipy.spatial import ConvexHull
class PL:
    def __init__(S,P):                                # P: points of a simplicial 4-polytope containing the origin
        h=ConvexHull(P); S.n=len(P); S.T=[tuple(sorted(s)) for s in h.simplices]; S.P=P
        S.E=sorted({e for t in S.T for e in itertools.combinations(t,2)}); S.ie={e:i for i,e in enumerate(S.E)}
        S.F=sorted({f for t in S.T for f in itertools.combinations(t,3)}); S.l0=np.array([np.linalg.norm(P[a]-P[b]) for a,b in S.E]); S.link=[]
        for v in range(S.n):
            nb=sorted({w for t in S.T if v in t for w in t if w!=v}); ix={w:i for i,w in enumerate(nb)}; tri=[tuple(w for w in f if w!=v) for f in S.F if v in f]; ed=[(ix[a],ix[b]) for a,b in tri]; tet=[tuple(ix[w] for w in t if w!=v) for t in S.T if v in t]
            opp=[]; 
            for a,b in ed: opp.append([next(w for w in t if w not in(a,b)) for t in tet if a in t and b in t])
            Y=np.array([(P[w]-P[v])/np.linalg.norm(P[w]-P[v]) for w in nb]); S.link.append(dict(nb=nb,tri=tri,ed=np.array(ed),opp=np.array(opp),Y0=Y))
        S.g2=len(S.E)-(4*S.n-10)
    def angles(S,l):
        L=lambda a,b:l[S.ie[(min(a,b),max(a,b))]]; out=[]
        for v,k in enumerate(S.link):
            c=np.array([(L(v,a)**2+L(v,b)**2-L(a,b)**2)/(2*L(v,a)*L(v,b)) for a,b in k['tri']]); 
            if (abs(c)>=1).any(): return None
            out.append(np.arccos(c))
        return out
    def solve(S,l,Ys):                                 # returns new Ys, betas or None
        al=S.angles(l); 
        if al is None: return None
        NY,B=[],[]
        for v,k in enumerate(S.link):
            Y=Ys[v].copy(); a,b=k['ed'].T; n=len(Y); c=np.cos(al[v])
            for it in range(30):
                r=np.r_[(Y[a]*Y[b]).sum(1)-c,((Y*Y).sum(1)-1)/2]; 
                if abs(r).max()<1e-13: break
                J=np.zeros((len(a)+n,4*n)); m=np.arange(len(a))
                for q in range(4): J[m,4*a+q]+=Y[b,q]; J[m,4*b+q]+=Y[a,q]; J[len(a)+np.arange(n),4*np.arange(n)+q]=Y[:,q]
                d=np.linalg.lstsq(J,-r,rcond=1e-11)[0].reshape(n,4); s=min(1,.3/max(abs(d).max(),1e-12)); Y=Y+s*d
            else: return None
            be=[]; cen=Y.mean(0)
            for (i,j),(o1,o2) in zip(k['ed'],k['opp']):      # outward normals of the two faces at the edge
                nn=[]
                for o in (o1,o2): w=np.linalg.svd(np.array([Y[i],Y[j],Y[o]]))[2][3]; nn.append(w if w@cen<0 else -w)
                ang=np.arctan2(np.linalg.norm(nn[0]-nn[1]),np.linalg.norm(nn[0]+nn[1]))*2; conv=nn[0]@Y[o2]<0
                be.append(ang if conv else -ang)
            NY.append(Y); B.append(np.array(be))
        return al,NY,B
    def J(S,l,steps=12,l0=None,Ys=None,J0=2*np.pi**2):              # integrate Schlaefli along the straight path from the polytope's own lengths
        l0=S.l0 if l0 is None else l0; Ys=[k['Y0'] for k in S.link] if Ys is None else Ys; x,w=np.polynomial.legendre.leggauss(4); tot=J0; mis=0
        for i in range(steps):
            for xx,ww in zip(x,w):
                t=(i+(xx+1)/2)/steps; r=S.solve(l0+t*(l-l0),Ys)
                if r is None: return None
                al,Ys,B=r; 
                if min(b.min() for b in B)<0: return None
                h=1e-5; p=S.angles(l0+(t+h)*(l-l0)); q=S.angles(l0+(t-h)*(l-l0)); 
                if p is None or q is None: return None
                tot-=ww/2/steps*.5*sum((b*(u-v)).sum() for b,u,v in zip(B,p,q))/(2*h)
        r=S.solve(l,Ys); 
        if r is None or min(b.min() for b in r[2])<0: return None
        bt={}
        for k,b in zip(range(S.n),r[2]):
            for f,x_ in zip(S.link[k]['tri'],b): bt.setdefault(tuple(sorted((k,)+f)),[]).append(x_)
        return tot,max(max(v)-min(v) for v in bt.values()),r
def spread(n,rng,it=300):
    X=rng.normal(size=(n,4)); X/=np.linalg.norm(X,axis=1)[:,None]
    for k in range(it): D=X[:,None]-X[None]; r=np.linalg.norm(D,axis=2)+np.eye(n)*9; X=X+.02*(D/r[:,:,None]**4).sum(1).clip(-3,3); X/=np.linalg.norm(X,axis=1)[:,None]
    return X+.08*rng.normal(size=X.shape)*(rng.random()<.7)

OKS=[]
def check(name,ok,info=""): OKS.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}. {info}",flush=True)
rng=np.random.default_rng(5); two=2*np.pi**2
def dualvol(Y,N,rng): 
    c=0
    for _ in range(N//10**6): c+=((rng.normal(size=(10**6,4))@Y.T)<=0).all(1).sum()
    return c/N*two
P=np.vstack([np.eye(4),-np.eye(4)]); S=PL(P); l=S.l0*(1+.2*np.random.default_rng(3).uniform(-1,1,24)); o=S.J(l,steps=8)
while o is None or o[0]/two>.995: l=S.l0*(1+.2*rng.uniform(-1,1,24)); o=S.J(l,steps=8)
c=sum(dualvol(y,12*10**6,rng) for y in o[2][1])/two; print(f"one badly mismatched leaf: J/2pi^2 = {o[0]/two:.5f} by Schlaefli, {c:.5f} by counting 12 million directions per corner",flush=True)
check('P1 Schlaefli against counting',abs(o[0]/two-c)<1e-3,'the bend formula and a direct count of directions agree')
tot=0; allv=[]
for n in (8,9,10,12,14):
    v=[]; tr=0; k=0
    while len(v)<(60 if n<12 else 25) and k<60:
        k+=1; X=P*(1+0*rng.random()) if n==8 and k%2 else spread(n,rng)
        if len(ConvexHull(X).vertices)<n or (ConvexHull(X).equations[:,-1]>-.05).any(): continue
        Q=PL(X)
        if Q.g2<=0: continue
        for a in (.02,.05,.1,.18):
            tr+=1; o=Q.J(Q.l0*(1+a*rng.uniform(-1,1,len(Q.E))),steps=3)
            if o: v.append((o[0]/two-1,o[1],Q.g2))
    if v: v=np.array(v); allv.append(v); print(f"{n} corners: {len(v)} mismatched leaves; 1 - J/2pi^2 from {-v[:,0].max():.1e} to {-v[:,0].min():.1e}; bends disagree by up to {v[:,1].max():.2f} rad; excess edges {int(v[:,2].min())} to {int(v[:,2].max())}",flush=True)
A=np.vstack(allv); print("all",len(A),"below 2 pi^2:",(A[:,0]<0).all(), "closest",-A[:,0].max())
check('P2 mismatched leaves stay below',(A[:,0]<0).all(),f'{len(A)} leaves with 8 to 14 corners; closest approach 1 - J/2pi^2 = {-A[:,0].max():.1e}, largest gap {-A[:,0].min():.1e}')
# climb: push J up from a mismatched leaf by its own gradient
def J_at(Q,l,Ys): r=Q.solve(l,Ys); return None if r is None or min(b.min() for b in r[2])<0 else r
Q=PL(P); best=[]
for s in range(4):
    l=None
    while l is None:
        t=Q.l0*(1+.15*rng.uniform(-1,1,24)); o=Q.J(t,steps=4); l=t if o else None
    J0=o[0]; Ys=o[2][1]; cur=l; J=J0; st=.05
    for it in range(400):
        al,Ys_,B=J_at(Q,cur,Ys); g=np.zeros(24)
        for e in range(24): d=np.zeros(24); d[e]=1e-6; p=Q.angles(cur+d); q=Q.angles(cur-d); g[e]=-.5*sum((b*(u-w)).sum() for b,u,w in zip(B,p,q))/2e-6
        nx=cur+st*g; r=Q.J(nx,steps=1,l0=cur,Ys=Ys_,J0=J)
        if r is None: st/=2; continue
        cur,J,Ys=nx,r[0],r[2][1]
    best.append((J0/two-1,J/two-1,r[1] if r else None))
print("climbing by the gradient:",[(f"{a:.1e}",f"{b:.1e}",f"bends {c:.1e}") for a,b,c in best])
check('P3 climbing stops at the top',all(abs(b)<2e-6 for a,b,c in best) and all(c<1e-3 for a,b,c in best),'four gradient climbs end at 2 pi^2, with the bends agreeing at every corner, that is, with the leaf fitting')

print(f"{sum(OKS)}/{len(OKS)} checks pass"); raise SystemExit(0 if all(OKS) else 1)
