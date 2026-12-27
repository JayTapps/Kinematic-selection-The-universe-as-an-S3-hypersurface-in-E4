#!/usr/bin/env python3
"""test_738 (o43): where the hidden partner's energy sits, and what it is (row 163 draft, G3 and G4). Canon since 27 December 2026 (row 163, §109.4).
(Jay, 27 December: "okay have a look, other Claude had some stuff to say". Opus 5.5's three hints: the mean-field shift, the Coulomb tail, the limits.)

  1. The light states again, for every pole number n, by algebra alone. For any u put x_j+- = (H -+ i s_j)^-1 u. With G_n = gamma4 D_n, D_n = 1 + gamma5 eps_n(H):
        -u^+ (G_n - G_n^+) u / (z - z*) = 1/2 sum_j w_j sum_+- x^+ M_w x ,      u^+ (Re D_n - 1) u = 1/2 sum_j w_j sum_+- x^+ Re D_W x .
     The weights w_j are positive and M_w + mu Re D_W >= 0 (o41), so -(G_n - G_n^+)/(z - z*) >= mu (1 - Re D_n). Put D_n u = y: the right side is mu(|u - y/2|^2 - |y|^2/4).
  2. The field's share. Write a state as f times the vacuum's wave. The magnetic energy is the same number for both, so the share on a link y is
     -(g^2/2)(f'' + 2 (ln Omega)' f')/f there. It is zero unless f depends on that link. Averaged over that link alone, everything else held (a rare
     field near the partner included), it is exactly (g^2/2)<|d f|^2>/<|f|^2> >= 0, by parts on the group.
  3. Hiding costs. A state kept to fields of vacuum probability p has energy at least (w/2) ln(1/p) for a field of frequency w (Gross's inequality).
  4. The partner's energy at first order in the gauge coupling, on this lattice, with nothing fitted.
"""
import numpy as np, os, math, itertools
from scipy.sparse import coo_matrix, diags, bmat, identity
from scipy.sparse.linalg import eigsh
HERE=os.path.dirname(os.path.abspath(__file__)); G={"__file__":__file__}; exec(open(os.path.join(HERE,"test_737_light_states_in_every_gauge_field.py")).read().split('print("== 1.')[0],G); Slab,su,g,g5,sc=[G[k] for k in ("Slab","su","g","g5","sc")]; I4=np.eye(4)
ok=[]; rng=np.random.default_rng(43)
def check(n,c,i=""): ok.append(bool(c)); print(("PASS " if c else "FAIL ")+n+("  | "+i if i else ""),flush=True)
print("== 1. the light states, for every n")
def field(k,M0):
    while True:
        s=Slab(su(2,(2,8,12),(.05,.3)[k%2] if k%4<2 else rng.uniform(.3,1.2)),M0,rng.uniform(-.25,.25,3))
        if k%4<2 or s.heavy(.2)[0]: return s
th=lambda n:(2*np.arange(1,n+1)-1)*np.pi/4/n; e1=0.; fl=9.
for k in range(40):
    n=(1,2,3,8)[k//4%4]; M0=(.7,1.,1.5,1.9)[k//2%4]; s=field(k,M0); z=rng.uniform(.02,.375)+1j*rng.choice([.004,.05,.5,2.]); H=s.g5@s.D(z); N=s.N; u=rng.normal(size=N)+1j*rng.normal(size=N); w_=z.imag; mu=sc(w_/2)/(4*np.cos(w_/2)); M=-s.g4@(s.D(z)-s.D(np.conj(z)))/(2j*w_); R=(s.D(z)+s.D(z).conj().T)/2; eps=np.zeros((N,N),complex); a=b=0
    for t in th(n):
        for sg in (1,-1): X=np.linalg.inv(H-1j*sg*np.tan(t)*np.eye(N)); c=1/np.cos(t)**2/n/2; eps+=c*X; x=X@u; a+=c*(x.conj()@M@x); b+=c*(x.conj()@R@x)
    D=np.eye(N)+s.g5@eps; Gn=s.g4@D; l=-(u.conj()@(Gn-Gn.conj().T)@u)/(2j*w_); r=(u.conj()@((D+D.conj().T)/2-np.eye(N))@u); e1=max(e1,abs(l/a-1),abs(r/b-1)); v=rng.normal(size=N)+1j*rng.normal(size=N); v/=np.linalg.norm(v); J=v.conj()@np.linalg.solve(Gn,v); fl=min(fl,((J-J.conj())/(2j*w_)).real+mu/4)
check("E1 both identities, for n = 1, 2, 3 and 8, in 40 fields, half of them rare; and the floor under the weight",e1<1e-7 and fl>0,"%.0e; least margin %.3f"%(e1,fl))
def sent(s,Es,Nk,n):
    m=s.N//2; C=[0,0]
    for q in 2*np.pi*(np.arange(Nk)+.5)/Nk:
        for im,sg in ((0.,1),(Es,-1)): z=im-1j*q; e,V,Vi=s.eig(z); f=sum(e/np.cos(t)**2/(e*e+np.tan(t)**2) for t in th(n))/n; I=sg*np.exp(-z)*np.linalg.inv(s.g4@(np.eye(s.N)+s.g5@((V*f)@Vi)))/Nk; C[0]=C[0]+I[:m,:m]; C[1]=C[1]+I[m:,m:]
    return np.concatenate([np.linalg.eigvalsh((c+c.conj().T)/2) for c in C])
r=[sent(field(k,M0),.375,40,n) for k,(n,M0) in enumerate(itertools.product((1,2,4,8),(.8,1.5)))]
check("E2 so what crosses a step with energy up to the cap is positive at every n, and any limit of positive forms is positive",min(x[0]/x[-1] for x in r)>-1e-9,"least/largest %.0e"%min(x[0]/x[-1] for x in r))
print("== 2. where the field keeps its share")
nc,mm,g2,Jc,h,Mq,q,hop=4,6,1.,.9,.6,1.2,.8,.15; occ=np.array(list(itertools.product(range(-mm,mm+1),repeat=nc))); n=len(occ); base=(2*mm+1)**np.arange(nc)[::-1]
def shift(d): t=occ+d; k=(abs(t)<=mm).all(1); return coo_matrix((np.ones(k.sum()),((t[k]+mm)@base,np.where(k)[0])),shape=(n,n)).tocsr()
e=np.eye(nc,dtype=int); Hf=diags((g2/2*(occ**2).sum(1)).astype(float)).tocsr()
for y in range(nc): S=shift(e[y]); Hf=Hf-h/2*(S+S.T)
for y in range(nc-1): S=shift(e[y]-e[y+1]); Hf=Hf-Jc/2*(S+S.T)
E0,O=eigsh(Hf,k=1,which="SA"); O=O[:,0]; Vx=[Mq*identity(n)-q*(lambda S:(S+S.T)/2)(shift(2*e[x])) for x in range(nc)]
E,P=eigsh(bmat([[Hf+Vx[x]+2*hop*identity(n) if x==z else (-hop*identity(n) if abs(x-z)==1 else None) for z in range(nc)] for x in range(nc)]).tocsr(),k=1,which="SA"); E=E[0]-E0[0]; P=P[:,0].reshape(nc,n)
def parts(t,x=0):
    b=np.exp(1j*(occ@t)); om=b@O; ps=b@P[x]; L1=[(b*(1j*occ[:,y])) for y in range(nc)]; fl_=[(g2/2*((b*occ[:,y]**2)@P[x]/ps-(b*occ[:,y]**2)@O/om)).real for y in range(nc)]; gr=[((L1[y]@P[x])/ps-(L1[y]@O)/om).real for y in range(nc)]
    return (Mq+2*hop-q*np.cos(2*t[x])-hop*(b@P[x+1])/ps).real,np.array(fl_),np.array(gr),abs(ps)**2
gr=2*np.pi*np.arange(24)/24; dev=0.; neg=9.; rows=[]; tot=[]
for t0 in (0.,.8,1.57):
    for _ in range(3):
        t=np.r_[t0,rng.uniform(-1.2,1.2,nc-1)]; p,f,_,_=parts(t); tot.append(p+f.sum())
        for y in range(nc):
            A=np.zeros(3)
            for s_ in gr: t1=t.copy(); t1[y]=s_; p,f,d,W=parts(t1); A+=W*np.array([1,f[y],g2/2*d[y]**2])
            dev=max(dev,abs(A[1]-A[2])/A[0]); neg=min(neg,A[1]/A[0])
    acc=np.zeros(nc+2)
    for far in itertools.product(gr[::3],repeat=nc-1): p,f,_,W=parts(np.r_[t0,far]); acc+=W*np.r_[1,p,f]
    rows.append(acc[1:]/acc[0]); print("   field on the partner's cell held at %.2f: partner %+.3f, that cell %+.3f, the next three %+.4f %+.4f %+.4f"%(t0,*rows[-1]))
rows=np.array(rows)
check("S1 link by link the field's share is the exact electric term, never negative, with a compact field that travels and the partner's own cell held anywhere",dev<1e-7 and neg>-1e-9,"to %.0e, least %.0e"%(dev,neg))
check("S2 so with the near field held, common or rare, everything but a small positive tail sits with the partner and on its own cell",rows[:,2:].sum(1).max()<.01*max(E,1) and rows[:,2:].min()>-1e-6 and abs(rows.sum(1)-E).max()<.003,"E = %.3f, tail at most %.4f; the partner's share alone runs from %.2f to %.2f"%(E,rows[:,2:].sum(1).max(),rows[:,0].min(),rows[:,0].max()))
gC={"electron singlet":.6/2.566,"lepton doublet":.75/3.974+.6/2.566/4,"down singlet":4/3/4.344+.6/2.566/9,"up singlet":4/3/4.344+.6/2.566*4/9,"quark doublet":4/3/4.344+.75/3.974+.6/2.566/36,"strong force alone":4/3/4.344}; tail=lambda R:gC["quark doublet"]/(8*math.pi*R)
Gf=lambda R:(3*(math.sin(R)/R**2-math.cos(R)/R)/R)**2
def reach(E):
    lo,hi=.1,4.
    while hi-lo>1e-3: m=(lo+hi)/2; lo,hi=(m,hi) if 8/3*(E-tail(m))*Gf(m)>1 else (lo,m)
    return lo
check("S3 the tail is the partner's Coulomb field (Opus 5.5): beyond R steps 0.0200/R for the quark doublet. With it taken off, a positive share is over the cap wherever it lies within this many steps",abs(tail(1)-.02)<1e-4 and reach(1.15)>2.2 and reach(.54)>1.2,"%.1f steps at E = 1.15, %.1f at 0.54"%(reach(1.15),reach(.54)))
print("== 3. hiding costs")
r=[]
for m in (0.,1.,2.,3.,4.):   # an oscillator of frequency 1 kept to phi > m sigma: its energy above the vacuum's
    N=3000; x=m/math.sqrt(2)+np.arange(1,N+1)*12/N; dx=12/N; ev=eigsh(diags([1/dx**2+x*x/2,-.5/dx**2*np.ones(N-1),-.5/dx**2*np.ones(N-1)],[0,1,-1]).tocsc(),k=1,sigma=0)[0][0]-.5; r.append((ev,.5*math.log(2/math.erfc(m/math.sqrt(2)))))
check("H1 kept to rare fields a state's energy is over (w/2) ln(1/p), and grows without end as p falls",all(a>=b for a,b in r) and r[-1][0]>5," ".join("%.2f>=%.2f"%x for x in r))
print("== 4. the partner's energy at first order")
u=np.array([[2*(m==j) for j in range(4)] for m in range(4)]+[[(-1 if b>>j&1 else 1) for j in range(3)]+[1] for b in range(8)])/2.; w=np.r_[u,-u]; F=np.array([(sum(x[j]*g[j] for j in range(4))-I4)/6 for x in u]); B=np.array([(-sum(x[j]*g[j] for j in range(4))-I4)/6 for x in u]); tri=[]; seen=set()
for a in range(24):
    for b in range(24):
        k=[c for c in range(24) if np.allclose(w[a]+w[b]+w[c],0)]
        if k:
            Q=np.array(sorted(map(tuple,np.array([np.zeros(4),w[a],w[a]+w[b]])))); key=tuple((Q-Q[0]).ravel())
            if key not in seen: seen.add(key); tri.append((a,b,k[0]))
def setup(N):
    k3=2*np.pi*(np.arange(N)+.5)/N; k4=4*np.pi*(np.arange(2*N)+.5)/(2*N); K=np.array(np.meshgrid(k3,k3,k3,k4,indexing="ij")).reshape(4,-1).T
    def lk(a,x): v=np.zeros((len(K),12),complex); v[:,a%12]=np.exp(1j*K@x) if a<12 else -np.exp(1j*K@(x+w[a])); return v
    Q=np.zeros((len(K),12,12),complex)
    for a,b,c in tri: nn=lk(a,np.zeros(4))+lk(b,w[a])+lk(c,w[a]+w[b]); Q+=.5*nn.conj()[:,:,None]*nn[:,None,:]
    e_,V=np.linalg.eigh(Q); z=abs(e_[:,0]/e_[:,1]).max(); e_[:,0]=np.inf; return K,np.einsum('kia,ka,kja->kij',V,1/e_,V.conj()),z
Dw=lambda p,M0:(lambda c:(4-M0)*I4+np.einsum('ku,uab->kab',c,F)+np.einsum('ku,uab->kab',1/c,B))(np.exp(1j*p@u.T))
def Sigma(p,M0):
    qk=K+p; S=np.linalg.inv(Dw(qk,M0)); ep=np.exp(1j*u@p); eq=np.exp(1j*qk@u.T); Vi=np.einsum('u,uab->uab',ep,F)[None]-np.einsum('ku,uab->kuab',1/eq,B); Vo=np.einsum('ku,uab->kuab',eq,F)-np.einsum('u,uab->uab',1/ep,B)[None]; Y=np.einsum('kab,kvbc->kvac',S,np.einsum('kuv,kubc->kvbc',C,Vi)); return -.5*np.einsum('u,uab->ab',Cu,np.einsum('u,uab->uab',ep,F)+np.einsum('u,uab->uab',1/ep,B))+np.einsum('kvab,kvbc->ac',Vo,Y)/len(K)
K,C,zero=setup(6); Cu=np.einsum('kuu->u',C).real/len(K); s0=[np.trace(Sigma(np.zeros(4),M)).real/4 for M in (.7,1.5)]
check("F1 the 32 triangles give one massless gauge field and the same link spread on all 12 units, as the lattice's symmetry asks",len(tri)==32 and zero<1e-11 and np.ptp(Cu)<2e-3,"mean square link %.3f g^2"%Cu.mean())
def ab(z,M0,gc): p=np.array([0,0,0,1j*z]); X=Dw(p[None],M0)[0]+(gc*Sigma(p,M0) if gc else 0); return np.trace(X)/4,np.trace(X@g[3])/4
def energy(M0,gc,z,sg):
    f=lambda z:(lambda a,b:a+sg*b)(*ab(z,M0,gc))
    for _ in range(14):
        d=(f(z+1e-4)-f(z-1e-4))/2e-4; dz=-f(z)/d; dz/=max(1,abs(dz)/.3); z=z+dz
        if abs(dz)<1e-5: return z
    return None
def low(M0,gc,z): return min((x for x in (energy(M0,gc,z,1),energy(M0,gc,z,-1)) if x is not None and x.real>.02),key=lambda x:x.real)
d=np.load(os.path.join(HERE,"test_738_data_moving_fields.npz")); sl=lambda c,a,b:-np.log(c[b]/c[a])/(b-a); ms=lambda nm,M,a,b:sl(d[nm+"_C"][d[nm+"_M0"]==M].mean(0),a,b); res={}
for nm,key in (("strong force alone","su3"),("quark doublet","doublet")):
    for M0,z in ((.7,.7+0j),(1.5,1.2+1.5j),(1.9,1.2+2.j)):
        E_=low(M0,gC[nm],z); over=ms("free",M0,2,10)-low(M0,0,1.2+(1.7j if M0<1.7 else 2.1j)).real if M0>1 else 0; m_=ms(key,M0,6,10) if M0<1 else ms(key,M0,2,10)-over; res[nm,M0]=(E_.real,m_); print("   %-19s bare M0 %.1f: worked out %.2f, measured %.2f"%(nm,M0,E_.real,m_),flush=True)
check("F2 worked out at first order with nothing fitted, it agrees with the measurements in moving fields",all(abs(a/b-1)<.1 for a,b in res.values()),"worst %.0f%%"%(100*max(abs(a/b-1) for a,b in res.values())))
check("F3 for the quark doublet it is over the cap by 1.4 times at the foot and over three times in the middle; there the shift would have to be three times what it is to spoil it",res["quark doublet",.7][0]>1.4*.375 and res["quark doublet",1.5][0]>3*.375 and (1.5-.30869)/(gC["quark doublet"]*s0[1])>3,"shift %.3f, room %.2f"%(gC["quark doublet"]*s0[1],1.5-.30869))
seen_={"electron singlet":(.40,.45),"lepton doublet":(.37,.46),"down singlet":(.50,.55),"up singlet":(.54,.59),"quark doublet":(.58,.61)}; ed={}
for nm in seen_:
    f=lambda M:(lambda a,b:(a*a-b*b).real)(*ab(.375,M,gC[nm])); m0,m1=.309+.6*gC[nm],.36+.6*gC[nm]; f0,f1=f(m0),f(m1)
    for _ in range(5): m2=m1-f1*(m1-m0)/(f1-f0); m0,f0,m1,f1=m1,f1,m2,f(m2)
    ed[nm]=m1; print("   %-17s lower edge of bare M0: worked out %.2f, seen %.2f to %.2f"%(nm,m1,*seen_[nm]))
check("F4 and it gives the lower edges of the window for all five particles",all(seen_[k][0]-.02<ed[k]<seen_[k][1]+.05 for k in ed))
print("%d/%d"%(sum(ok),len(ok))); raise SystemExit(0 if all(ok) else 1)
