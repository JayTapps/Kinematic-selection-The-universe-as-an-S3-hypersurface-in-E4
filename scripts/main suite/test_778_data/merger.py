import numpy as np
from scipy.integrate import solve_ivp
def psi(rho,z,d,m=1.):
    r1=np.hypot(rho,z-d/2);r2=np.hypot(rho,z+d/2);p=1+m/2/r1+m/2/r2;return p,-m/2*rho*(1/r1**3+1/r2**3),-m/2*((z-d/2)/r1**3+(z+d/2)/r2**3)
def shoot(z0,d):                                              # minimal surface round both holes, from the axis to the mid-plane
    def f(t,y):
        rho,z,b,A=y; p,pr,pz=psi(rho,z,d); c,s=np.cos(b),np.sin(b)      # tangent (cos b, sin b) in (rho,z), outward normal (-sin b, cos b)
        k=-(4*(-s*pr+c*pz)/p)*-1+0; geo=(-s)/rho if rho>1e-9 else None
        n=(-s,c); dn=4*(n[0]*pr+n[1]*pz)/p; db=dn/1.+(n[0]/rho if rho>1e-9 else dn*0+(-0)) ; 
        if rho<=1e-6: db=dn/2
        return [c,s,db,2*np.pi*rho*p**4]
    ev=lambda t,y:y[1]; ev.terminal=True; ev.direction=-1; w=lambda t,y:y[0]-1e-7; w.terminal=True;w.direction=-1
    s=solve_ivp(f,(0,50),[1e-6,z0,0.,0.],events=(ev,w),rtol=1e-10,atol=1e-12,max_step=.05); return (s.y[2,-1]+np.pi/2,2*s.y[3,-1]) if len(s.t_events[0]) else (np.nan,np.nan)
if __name__=="__main__":
  for d in (1.6,1.54,1.53,1.52,1.4,1.,.5):
      zs=np.linspace(d/2+.05,d/2+2.5,150); v=np.array([shoot(z,d)[0] for z in zs]); roots=[]
      for i in range(149):
          if np.isfinite(v[i:i+2]).all() and v[i]*v[i+1]<0 and abs(v[i]-v[i+1])<1:
              a,b=zs[i],zs[i+1]
              for _ in range(50): c=(a+b)/2; (a,b)=(c,b) if shoot(c,d)[0]*shoot(a,d)[0]>0 else (a,c)
              roots.append(a)
      print(f"d={d} (d/M={d/2:.3f}): {len(roots)} minimal surfaces round both; area/16 pi M^2 = {[round(shoot(r,d)[1]/16/np.pi/4,4) for r in roots]}",flush=True)
