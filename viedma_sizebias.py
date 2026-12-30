"""viedma_sizebias.py: POST-HOC (2026-12-29), written by a review helper during outside checks of paper 2.
Equal L and D masses, N about 1000, one form's radii scaled by 1.02, 1.05 or 1.10: how often does the larger form win?
Uses the viedma_sim.py mechanism (base settings). Output: viedma_sizebias.log (400 runs per setting)."""
import sys; sys.dont_write_bytecode=True
import numpy as np
from multiprocessing import Pool
import viedma_sim as v
def run(args):
    N,rho,delta,rep=args   # rho = initial mean radius; total mass = N*rho^3 (fixed)
    rng=np.random.default_rng([7,N,int(delta*10),rep])
    maj=0  # 0 = coarse
    n0=int(round(500/rho**3)); h=np.r_[np.zeros(n0,np.int8),np.ones(500,np.int8)]
    r=np.r_[rho*rng.lognormal(-.25**2/2,.25,n0),rng.lognormal(-.25**2/2,.25,500)]; M0=np.sum(r**3); t=0; st=0; nmid=None
    lam,s,dt=4.0,2.0,0.01
    while True:
        u=r.sum()/(r*r).sum(); r=np.maximum(r+dt*(u-1/r),0); keep=r>1e-3
        if not keep.all(): r,h=r[keep],h[keep]
        r*=(M0/np.sum(r**3))**(1/3); t+=dt; st+=1
        r2=r*r; p=np.where(r>0.6,1-np.exp(-lam*r2*dt),0); ev=np.flatnonzero(rng.random(r.size)<p)
        if ev.size:
            mp=r[ev]**3; chip=rng.uniform(.05,.5,ev.size)*mp; r[ev]=(mp-chip)**(1/3); hc=h[ev]; att=np.zeros(ev.size,bool); A=r2.sum()
            for hd in (0,1):
                xa=r2[h==hd].sum()/A; att|=(hc==hd)&(rng.random(ev.size)<s*xa/(1+s*xa))
            m3=r**3
            for hd in (0,1):
                sel=att&(hc==hd)
                if sel.any():
                    idx=np.flatnonzero(h==hd); cum=np.cumsum(r2[idx])
                    np.add.at(m3,idx[np.minimum(np.searchsorted(cum,rng.random(sel.sum())*cum[-1]),idx.size-1)],chip[sel])
            r=m3**(1/3); new=~att; r=np.concatenate([r,chip[new]**(1/3)]); h=np.concatenate([h,hc[new]])
        if st==300: nmid=r.size
        if st%25==0 or t>=60:
            fm=np.sum(r[h==maj]**3)/np.sum(r**3)
            if fm>.99 or fm<.01 or t>=60: return (N,rho,delta,int(fm>.5),int(fm>.99 or fm<.01),nmid or r.size,t)
if __name__=="__main__":
    with Pool(8) as pool:
        for rho in (1.02,1.05,1.10):
            res=pool.map(run,[(1000,rho,0,i) for i in range(400)],chunksize=2)
            print("equal mass, hand0 radius x",rho,"hand0 wins",sum(x[3] for x in res),"of 400",flush=True)
