"""Can rigid sphere clumps (LAMMPS GRANULAR + RIGID) stand in for flat-faced rock blocks?

A: a clump under a known external force + torque must accelerate as F/m, T/I.
B: a cubic clump block is dragged at constant slow speed over a flat bed made of the
   same spheres. For truly flat faces shear/normal = mu. Report what clumps give.
"""
import json, numpy as np
from lammps import lammps
E, NU, REST, RHO, G = 1e8, .25, .5, 2650., 9.81
def new():
    l = lammps(cmdargs=['-screen','none','-log','none'])
    for c in ['units si','atom_style sphere','atom_modify map array','boundary f f f','newton off','comm_modify vel yes']: l.command(c)
    return l
def grid(n, s): 
    g = np.arange(n)*s; return np.array(np.meshgrid(g,g,g,indexing='ij')).reshape(3,-1).T
def surface(p):
    lo, hi = p.min(0), p.max(0); return p[((p<lo+1e-12)|(p>hi-1e-12)).any(1)]
def block(L, n, r):               # sphere centres on the shell of an L cube, outer face flush with L
    s = (L-2*r)/(n-1); return surface(grid(n,s)) + r, s
def rigidfile(fn, mol, m, com, I, v=(0,0,0)):
    open(fn,'w').write(f"1\n{mol} {m} {com[0]} {com[1]} {com[2]} {I} {I} {I} 0 0 0 {v[0]} {v[1]} {v[2]} 0 0 0 0 0 0\n")

def test_a():
    L=.1; r=.0125; x,_=block(L,7,r); x=x+.05; l=new()
    l.command('region b block 0 0.4 0 0.4 0 0.4'); l.command('create_box 1 b')
    for p in x: l.command(f'create_atoms 1 single {p[0]} {p[1]} {p[2]}')
    l.command(f'set group all diameter {2*r} density {RHO}')
    l.command('fix m all property/atom mol ghost yes'); l.command('set group all mol 1')
    l.command('pair_style granular'); l.command(f'pair_coeff * * hertz/material {E} {REST} {NU} tangential mindlin NULL 1.0 0.5 damping coeff_restitution')
    l.command('neigh_modify exclude molecule/intra all'); l.command('thermo_style custom step')
    m=RHO*L**3; I=m*L*L/6; com=x.min(0)-r+L/2
    rigidfile('rigid-a.txt',1,m,com,I)
    l.command(f'comm_modify cutoff {2.0*L} vel yes'); l.command('fix h all external pf/callback 1 1')
    F=np.array([3.,0,0]); T=np.array([0,0,.2]); 
    def cb(ctx,step,nl,tag,xx,f):  # distribute F and T over spheres: f_i = F/n + w x r_i
        d=xx-xx.mean(0); S=(d[:,0]**2+d[:,1]**2).sum(); f[:,:]=F/len(xx)+np.cross(T/S,d)
    l.set_fix_external_callback('h',cb,None)
    l.command('fix r all rigid/small molecule infile rigid-a.txt')
    l.command('timestep 1e-5'); l.command('run 1000 post no')
    v=l.numpy.extract_atom('v')[:l.extract_global('nlocal')]; w=l.numpy.extract_atom('omega')
    X=l.numpy.extract_atom('x')[:len(v)]; t=.01
    d=X-X.mean(0); wz=(d[:,0]*(v-v.mean(0))[:,1]-d[:,1]*(v-v.mean(0))[:,0]).sum()/(d[:,:2]**2).sum()
    return dict(velocity_error=abs(v.mean(0)[0]/(F[0]/m*t)-1), spin_error=abs(wz/(T[2]/I*t)-1), spheres=len(x))

def test_b(n, ratio, mu=.5, angle=0., L=.1):
    """n spheres per edge; ratio = spacing/radius."""
    r=L/((n-1)*ratio+2); x,s=block(L,n,r); 
    c,sn=np.cos(angle),np.sin(angle); q=x-L/2; x=np.c_[c*q[:,0]-sn*q[:,1], sn*q[:,0]+c*q[:,1], q[:,2]]
    nx=int((L*2.2)/s)+1; ny=int((L*1.7)/s)+1
    bed=np.array([(i*s-L*.85, j*s-L*.85, 0) for i in range(nx) for j in range(ny)])
    # start with spheres vertically clear, let block settle
    x[:,2]+=L/2+r+ .02*r
    l=new(); l.command(f'region b block {-L*1.2} {L*1.8} {-L*1.2} {L*1.2} {-2*r} {L*2}'); l.command('create_box 2 b')
    for p in x: l.command(f'create_atoms 1 single {p[0]} {p[1]} {p[2]}')
    for p in bed: l.command(f'create_atoms 2 single {p[0]} {p[1]} {p[2]}')
    l.command(f'set group all diameter {2*r} density {RHO}')
    l.command('fix m all property/atom mol ghost yes'); l.command('set type 1 mol 1'); l.command('set type 2 mol 2')
    l.command('pair_style granular'); l.command(f'pair_coeff * * hertz/material {E} {REST} {NU} tangential mindlin NULL 1.0 {mu} damping coeff_restitution')
    l.command(f'neighbor {.3*r} bin'); l.command('neigh_modify delay 0 every 1 check yes'); l.command('neigh_modify exclude molecule/intra all'); l.command('thermo_style custom step')
    l.command('group blk type 1'); l.command('group bed type 2'); l.command('fix z bed freeze')
    m=RHO*L**3; I=m*L*L/6; rigidfile('rigid-b.txt',1,m,(0,0,x[:,2].mean()),I)
    st={'k':None,'x0':0,'V':0.02,'t0':0,'F':0}
    # weak spring drags COM at V; rotation left free (as for a real joint block); gravity on true mass
    dt=2e-6; K=4e4; cc=2*.4*np.sqrt(K*m)
    def cb(ctx,step,nl,tag,xx,f):
        f[:,:]=0; b=l.numpy.extract_atom('type')[:nl]==1; N=b.sum()
        f[b,2]=-m*G/N
        if st['k'] is not None:
            target=st['x0']+st['V']*(step-st['t0'])*dt
            vv=l.numpy.extract_atom('v')[:nl][b,0].mean()
            F=K*(target-xx[b,0].mean())+cc*(st['V']-vv); st['F']=F; f[b,0]=F/N
    l.command(f'comm_modify cutoff {2.0*L} vel yes'); l.command('fix h all external pf/callback 1 1'); l.set_fix_external_callback('h',cb,None)
    l.command('fix r blk rigid/small molecule infile rigid-b.txt')
    l.command(f'timestep {dt}'); l.command('run 25000 post no')
    ty=l.numpy.extract_atom('type')[:l.extract_global('nlocal')]
    st.update(k=1,x0=l.numpy.extract_atom('x')[:len(ty)][ty==1,0].mean(),t0=l.extract_global('ntimestep'))
    out=[]; z=[]; X=[]
    dist=2.5*s; steps=int(dist/st['V']/dt/200)
    for _ in range(steps):
        l.command('run 200 pre no post no'); ty=l.numpy.extract_atom('type')[:l.extract_global('nlocal')]; p=l.numpy.extract_atom('x')[:len(ty)][ty==1]
        out.append(st['F']/(m*G)); z.append(p[:,2].mean()); X.append(p[:,0].mean())
    o=np.array(out)[steps//5:]; 
    return dict(spheres_per_edge=n,spacing_over_radius=ratio,angle_deg=float(np.degrees(angle)),sphere_radius_mm=r*1e3,block_spheres=len(x),
      nominal_mu=mu,mean_apparent_mu=float(o.mean()),peak_apparent_mu=float(o.max()),dilation_over_L=float(np.ptp(z)/L))
if __name__=='__main__':
    R={'A':test_a()}; print(R['A'],flush=True); R['B']=[]
    for n,ra,a in [(7,1.5,0),(7,1.,0),(11,1.,0),(11,.5,0),(11,1.,np.radians(20)),(15,.5,0)]:
        q=test_b(n,ra,angle=a); R['B'].append(q); print(q,flush=True)
    json.dump(R,open('clump-results.json','w'),indent=1)
