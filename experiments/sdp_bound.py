"""Floating-point experiment (not a proof): semidefinite program for the upper bound, Section 6.2 of the paper.
The unknowns are multipliers of the equilibrium equations and of quadratic and cubic null Lagrangians;
W is restricted to the grid of spacing 1/K in the simplex {W >= 0, tr W = 1}.  Needs numpy, scipy, cvxpy, clarabel."""
import numpy as np, itertools, time, cvxpy as cp, scipy.linalg as sl
I=np.eye(3); I3=I
def sym4(T): return sum(np.transpose(T,p) for p in itertools.permutations(range(4)))/24
def LR(R): return (6/7)*sym4(np.einsum('ij,kl->ijkl',I,R))-(3/35)*np.trace(R)*sym4(np.einsum('ij,kl->ijkl',I,I))
B=[]
for m in itertools.combinations_with_replacement(range(3),4):
    t=np.zeros((3,)*4); t[m]=1; t=sym4(t); B.append(t-LR(np.einsum('iikl->kl',t)))
# keep sign-parity: orthonormalise within parity classes
par=[tuple(sum(np.array(m)==i)%2 for i in range(3)) for m in itertools.combinations_with_replacement(range(3),4)]
H=[];Hp=[]
for p in sorted(set(par)):
    A=np.array([b.ravel() for b,q in zip(B,par) if q==p]); u,s,v=np.linalg.svd(A,full_matrices=False)
    for x in v[s>1e-9]: H.append(x.reshape((3,)*4)); Hp.append(p)
E=[np.diag([1,-1,0])/2**.5,np.diag([1,1,-2])/6**.5]; Ep=[(0,0,0)]*2
for i,j in ((0,1),(0,2),(1,2)):
    e=np.zeros((3,3));e[i,j]=e[j,i]=2**-.5;E.append(e);Ep.append(tuple(int(k in(i,j)) for k in range(3)))
n=1+45+9; P=sum(np.einsum('ij,kl->ijkl',e,e) for e in E)
U=np.zeros((n,3,3,3,3)); parity=[(0,0,0)]; q=1
for i in range(3):
    for j in range(3):
        for e,ep in zip(E,Ep):
            U[q,i,j]=e; pp=[0,0,0]; pp[i]^=1; pp[j]^=1; parity.append(tuple(a^b for a,b in zip(pp,ep))); q+=1
parity+=Hp; parity=np.array(parity)
Uf=U.reshape(n,81); Pm=np.zeros((n,81)); Pm[0]=P.ravel()
Hrows=np.zeros((n,81)); Hrows[46:]=np.array(H).reshape(9,81)
def Tf(R): X=Hrows.copy(); X[0]=LR(R).ravel(); return X
def Sig(k,m):
    S=(U+np.swapaxes(U,1,2))/2; t=np.einsum('qiikl->qkl',S); return (2*m*S+(k-2*m/3)*np.einsum('ij,qkl->qijkl',I,t)).reshape(n,81)
S1,S2=Sig(1,1),Sig(2,2)
def pairings(L):
    if not L: yield []; return
    a=L[0]
    for i in range(1,len(L)):
        for r in pairings(L[1:i]+L[i+1:]): yield [(a,L[i])]+r
def delta(names,pr): # tensor of products of deltas with index order names (list of ints)
    N=len(names); lab={}; 
    sub=[]; out=['']*N
    for t,(a,b) in enumerate(pr):
        x,y=chr(97+2*t),chr(98+2*t); sub.append(x+y); out[names.index(a)]=x; out[names.index(b)]=y
    return np.einsum(','.join(sub)+'->'+''.join(out),*[I]*len(pr))
# generic kernel lists: M (81x81) acting on (first field, second field)
Mpair=[delta(list(range(8)),p).reshape(81,81) for p in pairings(list(range(8)))]
Mq=[]
for M in Mpair:   # indices a c k l b d m n ; derivative indices c,d = positions 1,5
    t=M.reshape((3,)*8); Mq.append((t-np.swapaxes(t,1,5)).reshape(81,81))
def indep(vs,tol=1e-8):
    A=np.array([v.ravel() for v in vs]).T; Q,R,p=sl.qr(A,mode='economic',pivoting=True); d=abs(np.diag(R)); return sorted(p[:(d>tol*max(d[0],1e-30)).sum()])
Mq=[Mq[i] for i in indep(Mq)]
eps=np.zeros((3,3,3))
for p in itertools.permutations(range(3)): eps[p]=np.linalg.det(np.eye(3)[list(p)])
Mc=[] # shape 81x81x9(g,e) stored for symmetric R diag => contract with R_{ge}
for tri in itertools.combinations(range(7),3):      # among a k l b m n g -> positions
    rest=[i for i in range(7) if i not in tri]
    for pr in pairings(rest):
        L='aklbmng'; lab=list(L); x=[L[i] for i in tri]; s1=''.join(x); d=[L[i]+L[j] for i,j in pr]
        Mc.append(np.einsum('cde,'+s1+','+','.join(d)+'->acklbdmnge',eps,eps,I,I).reshape(81*81,9)[:, [0,4,8]])
Mc=[Mc[i] for i in indep(Mc)]
sym=lambda A:(A+A.T)/2
Ms=[delta([0,1,2,3,4,5,6,7],[(1,5)]+p).reshape(81,81) for p in pairings([0,2,3,4,6,7])]   # sigma_{ij;kl} V_{pj;qr}: j contracted
Ms=[Ms[i] for i in indep(Ms)]
def forms(ph,w):
    R=I/6-np.diag(w) if ph==1 else I/6; T=Tf(R); S=S1 if ph==1 else S2; r=np.diag(R); out=[]
    for A in (Uf,T):
        for C in (Uf,T):
            for M in Mq: out.append(sym(A@M@C.T))
    for A in (Uf,T):
        for C in (Uf,T):
            for M in Mc: out.append(sym(A@(M@r).reshape(81,81)@C.T))
    for V in (Uf,T,Pm):
        for M in Ms: out.append(sym(S@M@V.T))
    for M in Mpair2: out.append(sym(Uf@M@Pm.T))
    z=np.zeros((n,n)); z[46:,46:]=np.eye(9); out.append(z)
    return out
# linear in U: contraction of U with isotropic 4-index P pairings
Mpair2=[Mpair[i] for i in indep([Pm@M for M in Mpair])]
p=P.ravel(); pz=np.zeros(81); v0=[];v1=[]
for a in (p,pz):
    for c in (p,pz):
        for M in Mq: v0.append(a@M@c); v1.append(0)
v0+= [0]*(4*len(Mc)); v1+=[0]*(4*len(Mc))
for a in (p,pz,p):
    for M in Ms: v0.append(0); v1.append(2*(p@M@a))
for M in Mpair2: v0.append(p@M@p); v1.append(0)
v0.append(2/35); v1.append(0); v0=np.array(v0);v1=np.array(v1)
print(len(Mq),len(Mc),len(Ms),len(Mpair2),len(v0))
def run(K,verbose=False,use=None,pts=None):
    pts=pts or [(a/K,b/K,(K-a-b)/K) for a in range(K+1) for b in range(K+1-a)]
    sec=[np.where((parity==s).all(1))[0] for s in ((0,0,0),(1,1,0))]+[np.where((parity==s).all(1))[0] for s in ((1,0,1),(0,1,1))]
    F2=np.array(forms(2,None)); F1=[np.array(forms(1,w)) for w in pts]
    idx=np.arange(len(v0)) if use is None else use
    # independent multipliers over the samples
    A=np.concatenate([F2.reshape(len(v0),-1)]+[f.reshape(len(v0),-1) for f in F1[::max(1,len(F1)//12)]],1)[idx]
    G=np.concatenate([A,v0[idx,None],v1[idx,None]],1); Qm,Rm,pv=sl.qr(G.T,mode='economic',pivoting=True); d=abs(np.diag(Rm)); rk=(d>1e-9*d[0]).sum(); keep=idx[np.sort(pv[:rk])]
    m=cp.Variable(rk); al,be,ga,a2=[cp.Variable() for _ in range(4)]; cons=[v1[keep]@m==-1]
    # L(X)=sum m_i(F_i): mean = v0.m + v1.m mu.  want  -> bound: sum m_i F_i >= poly => v0.m - mu >= E poly => mu <= v0.m - E poly
    def psd(F,cst):
        for s in sec[:2] if True else sec:
            k=len(s); E0=np.zeros((k,k)); 
            Fs=F[np.ix_(keep,s,s)].reshape(rk,-1)
            X=cp.reshape(m@Fs,(k,k),order='C')
            if s[0]==0: E0[0,0]=1; X=X-cst*E0
            cons.append((X+X.T)/2>>0)
    psd(F2,a2)
    for w,f in zip(pts,F1): psd(f,al+be*sum(x*x for x in w)+ga*np.prod(w))
    obj=v0[keep]@m-.5*a2-.5*(al+be*2/3+ga/108)
    pr=cp.Problem(cp.Minimize(obj),cons); pr.solve(solver=cp.CLARABEL,verbose=verbose)
    return pr.status,pr.value,rk,(m.value,keep,al.value,be.value,ga.value,a2.value)

if __name__ == "__main__":
    for K in (3, 6):
        t0 = time.time(); r = run(K)
        print("grid 1/%d: status %s, optimal value %.7f, %d multipliers, %.0f s" % (K, r[0], r[1], r[2], time.time() - t0), flush=True)
    print("3557/2536 = %.7f" % (3557 / 2536))
