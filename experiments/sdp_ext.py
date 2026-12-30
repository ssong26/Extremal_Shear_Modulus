"""Floating-point experiment (not a proof): the program of sdp_bound.py with auxiliary fields, Section 6.2 of the paper.
Each auxiliary field is the projection of a local field tau in the soft phase.  Coarse grid of spacing 1/3."""
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "sdp_core.py")).read())
def build(taus):
    """taus: list of functions tau(R,W)-> (n0 x81) linear in X0=(const,U,h) for the soft phase; hard phase tau=0"""
    q=len(taus); n0=n; nn=n0+45*q
    ex=lambda A:np.vstack([A,np.zeros((nn-n0,81))])
    U0=ex(Uf); Pq=ex(Pm); parx=np.vstack([parity]+[parity[1:46]]*q)
    Vs=[]
    for k in range(q):
        V=np.zeros((nn,81)); V[n0+45*k:n0+45*(k+1)]=Uf[1:46]; Vs.append(V)
    def fm(ph,w):
        W=np.diag(w) if ph==1 else np.zeros((3,3)); R=I/6-W; T=ex(Tf(R)); S=ex(S1 if ph==1 else S2); r=np.diag(R); out=[]
        Q=[V+(ex(t(R,W)) if ph==1 else 0) for V,t in zip(Vs,taus)]
        fl=[U0,T]+Vs
        for i,A in enumerate(fl):
            for j,C in enumerate(fl):
                if j<i: continue
                for M in Mq: out.append(sym(A@M@C.T))
                for M in Mc: out.append(sym(A@(M@r).reshape(81,81)@C.T))
        for V in [U0,T,Pq]+Vs:
            for M in Ms: out.append(sym(S@M@V.T))
        for V in [U0-Pq,T]+Vs:
            for q_ in Q:
                for M in Ms: out.append(sym(q_@M@V.T))
        for M in Mpair2: out.append(sym(U0@M@Pq.T))
        z=np.zeros((nn,nn)); z[46:55,46:55]=np.eye(9); out.append(z); return out
    v0=[];v1=[]; fl=[p,0*p]+[0*p]*q
    for i,a in enumerate(fl):
        for j,c in enumerate(fl):
            if j<i: continue
            v0+=[a@M@c for M in Mq]+[0]*len(Mc); v1+=[0]*(len(Mq)+len(Mc))
    for a in [p,0*p,p]+[0*p]*q: v0+=[0]*len(Ms); v1+=[2*(p@M@a) for M in Ms]
    k=(2+q)*q*len(Ms); v0+=[0]*k; v1+=[0]*k
    for M in Mpair2: v0.append(p@M@p); v1.append(0)
    v0.append(2/35); v1.append(0); return fm,np.array(v0),np.array(v1),parx
def solve(taus,K,verbose=False):
    fm,v0,v1,parx=build(taus); pts=[(a/K,b/K,(K-a-b)/K) for a in range(K+1) for b in range(K+1-a)]
    sec=[np.where((parx==s).all(1))[0] for s in ((0,0,0),(1,1,0))]; full=np.concatenate(sec)
    cut=lambda ph,w:(lambda F:[np.array([f[np.ix_(s,s)] for f in F]) for s in sec])(fm(ph,w))
    F2=cut(2,None); F1=[cut(1,w) for w in pts]; N=len(v0); rng=np.random.default_rng(0)
    cols=[]
    for F in [F2]+F1:
        for f in F: g=f.reshape(N,-1); cols.append(g@rng.normal(size=(g.shape[1],min(60,g.shape[1]))))
    G=np.concatenate(cols+[v0[:,None],v1[:,None]],1); Qm,Rm,pv=sl.qr(G.T,mode='economic',pivoting=True); d=abs(np.diag(Rm)); rk=(d>1e-8*d[0]).sum(); keep=np.sort(pv[:rk])
    m=cp.Variable(rk); al,be,ga,a2=[cp.Variable() for _ in range(4)]; cons=[v1[keep]@m==-1]
    def psd(Fs,cst,which):
        for si in which:
            k=len(sec[si]); X=cp.reshape(m@Fs[si][keep].reshape(rk,-1),(k,k),order='C')
            if si==0: E0=np.zeros((k,k)); E0[0,0]=1; X=X-cst*E0
            cons.append((X+X.T)/2>>0)
    psd(F2,a2,(0,1))
    for w,f in zip(pts,F1): psd(f,al+be*sum(x*x for x in w)+ga*np.prod(w),(0,1) if w[0]>=w[1]>=w[2] else (1,))
    pr=cp.Problem(cp.Minimize(v0[keep]@m-.5*a2-.5*(al+be*2/3+ga/108)),cons); pr.solve(solver=cp.CLARABEL,verbose=verbose)
    return pr.status,pr.value,rk,[len(s) for s in sec]
def tl(M4): X=np.zeros((n,81)); X[0]=np.einsum('ijkl,klmn->ijmn',M4,P).ravel(); return X     # tau = M4 applied to E
th=lambda R,W:Hrows                                   # chi1 h
tw=lambda R,W:tl(np.einsum('ik,jl->ijkl',W,W))        # chi1 W E W
tw2=lambda R,W:tl(np.einsum('ik,jl->ijkl',W@W,I))     # chi1 W^2 E
F4 = lambda X: X.reshape(n, 3, 3, 3, 3)
tU = lambda R, W: Uf                                                    # U = grad u_E
tUt = lambda R, W: np.swapaxes(F4(Uf), 1, 2).reshape(n, 81)             # U^T
ttr = lambda R, W: np.einsum('ij,qmmkl->qijkl', I, F4(Uf)).reshape(n, 81)    # (tr U) I
tWU = lambda R, W: np.einsum('im,qmjkl->qijkl', W, F4(Uf)).reshape(n, 81)    # W U
tWh = lambda R, W: np.einsum('im,qmjkl->qijkl', W, F4(Hrows)).reshape(n, 81) # W h

if __name__ == "__main__":
    cases = [("none", []), ("h", [th]), ("WEW", [tw]), ("W^2 E", [tw2]), ("U", [tU]), ("U^T", [tUt]), ("(tr U) I", [ttr]),
             ("W U", [tWU]), ("W h", [tWh]), ("h and U", [th, tU]), ("U^T and W h", [tUt, tWh])]
    for name, taus in cases:
        t0 = time.time(); r = solve(taus, 3)
        print("auxiliary field %-12s status %-18s optimal value %.7f  (%.0f s)" % (name + ":", r[0], r[1], time.time() - t0), flush=True)
