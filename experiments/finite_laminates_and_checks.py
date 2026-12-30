"""Second implementation of the checks for the paper, made in a separate review session; it does not import the other programs.
The finite laminates at the end use a variant of stage 3 in which the rank-two states are built directly."""
import sympy as sp, numpy as np, itertools as it, random
from fractions import Fraction as Fr
from numpy.polynomial import polynomial as NP
random.seed(4); R3=range(3); PE=list(it.permutations(range(4)))
X=sp.symbols('X0:3'); a,b,c=X
Hq=[a**4-6*a*a*b*b+b**4,b**4-6*b*b*c*c+c**4,c**4-6*c*c*a*a+a**4]
for p,q,r in ((a,b,c),(b,c,a),(c,a,b)): Hq+=[p*q*(p*p-q*q),p*q*(6*r*r-p*p-q*q)]
def ten(P):
    T=np.empty((3,)*4,object)
    for i in it.product(R3,repeat=4):
        d=P
        for k in i: d=sp.diff(d,X[k])
        T[i]=Fr(int(sp.numer(d)),int(sp.denom(d)))/24 if i==tuple(sorted(i)) else None
    for i in it.product(R3,repeat=4): T[i]=T[tuple(sorted(i))]
    return T
HB=[ten(P) for P in Hq]
Id=np.array([[Fr(int(i==j)) for j in R3] for i in R3],object)
def sy(T): return sum(np.transpose(T,p) for p in PE)*Fr(1,24)
def E(s,*o):   # object einsum
    return np.einsum(s,*o,optimize=False)
def LL(R): return Fr(6,7)*sy(E('ij,kl->ijkl',Id,R))-Fr(3,35)*np.trace(R)*sy(E('ij,kl->ijkl',Id,Id))
B=[(np.array(m,object)*Fr(1),w) for m,w in (([[1,0,0],[0,-1,0],[0,0,0]],Fr(1,2)),([[1,0,0],[0,1,0],[0,0,-2]],Fr(1,6)),([[0,1,0],[1,0,0],[0,0,0]],Fr(1,2)),([[0,0,1],[0,0,0],[1,0,0]],Fr(1,2)),([[0,0,0],[0,0,1],[0,1,0]],Fr(1,2)))]
def cof(G): return np.array([[G[(i+1)%3,(j+1)%3]*G[(i+2)%3,(j+2)%3]-G[(i+1)%3,(j+2)%3]*G[(i+2)%3,(j+1)%3] for j in R3] for i in R3],object)
det=lambda M:(M[0]*cof(M)[0]).sum(); n2=lambda T:(T*T).sum(); tr=np.trace
rq=lambda:Fr(random.randint(-9,9),random.randint(1,7))
ok=dict(L=1,Jgen=1,Jhard=1,Jsoft=1,Bsum=1,sos=1,energy=1)
for trial in range(25):          # full (non-diagonal) random rational data; identities are polynomials of low degree
    M=np.array([[rq() for _ in R3] for _ in R3],object);S=M+M.T
    h=sum(rq()*T for T in HB); al,be=rq(),rq()
    def J(R): T=LL(R)+h; return sum(w*(cof(E('ijkl,kl->ij',T,e))*R).sum() for e,w in B)
    T=LL(S)+h; t=tr(S)
    ok['L']&= n2(LL(S))==Fr(6,7)*n2(S)-Fr(3,35)*t*t and (E('ijkk->ij',T)==S).all() and n2(T)==n2(LL(S))+n2(h)
    g=E('ijkl,jmkl,im->',T,T,S)-Fr(1,3)*tr(S.dot(S).dot(S))-E('ijkl,ij,kl->',T,S,S)+Fr(1,3)*t*n2(S)+Fr(1,2)*t*(n2(S)-Fr(1,3)*t*t-n2(T)+Fr(1,3)*n2(S))
    ok['Jgen']&= g==J(S); ok['Jhard']&= J(Id*Fr(1,6))==-Fr(1,540)-n2(h)/12
    W=S+Id*((1-t)/3); assert tr(W)==1
    ok['Jsoft']&= J(Id*Fr(1,6)-W)==-Fr(221,5292)+Fr(79,1470)*n2(W)+Fr(34,49)*det(W)-Fr(1,7)*E('ijkl,ij,kl->',h,W,W)+Fr(5,12)*n2(h)-E('ijkl,ijkm,lm->',h,h,W)
    A=(E('ij,kl->ijkl',W,Id)+E('jk,il->ijkl',W,Id)+E('ik,jl->ijkl',W,Id))*Fr(1,3); v=E('iikl->kl',A)
    Bl=A-Fr(1,5)*(E('ij,kl->ijkl',Id,v)+E('jk,il->ijkl',Id,v)+E('ik,jl->ijkl',Id,v))      # B^l, l last; W general
    ok['Bsum']&= E('ijkl,ijkm,lm->',Bl,Bl,W)==-Fr(4,15)+Fr(2,3)*n2(W)+Fr(6,5)*det(W)
    Y=h+Bl*Fr(1,14)
    ok['sos']&= Fr(5,6)*n2(h)-2*J(Id*Fr(1,6)-W)-(Fr(163,1890)-Fr(4,35)*n2(W)-Fr(7,5)*det(W))==2*E('ijkl,ijkm,lm->',Y,Y,W)
    es=[(e+al*Fr(1,2)*(S.dot(e)+e.dot(S))+be*E('ijkl,kl->ij',T,e),w) for e,w in B]
    ok['energy']&= sum(w*tr(e)**2 for e,w in es)==(al+be)**2*(n2(S)-t*t/3) and sum(w*n2(e) for e,w in es)==5+Fr(10,3)*al*t+Fr(4,3)*be*t+al**2*(Fr(11,12)*n2(S)+t*t/4)+Fr(4,3)*al*be*n2(S)+be**2*(Fr(11,21)*n2(S)-Fr(3,35)*t*t+n2(h))
print("Section 4 identities at random non-diagonal rational data:",{k:bool(v) for k,v in ok.items()})
A_,B_,et=sp.symbols('a b eta'); N=sp.Rational(2,35); Q=sp.Rational
def en(K,mu,t,R2,H): return (K-Q(2,3)*mu)*(A_+B_)**2*(R2-t*t/3)+2*mu*(5+Q(10,3)*A_*t+Q(4,3)*B_*t+A_**2*(Q(11,12)*R2+t*t/4)+Q(4,3)*A_*B_*R2+B_**2*(Q(11,21)*R2-Q(3,35)*t*t+H))
q=sp.expand((en(1,1,-Q(1,2),Q(5,12),2*N*(1-et))+en(2,2,Q(1,2),Q(1,12),2*N*et))/10)
print("(4.11):",sp.expand(q-(3+A_/3+Q(2,15)*B_+Q(7,45)*A_**2+Q(8,45)*A_*B_+(Q(37,450)+Q(4,175)*et)*B_**2))==0,end=" ")
so=sp.solve([q.diff(A_),q.diff(B_)],[A_,B_]); mu=sp.simplify(q.subs(so)/2); print("(4.12):",sp.simplify(mu-(861+632*et)/(56*(11+8*et)))==0, mu.subs(et,Q(119,144)))
# (5.11) with separately derived differential equations and Sturm sequences
s,g,cc,x=sp.symbols('s g c x'); p=16*(7-3*s)/(3*(7+8*s)); hh=(4-2*s)/(1+s)
Fg=-(12*g**2*s**3-47*g**2*s-35*g**2-48*g*s**2+48*g*s+84*g-112*s+224)/(2*s*(24*s**2-24*s-49))
def mand(pp,gg,h_,s):   # own reduction of I(K_n,C,n) for transversely isotropic A, isotropic C, normal n: Mandel components
    al=1+Q(9,7)*s; q2=6-Q(18,7)*s-pp*al; r=6-Q(36,7)*s-2*al*q2; k3=(6-Q(36,7)*s)/al; l=(k3-cc)/3
    # C: in-plane diag (l+c), couplings l. D=A-C
    d11=(pp+gg)/2-l-cc; d12=(pp-gg)/2-l; d13=q2-l; d33=r-l-cc
    I11=d11-d13**2/r; I12=d12-d13**2/r; I13=d13-d13*d33/r; I33=d33-d33**2/r
    trace=2*I11+I33+(gg-cc)+2*((h_-cc)-(h_-cc)**2/h_); J_=(2*I11+I33+2*I12+4*I13)/3
    return sp.cancel(sp.together(3/s*(trace-J_)/5))
Fc=mand(p,g,hh,s); D=54*s**2-6*s-49
print("(5.10) equals mine:",sp.simplify(Fc-(3*(54*s**3+56*s**2-64*s-63)/((s-2)*D)*cc**2+3*(18*s**2-6*s-7)/D*cc+6*g-36*(s-1)*(3*s-7)/D)/(5*s))==0,
 " (5.8) equals mine:",sp.simplify(Fg-((1+s)*(12*s**2-12*s-35)*g**2-12*(4*s**2-4*s-7)*g+224-112*s)/(2*s*(49+24*s-24*s**2)))==0)
G_=[2,'2.399999','1.919997','1.448747','1.179024','0.95525','1.694765','-3.673426','17.656051','-31.900221','30.576448']; Ga=[2,'4.033306','3.99374','3.556757','3.787429','4.430444','5.068433','3.763101','31.727498']
G=sum(Q(v)*x**i for i,v in enumerate(G_)); Gm=sum(Q(v)*x**i for i,v in enumerate(Ga))
def pos(e,hi):
    n,d=sp.fraction(sp.cancel(sp.together(e))); return all(sp.Poly(f,x).count_roots(0,hi)==0 for f in (n,d)) and (n/d).subs(x,hi/2)>0
print("(5.11) Sturm:",pos(Fg.subs({s:Q(1,2)-x,g:G},simultaneous=True)-G.diff(x),Q(1,3)),pos(Fc.subs({s:Q(1,3)-x,g:G.subs(x,Q(1,6)+x),cc:Gm},simultaneous=True)-Gm.diff(x),Q(1,6))," Gamma(1/6)/2=",sp.N(Gm.subs(x,Q(1,6))/2,14))
# genuine finite laminates following Section 5.2, exact states, every inserted state legal
rt=2**.5; PR=[(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]; nv=lambda M:np.array([M[i,j]*(1 if i==j else rt) for i,j in PR])
def nN(n): return np.array([nv((np.outer(e,n)+np.outer(n,e))/2) for e in np.eye(3)]).T
j_=nv(np.eye(3));Jn=np.outer(j_,j_)/3;I6=np.eye(6);c1=3*Jn+2*(I6-Jn);c2=6*Jn+4*(I6-Jn)
def lay(A,C,t,n):
    M=nN(n);D=A-C; return t*A+(1-t)*C-t*(1-t)*D@M@np.linalg.solve(M.T@((1-t)*A+t*C)@M,M.T@D)
def planar(Z,N):        # element of P with rank-two state Z: start at soft state Z/trZ, remove in 3 directions
    w,V=np.linalg.eigh(Z);U=V[:,1:];z=U.T@Z@U; X=z/np.trace(z); m=[np.array([np.cos(t),np.sin(t)]) for t in (0,np.pi/3,2*np.pi/3)]
    A=np.array([[k[0]**2,k[1]**2,k[0]*k[1]] for k in m]).T; d=X-z; t=np.linalg.solve(A,[d[0,0],d[1,1],d[0,1]])/N; assert t.min()>0
    C=c1.copy()
    for _ in range(N):
        for tj,k in zip(t,m):
            a_=1/(k@np.linalg.solve(X,k)); Y=X-a_*np.outer(k,k); e,W=np.linalg.eigh(Y); assert e[0]>-1e-12
            C=lay(lay(c1,c2,e[1],U@W[:,1]),C,tj/a_,U@k); X=X-tj*np.outer(k,k)
    assert abs(X-z).max()<1e-12; return C
ph=(1+5**.5)/2; ax=np.array([[0,1,ph],[0,1,-ph],[1,ph,0],[1,-ph,0],[ph,0,1],[-ph,0,1]])/(1+ph*ph)**.5
def full(M,N):
    X=np.eye(3)/3;C=c1.copy();tau=1/12/M
    for _ in range(M):
        for n in ax:
            a_=1/(n@np.linalg.solve(X,n)); C=lay(planar(X-a_*np.outer(n,n),N),C,tau/a_,n); X=X-tau*np.outer(n,n)
    e=np.linalg.eigvalsh(C); assert abs(X-np.eye(3)/6).max()<1e-12; return e
for M in (8,16,32):
    e=full(M,M); print(f"finite laminate, {M} rounds: shear moduli {e[0]/2:.6f}..{e[4]/2:.6f}, mean {e[:5].mean()/2:.7f}, K-24/17={e[5]/3-24/17:.1e}")
