"""Exact checks for the upper bound (Section 4). Needs sympy.
W is taken diagonal, W=diag(x,y,1-x-y); by rotation invariance this is no restriction. h is a general harmonic 4-tensor."""
import itertools, sympy as sp
R=sp.Rational; r3=range(3); x,y=sp.symbols('x y'); I=sp.eye(3); ok=True
def chk(name,v):
    global ok; v=bool(v); ok&=v; print("PASS" if v else "FAIL",name,flush=True)
idx=list(itertools.product(r3,repeat=4)); dl=lambda i,j:int(i==j)
X=sp.symbols('X0:3'); H9=sp.symbols('h0:9'); rr=sum(t*t for t in X)
def tens(P):                                          # symmetric 4-tensor of a quartic form
    P=sp.Poly(sp.expand(P),*X); out={}
    for m in itertools.combinations_with_replacement(r3,4):
        d=P.as_expr()
        for i in m: d=sp.diff(d,X[i])
        for q in set(itertools.permutations(m)): out[q]=sp.expand(d/24)
    return out
def Lmap(M): q=sum(M[i,j]*X[i]*X[j] for i in r3 for j in r3); return tens(R(6,7)*rr*q-R(3,35)*M.trace()*rr**2)
tr4=lambda T:sp.Matrix(3,3,lambda k,l:sum(T[(i,i,k,l)] for i in r3))
Rg=sp.Matrix(3,3,lambda i,j:sp.Symbol('r%d%d'%(min(i,j),max(i,j))))
chk("trace of L(R) is R",(tr4(Lmap(Rg))-Rg).applyfunc(sp.expand)==sp.zeros(3))
dot=lambda A,B:sp.expand(sum(A[i]*B[i] for i in idx)); n2=lambda M:sum(t**2 for t in M)
chk("|L(R)|^2 = 6/7|R|^2-3/35(tr R)^2",sp.expand(dot(Lmap(Rg),Lmap(Rg))-R(6,7)*n2(Rg)+R(3,35)*Rg.trace()**2)==0)
a,b,c_=X                                              # basis of harmonic quartics: h = general element
mons=[a**4,b**4,c_**4,a**3*b,a*b**3,b**3*c_,b*c_**3,a**3*c_,a*c_**3]
bas=[]
for m in mons:
    T=tens(m); S=Lmap(tr4(T)); bas.append({i:T[i]-S[i] for i in idx})
h={i:sp.expand(sum(H9[k]*bas[k][i] for k in range(9))) for i in idx}
chk("h is harmonic and the family is 9-dimensional",tr4(h).applyfunc(sp.expand)==sp.zeros(3) and sp.Matrix(9,81,lambda i,j:bas[i][idx[j]]).rank()==9)
E=[sp.diag(1,-1,0)/sp.sqrt(2),sp.diag(1,1,-2)/sp.sqrt(6)]+[sp.Matrix(3,3,lambda i,j:1/sp.sqrt(2) if (i,j) in((p,q),(q,p)) else 0) for p,q in((0,1),(0,2),(1,2))]
def Jdir(T,Rm):                                       # sum over E of cof(T:E):R, directly from the definition
    s=0
    for e in E:
        G=sp.Matrix(3,3,lambda i,j:sum(T[(i,j,k,l)]*e[k,l] for k in r3 for l in r3))
        s+=sum(G.cofactor_matrix()[i,j]*Rm[i,j] for i in r3 for j in r3)
    return sp.expand(s)
h2=dot(h,h)
T={i:Lmap(I/6)[i]+h[i] for i in idx}
chk("hard phase: J = -1/540-|h|^2/12",sp.expand(Jdir(T,I/6)+R(1,540)+h2/12)==0)
W=sp.diag(x,y,1-x-y); w=[W[i,i] for i in r3]; Rm=I/6-W; L0=Lmap(Rm); T={i:L0[i]+h[i] for i in idx}
w2=sp.expand(n2(W)); det=sp.expand(W.det()); hWW=sp.expand(sum(h[(i,i,k,k)]*w[i]*w[k] for i in r3 for k in r3))
hhW=sp.expand(sum(h[(i,j,k,l)]**2*w[l] for i,j,k,l in idx))
Js=Jdir(T,Rm)
chk("soft phase: formula for J",sp.expand(Js-(-R(221,5292)+R(79,1470)*w2+R(34,49)*det-hWW/7+R(5,12)*h2-hhW))==0)
sq=0; bb=0
for l in r3:
    A={(i,j,k):R(1,3)*(W[i,j]*dl(k,l)+W[j,k]*dl(i,l)+W[i,k]*dl(j,l)) for i in r3 for j in r3 for k in r3}
    tr=[sum(A[(i,i,k)] for i in r3) for k in r3]
    Bl={q:A[q]-R(1,5)*(dl(q[0],q[1])*tr[q[2]]+dl(q[1],q[2])*tr[q[0]]+dl(q[0],q[2])*tr[q[1]]) for q in A}
    sq+=w[l]*sum((h[q+(l,)]+Bl[q]/14)**2 for q in Bl); bb+=w[l]*sum(v**2 for v in Bl.values())
chk("sum w_l|B_l|^2 = -4/15+2/3|W|^2+6/5 det W",sp.expand(bb+R(4,15)-R(2,3)*w2-R(6,5)*det)==0)
chk("sum-of-squares identity",sp.expand(-2*Js+R(5,6)*h2-(R(163,1890)-R(4,35)*w2-R(7,5)*det)-2*sq)==0)
# mean energies of the trial strain E + a sym(RE) + b T:E
a,b,eta=sp.symbols('a b eta'); N=R(2,35)
def density(K,mu,trR,R2,H):                           # sum over E, with |R|^2 -> R2 and |h|^2 -> H (formulas (4.2)-(4.3))
    n=5+2*a*R(5,3)*trR+2*b*R(2,3)*trR+a*a*(R(11,12)*R2+trR**2/4)+2*a*b*R(2,3)*R2+b*b*(R(6,7)*R2-R(3,35)*trR**2+H-R2/3)
    return (K-R(2,3)*mu)*(a+b)**2*(R2-trR**2/3)+2*mu*n
def direct(K,mu,T,Rm):
    s=0
    for e in E:
        F=e+a*(Rm*e+e*Rm)/2+b*sp.Matrix(3,3,lambda i,j:sum(T[(i,j,k,l)]*e[k,l] for k in r3 for l in r3))
        s+=(K-R(2,3)*mu)*F.trace()**2+2*mu*n2(F)
    return sp.expand(s)
chk("energy formula, soft",sp.expand(direct(1,1,T,Rm)-density(1,1,Rm.trace(),n2(Rm),h2))==0)
Th={i:Lmap(I/6)[i]+h[i] for i in idx}
chk("energy formula, hard",sp.expand(direct(2,2,Th,I/6)-density(2,2,R(1,2),R(1,12),h2))==0)
en=sp.expand((density(1,1,-R(1,2),R(5,12),2*N*(1-eta))+density(2,2,R(1,2),R(1,12),2*N*eta))/10)
print("  mean energy:",sp.collect(en,[a,b]))
so=sp.solve([sp.diff(en,a),sp.diff(en,b)],[a,b],dict=True)[0]; m=sp.factor(sp.simplify(en.subs(so)/2)); print("  mu(eta) =",m)
chk("mu(eta) = (861+632 eta)/(56(11+8 eta))",sp.simplify(m-(861+632*eta)/(56*(11+8*eta)))==0)
lo=(R(163,1890)-R(4,35)*R(2,3)-R(7,5)*R(1,108)+R(1,270)+N/3); e4=1-lo/(2*N)
chk("eta <= 119/144",e4==R(119,144)); chk("mu <= 3557/2536",m.subs(eta,e4)==R(3557,2536))
print("ALL PASS" if ok else "SOME FAILED")
