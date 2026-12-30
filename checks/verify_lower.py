"""Exact checks for the lower bound (Section 5 and Appendix A). Needs sympy.
1. Rederives the scalar layering equations from 6x6 tensors and the layering formula I(A,C,n).
2. Checks the closed forms of p and h.
3. Checks, in rational arithmetic, that the polynomials G and C of Appendix A are strict subsolutions."""
import sympy as sp
from fractions import Fraction as Q
from math import comb
s,p,g,h,c,x,t=sp.symbols('s p g h c x t'); R=sp.Rational; ok=True
def chk(name,v):
    global ok; v=bool(v); ok&=v; print("PASS" if v else "FAIL",name,flush=True)
pairs=[(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]          # orthonormal basis of Sym(3)
B=[sp.Matrix(3,3,lambda i,j:(1 if a==b else 1/sp.sqrt(2)) if (i,j) in((a,b),(b,a)) else 0) for a,b in pairs]
vec=lambda E:sp.Matrix([sum(E[i,j]*b[i,j] for i in range(3) for j in range(3)) for b in B])
J=vec(sp.eye(3))*vec(sp.eye(3)).T/3; Id=sp.eye(6)
def N(n): return sp.Matrix.hstack(*[vec((sp.eye(3)[:,k]*n.T+n*sp.eye(3)[:,k].T)/2) for k in range(3)])   # v -> sym(v n)
def layer(A,C,n):                                    # derivative of the laminate at zero fraction of A
    D=A-C; M=N(n); return (D-D*M*(M.T*A*M).inv()*M.T*D).applyfunc(sp.simplify)
C1=3*J+2*(Id-J); C2=6*J+4*(Id-J); S=lambda E:(E.applyfunc(sp.simplify)==sp.zeros(*E.shape))
e=[sp.eye(3)[:,k] for k in range(3)]
M=N(e[1]); LamA=((1-s)*C1+s*C2); D=C1-C2             # L_p(s), p=e2: soft fraction s, hard 1-s, exact laminate formula
L=(s*C1+(1-s)*C2-s*(1-s)*D*M*(M.T*LamA*M).inv()*M.T*D).applyfunc(sp.simplify)
rule=lambda C,X:S(C*vec(sp.eye(3)+R(9,7)*X)-vec((6-R(18,7)*X.trace())*sp.eye(3)+R(18,7)*X))
chk("state rule for L_p(s)",rule(L,s*sp.diag(0,1,0)))
al=1+R(9,7)*s; q=6-R(18,7)*s-p*al; r=6-R(36,7)*s-2*al*q
K=sp.zeros(6); K[0,0]=K[1,1]=(p+g)/2; K[0,1]=K[1,0]=(p-g)/2; K[2,2]=r; K[3,3]=K[4,4]=h; K[5,5]=g
for i in (0,1): K[i,2]=K[2,i]=q
chk("state rule for K(s)",rule(K,s*sp.diag(1,1,0)))
I1=layer(L,K,e[0])
u=vec(sp.diag(1,1,0))/sp.sqrt(2); v=vec(sp.diag(1,-1,0))/sp.sqrt(2)
Fp=sp.factor((2/s)*(u.T*I1*u)[0]); Fg=sp.factor((2/s)*((v.T*I1*v)[0]+I1[5,5])/2); Fh=sp.factor((2/s)*(I1[3,3]+I1[4,4])/2)
E_=24*s**2-24*s-49
chk("equation for p",sp.simplify(Fp-7*(3*(s+1)*p**2-4*p+32*s-64)/(2*s*E_))==0)
fg=((s+1)*(12*s*s-12*s-35)*g*g-12*(4*s*s-4*s-7)*g+224-112*s)/(-2*s*E_)
chk("equation for g",sp.simplify(Fg-fg)==0)
chk("equation for h",sp.simplify(Fh-(4/(1+s)-h**2/(4-2*s))/s)==0)
P=16*(7-3*s)/(3*(7+8*s)); H=(4-2*s)/(1+s)
chk("closed form p",sp.simplify(sp.diff(P,s)+Fp.subs(p,P))==0 and P.subs(s,R(1,2))==R(8,3))
chk("closed form h",sp.simplify(sp.diff(H,s)+Fh.subs(h,H))==0 and H.subs(s,R(1,2))==2)
k3=(6-R(36,7)*s)/al; chk("bulk modulus at s=1/6 is 24/17",k3.subs(s,R(1,6))/3==R(24,17))
Kx=K.subs({p:P,h:H}).applyfunc(sp.cancel); I2=layer(Kx,k3*J+c*(Id-J),e[2])
Fc=sp.simplify((3/s)*(I2.trace()-(J*I2).trace())/5)
Dd=54*s*s-6*s-49
fc=(3*(54*s**3+56*s*s-64*s-63)/((s-2)*Dd)*c*c+3*(18*s*s-6*s-7)/Dd*c+6*g-36*(s-1)*(3*s-7)/Dd)/(5*s)
chk("equation for c",sp.simplify(Fc-fc)==0)
G=[2,'2.399999','1.919997','1.448747','1.179024','0.95525','1.694765','-3.673426','17.656051','-31.900221','30.576448']
Cc=[2,'4.033306','3.99374','3.556757','3.787429','4.430444','5.068433','3.763101','31.727498']
Gx=sum(R(a)*x**i for i,a in enumerate(G)); Ct=sum(R(a)*t**i for i,a in enumerate(Cc))
def positive(expr,z,b,depth=20):                     # polynomial > 0 on [0,b]: Bernstein coefficients with bisection
    co=[Q(int(w.p),int(w.q))*b**i for i,w in enumerate(sp.Poly(expr,z).all_coeffs()[::-1])]; n=len(co)-1
    st=[([sum(Q(comb(i,j),comb(n,j))*co[j] for j in range(i+1)) for i in range(n+1)],depth)]
    while st:
        B_,d=st.pop()
        if min(B_)>0: continue
        if d==0 or B_[0]<=0 or B_[-1]<=0: return False
        l,rr,cur=[],[],B_
        while cur: l.append(cur[0]); rr.append(cur[-1]); cur=[(a+b_)/2 for a,b_ in zip(cur,cur[1:])]
        st+=[(l,d-1),(rr[::-1],d-1)]
    return True
def rat_positive(ex,z,b):
    n,d=sp.fraction(sp.together(ex)); n,d=sp.expand(n),sp.expand(d)
    if d.subs(z,R(1,1000))<0: n,d=-n,-d
    return positive(d,z,b) and positive(n,z,b)
chk("G' < F_g(s,G), x=1/2-s in [0,1/3]",rat_positive(fg.subs({s:R(1,2)-x,g:Gx},simultaneous=True)-sp.diff(Gx,x),x,Q(1,3)))
chk("C' < F_c(s,G,C), t=1/3-s in [0,1/6]",rat_positive(fc.subs({s:R(1,3)-t,g:Gx.subs(x,R(1,6)+t),c:Ct},simultaneous=True)-sp.diff(Ct,t),t,Q(1,6)))
val=Ct.subs(t,R(1,6))/2; chk("C(1/6)/2 > 1.4016272",val>R(14016272,10**7))
print("ALL PASS" if ok else "NOT CERTIFIED","  M >=",sp.N(val,14))
