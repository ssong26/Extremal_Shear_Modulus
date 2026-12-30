"""Floating-point test (not a proof): does inserting partially flattened materials beat the infinite-hierarchy construction?
States: S = s I for the core C(s); killed material K(s) with S = s (I - n n); trial insert B with S = diag(s,s,z), 0<z<s.
Prints gain(B) - gain(K(s)) per unit change of tr S.  Negative = worse than the construction.   Usage: python3 insertion_test.py
"""
import numpy as np
from scipy.interpolate import CubicSpline
s2=2**.5
C1=np.zeros((6,6)); C1[:3,:3]=1/3+2*np.eye(3); C1[3:,3:]=2*np.eye(3)
C1[:3,:3]=np.ones((3,3))/3+2*np.eye(3)            # 3K=3, 2mu=2
C2=2*C1; e=np.eye(3)
def Nm(n):
    a,b,c=n
    return np.array([[a,0,0,0,c/s2,b/s2],[0,b,0,c/s2,0,a/s2],[0,0,c,b/s2,a/s2,0]])   # Mandel 11 22 33 23 13 12
def lay(A,B,f,n):
    N=Nm(n); D=A-B
    return f*A+(1-f)*B-f*(1-f)*D@N.T@np.linalg.solve(N@((1-f)*A+f*B)@N.T,N@D)
def ins(A,C,n):
    N=Nm(n); D=A-C
    return D-D@N.T@np.linalg.solve(N@A@N.T,N@D)
def rot6(Q):
    M=np.zeros((6,6))
    for b,(k,l) in enumerate([(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)]):
        E=np.zeros((3,3))
        if k==l: E[k,k]=1
        else: E[k,l]=E[l,k]=1/s2
        t=Q@E@Q.T
        M[:,b]=[t[0,0],t[1,1],t[2,2],s2*t[1,2],s2*t[0,2],s2*t[0,1]]
    return M
def Ls(s,p): return lay(C2,C1,1-s,p)
Rz=[rot6(np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]])) for t in np.pi*np.arange(5)/5]
def rk(f,x0,x1,Y,n,store=None):
    h=(x1-x0)/n; x=x0
    for _ in range(n):
        a=f(x,Y); b=f(x+h/2,Y+h/2*a); c=f(x+h/2,Y+h/2*b); d=f(x+h,Y+h*c)
        Y=Y+h/6*(a+2*b+2*c+d); x+=h
        if store is not None: store.append((x,Y))
    return Y
def spl(st): return CubicSpline(np.array([a for a,_ in st])[::-1],np.array([b for _,b in st])[::-1])
def dK(s,K):
    A=ins(Ls(s,e[1]),K,e[0])
    return -(2/s)*sum(r@A@r.T for r in Rz)/5
st=[(.5,C1)]; rk(dK,.5,.05,C1.copy(),400,st); Ki=spl(st)
J=np.zeros((6,6)); J[:3,:3]=1/3; Dv=np.eye(6)-J
iso=lambda M:np.sum(M*J)*J+np.sum(M*Dv)/5*Dv
st=[(1/3,C1)]; rk(lambda s,C:-(3/s)*iso(ins(Ki(s),C,e[2])),1/3,1/6,C1.copy(),200,st); Ci=spl(st)
print("mu of the construction",np.sum(Ci(1/6)*Dv)/10)
def Kell(y1,y2):
    if y1==y2: return Ki(y1)
    return lay(Ls(y1,e[0]),Ki(y1),1-y2/y1,e[1]) if y1>y2 else lay(Ls(y2,e[1]),Ki(y2),1-y1/y2,e[0])
rQ=rot6(np.array([[0,0,1.],[1,0,0],[0,1,0]]))
def path(s0,s,z,n=60):
    def f(t,C):
        x=s0+(s-s0)*t; zz=s0+(z-s0)*t
        A=ins(rQ@Kell(x,zz)@rQ.T,C,e[0]); A=sum(r@A@r.T for r in Rz)/5
        return 2*(s0-s)/x*A+(s0-z)/zz*ins(Ki(x),C,e[2])
    return rk(f,0,1,Ci(s0),n)
def chk(B,S): return abs(B@np.r_[1+9/7*S,0,0,0]-np.r_[(6-18/7*S.sum())+18/7*S,0,0,0]).max()
print("residual of (5.1)",chk(path(.3,.22,.1),np.array([.22,.22,.1])))
G=lambda B,s,t:np.sum(ins(B,Ci(s),e[2])*Dv)/t
worst=-9
for s in (.3,.25,.2,.17):
    g0=G(Ki(s),s,s)
    for s0 in (s,s+.02,s+.05,1/3):
        if s0>1/3+1e-9: continue
        r=[G(path(s0,s,z),s,s-z)-g0 for z in (.15*s,.4*s,.7*s,.9*s)]
        worst=max(worst,max(r)); print("s=%.2f s0=%.3f"%(s,s0),np.round(r,6))
print("largest difference",worst)
