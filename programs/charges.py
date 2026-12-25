"""Charges at which the static hole has a regular static perturbation of degree l (floating point, no proof).  Method: shooting in the tortoise coordinate from r_c;
the flux f u'/h^2 at r_h vanishes if and only if the solution is regular at both horizons.  Every change of its sign on a grid of 700 charges between 0.3 and 0.9995 Q_ext is printed.
"charges.py full" makes the whole table (ten minutes or more), without argument a part of it."""
import sys
import numpy as np
def phi1(n,l,rho,X,steps=6000):
    N=n-1; m=(l-1)*(l+n); k2=l*(l+N); rc=1/rho; sc=rho**N; l0=(1-sc)/(rc*rc-sc); a=N/(n+1); qe=(a-l0)/(a-l0*sc); q=X*X*qe; la=l0*(1-q*sc); x=1-la+q
    A=((n+1)*x+np.sqrt(((n+1)*x)**2+16*m*q))/2
    F=lambda r:1-la*r*r-x*r**-N+q*r**(-2.*N); fp=lambda r:-2*la*r+N*x*r**(-N-1.)-2*N*q*r**(-2.*N-1)
    H=lambda r:(m+n*A*r**-N/2)*r**(n/2-1)/m; U=lambda r:k2*(2*m-(n-2)*A*r**-N)/(2*(m+n*A*r**-N/2))
    e=1e-7; r=rc*(1-e)*np.ones_like(X); kc=-fp(rc*np.ones_like(X)); kh=fp(np.ones_like(X)); u=np.ones_like(X); p=np.zeros_like(X)
    # time variable y in [0,1]: r* runs over a length ~ 17/kc+17/kh+4; step proportional
    T=16/kc+18/kh+6*rc; h=-T/steps
    def rhs(r,u,p): f=np.maximum(F(r),0); return f, p*H(r)**2, f*U(r)*u/(r*r*H(r)**2)
    for _ in range(steps):
        a1=rhs(r,u,p); a2=rhs(r+h/2*a1[0],u+h/2*a1[1],p+h/2*a1[2]); a3=rhs(r+h/2*a2[0],u+h/2*a2[1],p+h/2*a2[2]); a4=rhs(r+h*a3[0],u+h*a3[1],p+h*a3[2])
        r=np.maximum(r+h/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0]),1.); u=u+h/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1]); p=p+h/6*(a1[2]+2*a2[2]+2*a3[2]+a4[2])
    return p
def crit(n,l,rho):
    X=np.linspace(.3,.9995,700); p=phi1(n,l,rho,X); i=np.where((p[:-1]<0)!=(p[1:]<0))[0]
    return [round(float(X[j]-p[j]*(X[j+1]-X[j])/(p[j+1]-p[j])),5) for j in i]
if __name__=='__main__':
    full='full' in sys.argv; bad=0
    for n,rho,a,b in ((7,.8,.7871,.8036),(5,.6,.9800,.9816),(9,.5,.8944,.9026)):
        c=crit(n,2,rho); ok=len(c)>0 and a<=c[0]<=b; bad+=not ok; print(f'control D={n+2} rho={rho}: {c}, published interval {a}-{b}','ok' if ok else 'FAIL',flush=True)
    for n in ((6,7,8,9,10,12) if full else (6,12)):
        for rho in ((.3,.5,.7,.85,.95) if full else (.5,.95)):
            t={l:crit(n,l,rho) for l in range(2,min(n-1,7) if full else 5)}; ok=len(t[2])>=1 and all(c>t[2][0] for l in t for c in t[l] if l>2); bad+=not ok   # l=2 comes first
            print(f'D={n+2} rho={rho}',t,'ok' if ok else 'FAIL',flush=True)
    print('RESULT charges','PASSED' if bad==0 else f'{bad} FAILED'); sys.exit(bad>0)
