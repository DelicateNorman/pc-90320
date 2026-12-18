"""PC-90320. Exact rational certificate followed by independent numerical checks."""
from fractions import Fraction as R
import math
from mpmath import mp
import numpy as np
from scipy.integrate import quad


def exp_neg_bounds(x,n=600):
    # e^x >= partial sum; subsequent term ratios <= x/(n+2).
    assert 0 < x < n+2
    term=total=R(1)
    for i in range(1,n+1):
        term*=x/i
        total+=term
    tail=term*x/(n+1)/(1-x/(n+2))
    return 1/(total+tail),1/total


def exact():
    k=20
    N=10**70
    s=R(1,k**4)
    A=N+R(1,2)-s
    assert A>N and N+R(1,2)>1/(4*s)
    lo,hi=R(9,25),R(1,2)
    e_inv_low,e_inv_high=exp_neg_bounds(R(1))
    assert lo<e_inv_low<e_inv_high<hi
    assert (1/e_inv_low+e_inv_high)/2<2
    assert 2*lo/k==R(9,250) and 2*hi/k<k/2
    assert k*k/(8*lo)+(1+2*hi)/k**2==R(1250,9)+R(1,200)
    assert 1+2*A*k**2>100  # exp(2Ak²)>100
    assert k*k*lo*A/(A+hi)>R(14399,100)
    assert (1+2*hi)/(2*lo)<4
    E=R(9,250)*R(99,100)**2/8*exp_neg_bounds(R(1250,9)+R(1,200))[0]
    B=exp_neg_bounds(R(14399,100))[1]/2
    deficit=R(4,N)
    floor=E-B-deficit
    assert floor>R(5,10**64)
    assert floor<R(7,10**64)  # do not round this particular certificate up
    print("Exact rational checks passed. Directed bounds in units 1e-67:")
    print("environment lower (down):",math.floor(E*10**67))
    print("receiver upper (up):",math.ceil(B*10**67))
    print("gain lower after energy penalty (down):",math.floor(floor*10**67))


def high_precision():
    # Independent entropy calculation from the exact thermal symplectic values.
    mp.dps=180
    xi=mp.mpf(9)/25
    k=mp.mpf(20)
    N=mp.mpf(10)**70
    s=k**-4
    A=N+mp.mpf('.5')-s
    w=2*xi/k
    g=lambda x: ((1+x)*mp.log1p(x)-x*mp.log(x))/mp.log(2)
    Delta=mp.sqrt((1+xi)**2+4*N*xi)
    u,v=((Delta-1+l*xi)/2 for l in [1,-1])
    gap=mp.log(1/(mp.e*xi),2)-(g(N+xi)-g(u)-g(v))
    assert 0<gap<4/N
    # Integrate the two environment port probabilities in the original
    # displaced coordinates, without using the cosh lower estimate.
    normal=lambda y:mp.exp(-y*y/(2*xi))/mp.sqrt(2*mp.pi*xi)
    vis=mp.exp(-s*k*k/2)*(-mp.expm1(-2*A*k*k))/2
    def integrand(y,d):
        f=normal(y-k/2)
        t=normal(y+k/2)
        return (f+t)/2+d*vis*mp.sqrt(f*t)
    plus,minus=[mp.quad(lambda y:integrand(y,d),[-w,w]) for d in (1,-1)]
    out=1-plus-minus
    assert 0<minus<plus<out<1
    env=sum(p*mp.log(2*p/(plus+minus),2) for p in (plus,minus))
    rec=mp.exp(-k*k*A*xi/(A+xi))/2
    assert env-rec-gap>mp.mpf('5e-64')
    print("180-digit cross-check at xi=9/25")
    for name,x in zip(("thermal gap","port information","receiver upper","gain lower"),
                      (gap,env,rec,env-rec-gap)):
        print(name,mp.nstr(x,16))


def finite():
    # Direct shifted wavefunctions and Fourier signs, moderate parameters.
    k,s,A,xi=1.9,.31,1.4,.39
    w=2*xi/k
    assert w<k/2
    normal=lambda x,v: np.exp(-x*x/(2*v))/np.sqrt(2*np.pi*v)
    def integ(f):
        return quad(f,-12,12,epsabs=1e-12)[0]
    tests=bad=0
    for q,r,x,v in [(.65,.27,.4,-.11),(-.45,.82,-.25,.21),(1.,-.7,1.5,.33)]:
        def vec(t,l):
            return np.exp(1j*((v+l*k/2)*(t-x/2)+r*(t-x-q/2)))*np.sqrt(
                normal(t-x-q,s)*normal(v+l*k/2,xi))
        def port(sign):
            return integ(lambda t:abs(vec(t,-1)-1j*np.exp(sign*1j*k*x/2)*vec(t,1))**2/2)
        target=(normal(v-k/2,xi)+normal(v+k/2,xi))/2+np.sqrt(
            normal(v-k/2,xi)*normal(v+k/2,xi))*np.sin(k*q)*np.exp(-s*k*k/2)
        assert abs(port(-1)-target)<1e-10
        bad+=int(abs(port(1)-target)>1e-4)
        tests+=1
    assert bad==tests
    for b in (1,-1):
        f=lambda q:normal(q,A)*(1+b*np.sin(k*q))
        assert abs(integ(f)-1)<1e-10 and abs(integ(lambda q:q*q*f(q))-A)<1e-10
        assert abs(integ(lambda q:f(q)*np.sin(k*q))-b*(1-np.exp(-2*A*k*k))/2)<1e-10

        for u in (-2.,-.6,0.,.9,1.2):
            direct=integ(lambda q:f(q)*normal(u-q,xi))
            expect=normal(u,A+xi)*(1+b*np.sin(k*A*u/(A+xi))*np.exp(-.5*k*k*A*xi/(A+xi)))
            assert abs(direct-expect)<1e-10
    print("Direct wavefunction port tests:",tests,"wrong phase rejected:",bad)
    print("Both sign branches: normalization, second moment, sine bias, 10 receiver convolutions pass")


if __name__=="__main__":
    exact()
    high_precision()
    finite()
