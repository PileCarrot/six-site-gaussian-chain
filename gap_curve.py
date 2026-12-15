"""Enclosures for the six-site threshold and its derivatives.

All rotations r and minimum gaps h are fractions of a period, in H units.
Derivatives refer to x=(2*pi*h)**2, angle t=2*pi*r and nome q.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
import gap_cover as g
from gap_cover import (H, S, P, PI, Q0, QH, R, MAX, J, tail, cr, eta,
                       square, ceildiv, mul, plus, times, power, calculate, coeffs)
from chains_check import qinterval

class I:
    """A closed interval in units of 1/S."""
    __slots__=('v',)
    def __init__(self,v):
        self.v=v if isinstance(v,tuple) else (v*S,v*S)
        assert self.v[0]<=self.v[1]
    def __neg__(self):return I((-self.v[1],-self.v[0]))
    def __add__(self,y):
        if not isinstance(y,I): y=I(y)
        return I(plus(self.v,y.v))
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        return I(mul(self.v,y.v)) if isinstance(y,I) else I(times(y,self.v))
    __rmul__=__mul__
    def __truediv__(self,y):
        if isinstance(y,int) and y>0:
            return I((self.v[0]//y,ceildiv(self.v[1],y)))
        if not isinstance(y,I): y=I(y)
        a,b=y.v
        assert a*b>0
        return self*I((S*S//b,ceildiv(S*S,a)))
    def sq(self):return I(square(self.v))
    def contains_zero(self):return self.v[0]<=0<=self.v[1]
    def inside(self,l,u):return F(l)*S<self.v[0] and self.v[1]<F(u)*S
    def above(self,l):return self.v[0]>F(l)*S
    def below(self,u):return self.v[1]<F(u)*S
    def __repr__(self):return '[%.12g, %.12g]'%(self.v[0]/S,self.v[1]/S)

PII=I((PI*S//P,ceildiv((PI+1)*S,P)))
# Up to two derivatives. Scale n^4 covers n^2 and n^3 factors as well.
assert F(11,10)**4*R**21<F(1,2)
assert 2*36*10**4*R**97 < F(1,10**12)
rem=I((-S//10**12,S//10**12))
small=I((-tail,tail))

@lru_cache(8192)
def sinc_bounds(h,n):
    # sinc(z) and integral_0^1 u^2 sinc(z*u) du, z=2*pi*n*h.
    # Both decreasing up to 4. Alternating series through k=12 and 13.
    assert 0<=h<=MAX and 2*n*h*(PI+1)<=4*H*P
    v=(n*I(eta(h,h))).sq()
    a=b=I(0)
    p=I(1)
    for k in range(14):
        f=p/factorial(2*k+1)
        if k==13:
            return I(((a+f).v[0],a.v[1])),I(((b+f/(2*k+3)).v[0],b.v[1]))
        a=a+f
        b=b+f/(2*k+3)
        p=-p*v

@lru_cache(12000)
def profile(l,u,n):
    sl,cl=sinc_bounds(l,n)
    su,cu=sinc_bounds(u,n)
    return (2*I(cr(n*l,n*u))-1,
            -n*n*I((su.v[0],sl.v[1])),
            n**4*I((cu.v[0],cl.v[1]))/2)

@lru_cache(8192)
def wts(ql,qu,n):
    p=n*n-1
    w=I(power((ql,qu),n))
    if n==1:return w,I(0),I(0)
    q=I((ql,qu))
    return w,p*w/q,p*(p-1)*w/q.sq()

def evaluate(l,u,ql,qu,a,b):
    """All partials of D=Q(B)-Q(A) up to order two."""
    assert 0<=l<=u<=MAX and g.QC<=ql<=qu<=QH
    d=dt=small
    dx=dq=dtt=dxt=dqt=dxx=dxq=dqq=rem
    for n in J:
        w,wq,wqq=wts(ql,qu,n)
        A,Ax,Axx=profile(l,u,n)
        C=I(cr(n*a,n*b)); Sn=I(cr(n*a-H//4,n*b-H//4))
        B=A+(-1)**n-2*C
        Bt=2*n*Sn
        z=4*(n%2)
        t=B-z*A
        f=(B.sq()-z*A.sq())/2
        d=d+w*f; dt=dt+w*B*Bt; dx=dx+w*t*Ax; dq=dq+wq*f
        dtt=dtt+w*(Bt.sq()+B*(2*n*n)*C)
        dxt=dxt+w*Ax*Bt; dqt=dqt+wq*B*Bt
        dxx=dxx+w*((1-z)*Ax.sq()+t*Axx)
        dxq=dxq+wq*t*Ax; dqq=dqq+wqq*f
    return d,dt,dx,dq,dtt,dxt,dqt,dxx,dxq,dqq

def derive(jet,q,s):
    _,_,dx,dq,dtt,dxt,dqt,dxx,dxq,dqq=jet
    assert dq.above(0) and dtt.below(0)
    qp=-dx/dq
    tp=-(dxt+dqt*qp)/dtt
    qpp=-(dxx+2*dxq*qp+dqq*qp.sq()-(dxt+dqt*qp).sq()/dtt)/dq
    factor=s.sq()/(PII.sq()*q)
    sp=factor*qp
    spp=factor*(qpp+(2*s/PII.sq()-1)*qp.sq()/q)
    return sp,spp,tp

def evaluate_c(l,u,ql,qu,a,b):
    """C = 411. Return score, angular derivative, derivative in eta, q, angle twice."""
    d=dt=small
    de=dq=dtt=rem
    for n in J:
        w,wq,_=wts(ql,qu,n)
        sn=I(cr(n*l-H//4,n*u-H//4))
        cn=I(cr(n*l,n*u))
        sn2=I(cr(n*l//2-H//4,ceildiv(n*u,2)-H//4))
        cn2=I(cr(n*l//2,ceildiv(n*u,2)))
        ct=I(cr(n*a,n*b))
        st=I(cr(n*a-H//4,n*b-H//4))
        an=2*cn-1
        v=2*st-4*cn*sn2
        vt=2*n*ct
        ve=4*n*sn*sn2-2*n*cn*cn2
        z=4*(n%2)
        f=(v.sq()-z*an.sq())/2
        d=d+w*f; dt=dt+w*v*vt
        de=de+w*(v*ve+z*an*(2*n*sn))
        dq=dq+wq*f
        dtt=dtt+w*(vt.sq()-v*(2*n*n)*st)
    return d,dt,de,dq,dtt

def partition(a,b,n):
    for i in range(n):
        yield a+(b-a)*i//n,a+(b-a)*(i+1)//n

def curvature(label,pos,l,u,ql,qu):
    word=tuple(map(int,label))
    phase=[(sum(word[:k])%2)*H//2-(H//4 if word[k]%2==0 else 0) for k in range(len(word))]
    ans=[]
    for i,j in g.combinations(range(len(word)),2):
        w=coeffs(word[i],word[j],l,u,ql,qu)[0]
        low=pos[j][0]-pos[i][1]
        high=pos[j][1]-pos[i][0]
        ans.append(calculate(w,low,high,phase[j]-phase[i]+H//2)[3]+tail)
    if label=='411': return -max(ans)
    a,b,c,d,e,f=ans
    k=-max(a,c);m=-max(d,f)
    if min(k,m)<=0:return min(k,m)
    return min(2*k*m//(k+m)-b,(k+m)//2-e,k,m)

def neighborhood(label,pos,l,u,ql,qu):
    ev=evaluate if label=='3111' else evaluate_c
    i,j=pos[1]
    lt=ev(l,u,ql,qu,i,i)[1]
    rt=ev(l,u,ql,qu,j,j)[1]
    return (curvature(label,pos,l,u,ql,qu),lt.v[0],-rt.v[1])

def evaluate_d(l,u,ql,qu):
    """D = 51. Difference from A, derivatives in eta and q."""
    score=small
    de=dq=rem
    for n in J:
        w,wq,_=wts(ql,qu,n)
        c=I(cr(n*l,n*u)); s=I(cr(n*l-H//4,n*u-H//4))
        c2=I(cr(2*n*l,2*n*u)); s2=I(cr(2*n*l-H//4,2*n*u-H//4))
        a=2*c-1
        v=1-2*c+2*c2-(-1)**n
        ve=2*n*s-4*n*s2
        z=4*(n%2)
        f=(v.sq()-z*a.sq())/2
        score=score+w*f
        dq=dq+wq*f
        de=de+w*(v*ve+z*a*(2*n*s))
    return score,de,dq

def enclosure(ev,pos,l,u,ql,qu,steps=10):
    """Enclose a family of stationary angles by signed derivative tests."""
    left,right=pos[1]
    a,b=left,right
    for _ in range(steps):
        m=(a+b)//2
        dt=ev(l,u,ql,qu,m,m)[1]
        if dt.above(0): a=m
        else: b=m
    lower=a
    a,b=left,right
    for _ in range(steps):
        m=(a+b)//2
        dt=ev(l,u,ql,qu,m,m)[1]
        if dt.below(0): b=m
        else: a=m
    assert lower<=b
    return lower,b

def guard(l,u,ql,qu,mode):
    if mode=='d':
        sc,_,dq=evaluate_d(l,u,ql,qu)
        return None if dq.above(0) else 'D low'
    main=mode!='c'
    alt=mode!='b'
    if main:
        pos=g.BOX if u<=g.LIMIT else g.REGIONS['3111']
        if min(neighborhood('3111',pos,l,u,ql,qu))<=0:return 'B geometry'
        a,b=pos[1]
        _,_,dx,dq,dtt,*_=evaluate(l,u,ql,qu,a,b)
        if not (dtt.below('-1/2') and dx.above(0) and dq.above(0)):
            a,b=enclosure(evaluate,pos,l,u,ql,qu,5)
            _,_,dx,dq,*_=evaluate(l,u,ql,qu,a,b)
            if not (dx.above(0) and dq.above(0)):return 'B slopes'
    if alt:
        pos=g.REGIONS['411']
        if min(neighborhood('411',pos,l,u,ql,qu))<=0:return 'C geometry'
        a,b=pos[1]
        _,_,ce,cq,*_=evaluate_c(l,u,ql,qu,a,b)
        if not (ce.above(0) and cq.above(0) and (not main or
                ((dq-cq).above(0) and (ce-2*I(eta(l,u))*dx).above(0)))):
            a,b=enclosure(evaluate_c,pos,l,u,ql,qu,6)
            _,_,ce,cq,*_=evaluate_c(l,u,ql,qu,a,b)
            if not ce.above(0) or not cq.above(0):return 'C slopes'
            if main:
                a,b=enclosure(evaluate,g.REGIONS['3111'],l,u,ql,qu,6)
                _,_,dx,dq,*_=evaluate(l,u,ql,qu,a,b)
                if not (dq-cq).above(0):return 'q order'
                if not (ce-2*I(eta(l,u))*dx).above(0):return 'gap order'
        _,de,dq_d=evaluate_d(l,u,ql,qu)
        if not dq_d.above(0) or not de.above(0):return 'D slopes'
        if not ((cq-dq_d).above(0) and (ce-de).above(0) and (de*cq-ce*dq_d).above(0)):
            return 'DC order'
    return None

def verify_rates():
    for cfg in [(g.LIMIT,g.MAX,g.QL,g.QC,'d'),(0,g.LIMIT,Q0,QH,'b'),(g.LIMIT,g.MAX,g.QC,Q0,'c'),
                (g.LIMIT,g.MAX,Q0,QH,'bc')]:
        l,u,ql,qu,mode=cfg
        stack=[(l,u,ql,qu)]
        nodes=0
        while stack:
            l,u,ql,qu=stack.pop()
            nodes+=1
            failure=guard(l,u,ql,qu,mode)
            if failure:
                assert nodes<20000 and u-l>10**9,(mode,l/H,u/H,ql/S,qu/S,failure)
                if (u-l)*S>(qu-ql)*H:
                    m=(l+u)//2
                    stack.extend([(l,m,ql,qu),(m,u,ql,qu)])
                else:
                    m=(ql+qu)//2
                    stack.extend([(l,u,ql,m),(l,u,m,qu)])
        print('Derivative order and geometry:',mode,nodes,'nodes')

def face_checks():
    # All inequalities in this routine are strict, with outward rounding.
    e=I(eta(0,g.CUT))
    rest=16*R**15+9*25*R**24/(1-F(36,25)*R**11)
    assert rest<F('0.026')
    A=g.amplitudes(3,0,g.CUT)
    assert I(A[0][0]).sq().above('.93') and I(A[2][0]).sq().above('.46')
    assert 6*R**5<1
    assert F('.93')*(1-4*R**3+9*F('.46')*R**8)-rest>F('.037')
    # Sum the first four terms and bound the rest geometrically.
    M=sum(n**4*R**(n*n-1) for n in range(1,5))+5**4*R**24/(1-F(6,5)**4*R**11)
    assert M<8 and e.sq().below('.036')
    assert F(9,2)*8*F('.036') < 2-F('.036')/6
    # Middle/upper floors for 33. Bound mode 2 from above and discard mode 3.
    for l,u in partition(g.CUT,g.MAX,30):
        aa=g.amplitudes(3,l,u)
        assert F(square(aa[0][0])[0],S)-4*R**3*F(square(aa[1][0])[1],S)-rest>F('.09')
    # Upper floors for 51. The n>=4 tail uses |b_n|<=5.
    t=5*16*R**15/(1-F(25,16)*R**9)
    for l,u in partition(g.LIMIT,g.MAX,20):
        bb=g.amplitudes(5,l,u)
        assert (F(bb[0][0][0],S)-4*R**3*max(0,F(bb[1][0][1],S))
                -9*R**8*max(0,-F(bb[2][0][0],S))-t)>F('.1')
    print('Analytic face bounds passed.')

def fixed(h,s):
    """Enclose B, C, D advantages at an exact input, in that order."""
    q=s if isinstance(s,tuple) else qinterval(F(s))
    evs=[]
    if q[0]>=Q0:
        pos=g.BOX if h<g.LIMIT else g.REGIONS['3111']
        a,b=enclosure(evaluate,pos,h,h,*q,46)
        evs.append(evaluate(h,h,*q,a,b)[0])
    else:evs.append(None)
    if h>=g.LIMIT and q[0]>=g.QC:
        a,b=enclosure(evaluate_c,g.REGIONS['411'],h,h,*q,46)
        evs.append(evaluate_c(h,h,*q,a,b)[0])
    else:evs.append(None)
    evs.append(evaluate_d(h,h,*q)[0] if h>=g.LIMIT else None)
    return evs

def proof_signs():
    assert g.QL<qinterval(F(9))[0] and qinterval(F(22))[1]<QH
    assert qinterval(F(9))[1]<g.QC<Q0<F('0.625')*S<qinterval(F(22))[0]
    # At the common floor the two B neighborhoods select the same branch.
    for ql,qu in partition(Q0,QH,16):
        for r,sign in [(240,1),(249,-1)]:
            a=r*H//1000
            assert (sign*evaluate(g.LIMIT,g.LIMIT,ql,qu,a,a)[1]).above(0)
    assert fixed(0,22)[0].above(0)
    b,c,d=fixed(g.MAX,22)
    assert (b-c).above(0) and (c-d).above(0)
    assert fixed(g.LIMIT,22)[1].above(0)
    assert fixed(g.MAX,(Q0,Q0))[0].below(0)
    assert fixed(g.MAX,(g.QC,g.QC))[1].below(0)
    # D(q(9)) below A for all high gaps.
    for l,u in partition(g.LIMIT,MAX,10):
        assert evaluate_d(l,u,*qinterval(F(9)))[0].below(0)
    b,c,d=fixed(5731*H//100000,(625*S//1000,625*S//1000))
    assert (c-b).above(0) and (c-d).above(0)
    print('End signs and crossover order passed.')
    for tag,gap,width,which,first,second in [
        ('ABC low', '0.05627897709','20.9905989980',0,1,-1),
        ('ABC high','0.05627897710','20.9905989974',0,-1,1),
        ('ACD low', '0.05731881695','20.8534073390',2,-1,1),
        ('ACD high','0.05731881696','20.8534073365',2,1,-1)]:
        hs=F(gap)*H
        assert hs.denominator==1
        vals=fixed(int(hs),width)
        print(tag,gap,width,*(v.v for v in vals))
        assert (vals[which]*first).above(0) and (vals[1]*second).above(0)

def small_gap():
    """Expansion of the A/B crossing, continued to h = 0."""
    sl,su=F('21.77084992582'),F('21.77084992584')
    assert fixed(0,sl)[0].below(0) and fixed(0,su)[0].above(0)
    q=qinterval(sl)[0],qinterval(su)[1]
    jet=evaluate(0,0,*q,H//4,H//4)
    sp,spp,_=derive(jet,I(q),I((int(sl*S),int(su*S))))
    c2,c4=sp*4*PII.sq(),spp*8*PII.sq().sq()
    assert c2.inside('-282.104509','-282.104508')
    assert c4.inside('21123.38042','21123.38044')
    print('Small-gap coefficients, in 1/S units:',c2.v,c4.v)


if __name__=='__main__':
    face_checks()
    verify_rates()
    proof_signs()
    small_gap()
    print('Curve checks passed.')
