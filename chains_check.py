"""Outward-rounded integer certificate for the six-site Gaussian chain.
Python 3.10+; only the standard library is used. Do not run with -O.
"""
from functools import lru_cache
from itertools import combinations
from time import perf_counter
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
S=10**22                    # unit for values and q
H=10**18                    # unit for circle positions
h=H//1000
P=10**40
PI=31415926535897932384626433832795028841971
J=range(1,10)
tail=S//10**14
R=F(16,25)
assert 2*36*100*R**99 < F(tail,S)
assert F(121,100)*R**21 < F(1,2)
def atan_bounds(d):
    x=sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(40))
    return x,x+F(1,81*d**81)
l,u=atan_bounds(5)
v,w=atan_bounds(239)
assert F(PI,P)<16*l-4*w<16*u-4*v<F(PI+1,P)
def ceildiv(a,b): return -((-a)//b)
@lru_cache(200000)
def co(x):
    # cos(2*pi*x/H) in S units. Reduce to [0,pi/2].
    x=abs((x+H//2)%H-H//2)
    if x>H//4: return -co(H//2-x)
    if x==0: return S
    z=2*PI*x//H
    z2=z*z//P
    a=c=P
    for k in range(2,46,2):
        a=-(a*z2//(P*k*(k-1)))
        c+=a
    return c//(P//S)
# z/P error < 2/P, z2/P error < 8/P. Each term has abs value < 2,
# propagated term errors < 20/P (recurrence ratio < .21 from k=4).
# The sum of rounding errors is < 500/P. Remainder < 1.58^46/46!.
# Final flooring costs < 1/S. Use +/-2 units for each cosine.
def cr(a,b):
    assert a<=b
    x,y=co(a),co(b)
    low= -S if (a+H//2-1)//H < (b+H//2)//H else min(x,y)-2
    high= S if (a-1)//H < b//H else max(x,y)+2
    return low,high
def amp(b,n):
    # Remove the phase -i for an even block with positive starting sign.
    v=sum((-1)**k*co(n*(2*k+1-b)*h//2 + (H//4 if b%2==0 else 0))
          for k in range(b))
    assert v>2*b
    return v-2*b,v+2*b
B={(b,n):amp(b,n) for b in range(1,7) for n in J}
def power(q,n):
    p=n*n-1
    if p==0: return S,S
    return q[0]**p//S**(p-1),ceildiv(q[1]**p,S**(p-1))
@lru_cache(4096)
def weights(word,ql,qu):
    pairs=list(combinations(range(len(word)),2))
    ww=[[] for pair in pairs]
    const=0
    for n in J:
        wl,wu=power((ql,qu),n)
        aa=[B[b,n] for b in word]
        diff=sum(y*y for x,y in aa)-(4*B[3,n][0]**2 if n%2 else 0)
        const+=ceildiv(diff*(wu if diff>=0 else wl),2*S*S)
        for k,(i,j) in enumerate(pairs):
            ww[k].append((aa[i][0]*aa[j][0]*wl//(S*S),ceildiv(aa[i][1]*aa[j][1]*wu,S*S)))
    return const,tuple(tuple(x) for x in ww)
@lru_cache(12000)
def wave(a,b,t):
    return [(cr(n*a+t,n*b+t),cr(n*a+t-H//4,n*b+t-H//4)) for n in J]
@lru_cache(24000)
def pair_range(ww,a,b,t):
    # Score, first derivative (sine), negative second derivative.
    top=lo=hi=cur=0
    for n,((l,u),((cl,cu),(sl,su))) in enumerate(zip(ww,wave(a,b,t)),1):
        z=cu*(u if cu>=0 else l)
        top+=z
        cur+=n*n*z
        lo+=n*sl*(l if sl>=0 else u)
        hi+=n*su*(u if su>=0 else l)
    return ceildiv(top,S),lo//S,ceildiv(hi,S),ceildiv(cur,S)

def check(word, qlow=33*S//100, qhigh=64*S//100,cap=380000):
    word=tuple(map(int,word))
    m=len(word)
    signs=[(sum(word[:i])%2)*H//2 - (H//4 if word[i]%2==0 else 0) for i in range(m)]
    gaps=[(word[i]+word[(i+1)%m])*h//2 for i in range(m)]
    pairs=[(i,j,signs[j]-signs[i]) for i,j in combinations(range(m),2)]
    stack=[([0]*m,[0]+[H]*(m-1),qlow,qhigh)]
    count=[0]*6
    while stack:
        a,b,ql,qu=stack.pop()
        count[0]+=1
        if count[0]>cap: raise ArithmeticError((word,a,b,ql,qu,count))
        b[-1]=min(b[-1],H-gaps[-1])
        for j in range(1,m):
            a[j]=max(a[j],a[j-1]+gaps[j-1])
        for j in range(m-2,-1,-1):
            b[j]=min(b[j],b[j+1]-gaps[j])
        if any(x>y for x,y in zip(a,b)):
            count[1]+=1
            continue
        if word==(3,1,1,1) and ql>=63*S//100 and all(
            i*H//4-H//1000<=a[i]<=b[i]<=i*H//4+H//1000 for i in range(1,4)):
            count[5]+=1
            continue
        score,ws=weights(word,ql,qu)
        lo=[0]*m
        hi=[0]*m
        cur=[0]*m
        for (i,j,shift),ww in zip(pairs,ws):
            z,v,w,t=pair_range(ww,a[j]-b[i],b[j]-a[i],shift)
            score+=z
            lo[i]+=v; hi[i]+=w
            lo[j]-=w; hi[j]-=v
            cur[i]+=t; cur[j]+=t
        if score < -tail:
            count[2]+=1
        elif max(lo)>tail or min(hi)<-tail:
            count[3]+=1
        elif min(cur)<-tail:
            count[4]+=1
        else:
            d,i=max((b[i]-a[i],i) for i in range(m))
            if (qu-ql)*H>(2 if word in ((3,1,1,1),(5,1)) else 4)*d*S:
                mid=(ql+qu)//2
                assert ql<mid<qu
                stack.extend([(a[:],b[:],ql,mid),(a,b,mid,qu)])
            else:
                mid=(a[i]+b[i])//2
                assert a[i]<mid<b[i],(word,a,b,ql,qu)
                aa=a[:]; bb=b[:]
                aa[i]=mid; bb[i]=mid
                stack.extend([(a,bb,ql,qu),(aa,b,ql,qu)])
    assert count[0]==2*sum(count[1:])-1
    return count

# The remaining two block types are handled analytically.
def analytic_checks():
    # 111111: after dividing by q^8 the left tail majorant is
    # increasing, while (1+4q^3)/q^8 is decreasing.
    assert 54*R**8/(1-F(16,9)*R**7)<1+4*R**3
    # 33: lower bound on the score lost on displacing a triple.
    assert B[3,1][0]**2*10000>9999*S**2 and B[3,3][0]**2*1000>999*S**2
    assert 6*R**5<1
    rest=16*R**15+9*25*R**24/(1-F(36,25)*R**11)
    assert rest<F(26,1000)
    assert F(9999,10000)-4*R**3+9*F(999,1000)*R**8-rest>F(17,100)
    # Uniform increase of the 3111 score advantage in q.
    # n=2 projection exceeds 3.99. Bound all negative terms (odd n>=3).
    assert B[3,2][0]+3*(co(2*h)-2)>399*S//100
    assert 3*F(63,100)**2*F(399,100)**2/2-18*8*R**7/(1-2*R**7)>2
    # For the location of the maximum on the symmetric line.
    assert F(1,25000)*(1+8*R**3+27*R**8/(1-F(64,27)*R**7))<F(1,1000)
    # Enumeration independent of the search.
    def types(n):
        if n==0:
            yield ''
        for b in range(1,n+1):
            for x in types(n-b): yield str(b)+x
    assert {max(v[j:]+v[:j] for v in (z,z[::-1]) for j in range(len(z)))
            for z in types(6)}==set(words+['33','111111'])

def qinterval(s):
    # pi^2/s in (0,1.1); exact alternating rational series.
    a=F(PI,P)**2/s
    b=F(PI+1,P)**2/s
    assert 0<a<b<F(11,10)
    def series(t,m):
        v=F(1)
        for k in range(m,0,-1): v=1-t*v/k
        return v
    l=series(b,25)*S
    u=series(a,24)*S
    return l.numerator//l.denominator,ceildiv(u.numerator,u.denominator)

W=(3,1,1,1)
def tube():
    # Coordinates in the tube have distances from a quarter or half
    # period of at most 2h. Bound each angular Hessian coefficient.
    _,ws=weights(W,63*S//100,64*S//100)
    for (i,j),ww in zip(combinations(range(4),2),ws):
        d=(j-i)*H//4
        phase=(j-i)*H//2
        # Add pi to negate cosine: now cur is an upper bound for
        # the actual second derivative rather than its negative.
        curvature=pair_range(ww,d-2*h,d+2*h,phase+H//2)[3]+tail
        if (j-i)%2: assert curvature < -90*S//100
        else: assert curvature < 30*S//100

def compare(q,r):
    # Enclose half the Fourier score difference at (-h,0,h,r,1/2,1-r)
    # and its derivative in the scalar angle 2*pi*r.
    top,ws=weights(W,*q)
    bot=0
    for n in J:
        wl,wu=power(q,n)
        diff=sum(B[b,n][0]**2 for b in W)-(4*B[3,n][1]**2 if n%2 else 0)
        bot+=diff*(wl if diff>=0 else wu)//(2*S*S)
    dl=du=0
    c=[0,r,H//2,H-r]
    velocity=[0,1,0,-1]
    for (i,j),ww in zip(combinations(range(4),2),ws):
        d=c[j]-c[i]
        phase=(j-i)*H//2
        upper,ls,us,_=pair_range(ww,d,d,phase)
        lower=-pair_range(ww,d,d,phase+H//2)[0]
        top+=upper
        bot+=lower
        k=velocity[i]-velocity[j]
        dl+=min(k*ls,k*us)
        du+=max(k*ls,k*us)
    return bot-tail,top+tail,max(abs(dl),abs(du))+tail

def crossing():
    assert 33*S//100 < qinterval(F(9))[0]
    assert qinterval(F(22))[1]<64*S//100
    r=249998902454800000
    s0=F('21.7705678424')
    s1=F('21.7705678425')
    for s in (s0,s1):
        q=qinterval(s)
        assert 63*S//100<q[0]<=q[1]<64*S//100
        l,u,d=compare(q,r)
        print('s =',float(s),' | score bounds / derivative bound, units 1/S:',l,u,d)
        assert l<=u and d*10**8<S
        if s==s0:
            assert u*10**12 < -S
            assert 4*S*u+d*d<0
        else: assert l*10**12>S

def expneg(t):
    # 0 <= t <= 144. Scale into [0,1] then square 8 times.
    assert 0<=t<=144
    x=t/256
    v=F(1)
    for k in range(24,0,-1): v=1-x*v/k
    y=v-x**25/15511210043330985984000000
    a=y.numerator*S//y.denominator
    b=ceildiv(v.numerator*S,v.denominator)
    for _ in range(8): a,b=a*a//S,ceildiv(b*b,S)
    return a,b

def video():
    # Every omitted image at |m|>=6 has distance at least 4|m|-3.
    # Its exponential is bounded by 2^(-110-(|m|-6)).
    assert 16*S<2**110
    for sites,k in (((0,2,4,6),999633292157),((0,3,4,5),924751872822)):
        lo=hi=0
        for i,x in enumerate(sites):
            for j,y in enumerate(sites):
                for m in range(-5,6):
                    if i==j and m==0: continue
                    a,b=expneg(F((x-y+8*m)**2,16))
                    if (i+j)%2: lo+=a; hi+=b
                    else: lo-=b; hi-=a
        assert k*4*S//10**12<lo-4<=hi+4<(k+1)*4*S//10**12
        print('Four-site energy:',(lo-4)/(4*S),(hi+4)/(4*S))

words='6 42 51 222 321 411 2121 2211 21111 3111'.split()
if __name__=='__main__':
    start=perf_counter()
    video()
    analytic_checks()
    tube()
    crossing()
    print('blocks | nodes, empty, score, gradient, curvature, retained')
    nodes=0
    for word in words:
        counts=check(word)
        assert counts[5]==0 or word=='3111'
        nodes+=counts[0]
        print(word,counts,flush=True)
    print('All checks passed.',nodes,'nodes.',round(perf_counter()-start,2),'s')
