"""Interval cover for a continuum of minimum gaps. See docs/extension.md.

All endpoints are integers scaled by S, apart from lengths in units of 1/H.
All branch and exclusion decisions use integer arithmetic.
"""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as F
from chains_check import H, S, PI, P, R, J, power, cr, wave, ceildiv, tail

MAX = 6*H//100
LIMIT = H//20
CUT = 3*H//100
Q0 = 62*S//100
RAD = H//100
QL, QH = 33*S//100, 64*S//100
ONE = (S, S)
ZERO = (0, 0)
# After dividing an even-block derivative by eta, the magnitude of the
# moving amplitude is at most n*b/2. Sum of pair factors <= 9*n.
assert 2*9*10**3*R**99 < F(tail,S)
assert F(11,10)**3*R**21 < F(1,2)

def mul(x,y):
    a,b=x; c,d=y
    if a>=0 and c>=0:
        return a*c//S,ceildiv(b*d,S)
    tmp=a*c,a*d,b*c,b*d
    return min(tmp)//S,ceildiv(max(tmp),S)

def plus(x,y):
    return x[0]+y[0], x[1]+y[1]

def times(k,x):
    return (k*x[0],k*x[1]) if k>=0 else (k*x[1],k*x[0])

def square(x):
    a,b=x
    return (0 if a<=0<=b else min(a*a,b*b)//S,ceildiv(max(a*a,b*b),S))

def eta(l,u):
    return (2*PI*l*S//(H*P),ceildiv(2*(PI+1)*u*S,H*P))

@lru_cache(4096)
def amplitudes(b,l,u):
    # Real amplitudes after removing phase -i from even blocks.
    # Each pair returns (amplitude, derivative multiplier).
    assert 0<=l<=u<=MAX and 1<=b<=6
    E=eta(l,u)
    out=[]
    for n in J:
        c=cr(n*l,n*u)
        if b%2:
            v=ONE
            if b==3: v=plus(times(2,c),(-S,-S))
            if b==5: v=plus(plus(ONE,times(-2,c)),times(2,cr(2*n*l,2*n*u)))
            out.append((v,v))
        else:
            # n*sinc(n*eta/2) times the sum of centered dimer phases
            # 1, 2*cos(n*eta) or 1+2*cos(2*n*eta).
            def sinc(k):
                if not k: return (n*S,n*S)
                # 2*sin(n*pi*k/H)/(2*pi*k/H), evaluated on the H grid.
                sl,su=cr(n*k//2-H//4,ceildiv(n*k,2)-H//4)
                el,eu=eta(k,k)
                assert sl>0 and el>0
                return (2*sl*S//eu,ceildiv(2*su*S,el))
            norm=(sinc(u)[0],sinc(l)[1])
            if b==4: norm=mul(norm,times(2,c))
            if b==6: norm=mul(norm,plus(ONE,times(2,cr(2*n*l,2*n*u))))
            out.append((mul(E,norm),norm))
    return out

@lru_cache(2048)
def coeffs(b1,b2,l,u,ql,qu):
    xs,ys=amplitudes(b1,l,u),amplitudes(b2,l,u)
    w=tuple(power((ql,qu),n) for n in J)
    ab=tuple(mul(mul(x[0],y[0]),t) for x,y,t in zip(xs,ys,w))
    left=ab if b1%2 else tuple(mul(mul(x[1],y[0]),t) for x,y,t in zip(xs,ys,w))
    right=ab if b2%2 else (left if b1==b2 else
          tuple(mul(mul(x[0],y[1]),t) for x,y,t in zip(xs,ys,w)))
    return ab,left,right

@lru_cache(4096)
def weights(word,l,u,ql,qu):
    aa=[amplitudes(b,l,u) for b in word]
    ref=amplitudes(3,l,u)
    constant=trial=0
    for n in J:
        diag=sum(square(a[n-1][0])[1] for a in aa)-4*(n%2)*square(ref[n-1][0])[0]
        wl,wu=power((ql,qu),n)
        constant+=ceildiv(diag*(wu if diag>=0 else wl),2*S)
        offset=((-1)**n-2*(0 if n%2 else (-1)**(n//2)))*S
        p,q=ref[n-1][0]
        dt=sum(square(a[n-1][0])[1] for a in aa)-square((p+offset,q+offset))[0]
        trial+=ceildiv(dt*(wu if dt>=0 else wl),2*S)
    return min(constant,trial),tuple(coeffs(x,y,l,u,ql,qu) for x,y in combinations(word,2))

def scalar(w,angles):
    score=gl=gu=cur=0
    for n,((l,u),((a,b),(c,d))) in enumerate(zip(w,angles),1):
        if l>=0:
            z=b*(u if b>=0 else l)
            gl+=n*c*(l if c>=0 else u)
            gu+=n*d*(u if d>=0 else l)
        else:
            z=max(l*a,l*b,u*a,u*b)
            span=l*c,l*d,u*c,u*d
            gl+=n*min(span);gu+=n*max(span)
        score+=z;cur+=n*n*z
    return ceildiv(score,S),gl//S,ceildiv(gu,S),ceildiv(cur,S)

@lru_cache(32000)
def calculate(w,a,b,shift):
    return scalar(w,wave(a,b,shift))

def check(label,l=0,u=CUT,ql=QL,qu=QH,tip=False,cap=4800000):
    word=tuple(map(int,label));m=len(word)
    phase=[(sum(word[:i])%2)*H//2 - (H//4 if word[i]%2==0 else 0) for i in range(m)]
    pairs=[(i,j,phase[j]-phase[i]) for i,j in combinations(range(m),2)]
    edge=Q0 if label=='3111' else QC
    cuts=[ql,edge,qu] if tip and label in REGIONS and ql<edge<qu else [ql,qu]
    stack=[([0]*m,[0]+[H]*(m-1),l,u,y,z) for y,z in zip(cuts,cuts[1:])]
    count=[0]*6
    while stack:
        a,b,l,u,ql,qu=stack.pop()
        count[0]+=1
        if count[0]>cap: raise ArithmeticError((word,a,b,l,u,ql,qu,count))
        b[-1]=min(b[-1],H-(word[-1]+word[0])*l//2)
        for j in range(1,m):
            a[j]=max(a[j],a[j-1]+(word[j]+word[j-1])*l//2)
        for j in range(m-2,-1,-1):
            b[j]=min(b[j],b[j+1]-(word[j]+word[j+1])*l//2)
        if any(x>y for x,y in zip(a,b)):
            count[1]+=1
            continue
        if tip:
            region=REGIONS.get(label) if ql>=(Q0 if label=="3111" else QC) else None
        else:
            region=BOX if label=='3111' and ql>=Q0 else None
        if region and all(low<=x<=y<=high for x,y,(low,high) in zip(a,b,region)):
            count[5]+=1
            continue
        score,ws=weights(word,l,u,ql,qu)
        lo=[0]*m;hi=[0]*m;cur=[0]*m
        for (i,j,shift),(raw,left,right) in zip(pairs,ws):
            args=a[j]-b[i],b[j]-a[i],shift
            base=calculate(raw,*args)
            score+=base[0]
            _,v,w,t=base if left is raw else calculate(left,*args)
            lo[i]+=v;hi[i]+=w;cur[i]+=t
            _,v,w,t=base if right is raw else calculate(right,*args)
            lo[j]-=w;hi[j]-=v;cur[j]+=t
        if score < -tail: count[2]+=1
        elif max(lo)>tail or min(hi)<-tail: count[3]+=1
        elif min(cur)<-tail: count[4]+=1
        else:
            d,i=max((b[i]-a[i],i) for i in range(m))
            if (qu-ql)*H>4*max(d,u-l)*S:
                mid=(ql+qu)//2
                assert ql<mid<qu
                stack.extend([(a[:],b[:],l,u,ql,mid),(a,b,l,u,mid,qu)])
            elif u-l>d:
                mid=(l+u)//2
                assert l<mid<u
                stack.extend([(a[:],b[:],l,mid,ql,qu),(a,b,mid,u,ql,qu)])
            else:
                mid=(a[i]+b[i])//2
                assert a[i]<mid<b[i],(word,a,b,l,u,ql,qu)
                aa=a[:];bb=b[:]
                aa[i]=mid;bb[i]=mid
                stack.extend([(a,bb,l,u,ql,qu),(aa,b,l,u,ql,qu)])
    assert count[0]==2*sum(count[1:])-(len(cuts)-1)
    return count

BOX=[(i*H//4-RAD,i*H//4+RAD) for i in range(4)]
QC=615*S//1000
REGIONS={
    '3111':[(0,0),(237*H//1000,249*H//1000),(490*H//1000,510*H//1000),(751*H//1000,763*H//1000)],
    '411':[(0,0),(332*H//1000,346*H//1000),(654*H//1000,668*H//1000)],
}
labels='6 42 222 321 411 2121 2211 3111 21111'.split()

def run_cover():
    from chains_check import analytic_checks, words
    analytic_checks()
    assert set(labels+['51'])==set(words) and len(labels)==9
    total=0
    print("band type nodes empty score gradient curvature localized")
    for name,l,u,tip in [('low',0,CUT,False),('middle',CUT,LIMIT,False),
                         ('upper',LIMIT,MAX,True)]:
        for label in labels+(['51'] if name=='middle' else []):
            row=check(label,l,u,QL,QH,tip)
            assert not row[-1] or label=='3111' or (tip and label=='411')
            print(name,label,*row,flush=True)
            total+=row[0]
    print("Cover passed.",total,"nodes.")

if __name__=='__main__':
    run_cover()
