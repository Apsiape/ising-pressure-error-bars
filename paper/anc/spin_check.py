"""Engine B. Integer spin sums, connected set partitions, integer
matrix identities, directed decimal intervals. python -I -B spin_check.py"""
from math import gcd, lcm, factorial
from decimal import Decimal as D, Context, ROUND_CEILING, ROUND_FLOOR

# Denominator 6 per uniform-field site and 2 per edge in the spin sum.
# For a reverse pair of spins each bond numerator is 1, otherwise 4.
def spin(vertices, field, mask=0):
    ans=0
    bits=[1<<i for i in range(3) if (vertices>>i)&1]
    for up in range(8):
        if up&~vertices: continue
        w=(-1)**((vertices^up)&mask).bit_count()
        for i in bits:
            w*= (9 if i&up else 4) if field else 6
            for j in bits:
                if i<j: w*=4 if bool(i&up)==bool(j&up) else 1
        ans+=w
    return ans
# For a current pair the common multiplicative denominator includes the
# spin-normalization 2 per vertex per replica. A cut costs 4 per edge
# in the common numerator, because both currents there have count zero.
def cut(a,b):
    return 4**(a.bit_count()*b.bit_count())
def total(a,h):
    return spin(a,False)*spin(a,h)
def connected(a,h):
    z=total(a,h)
    anchor=a&-a
    for b in range(1,a):
        if b&a==b and b&anchor:
            z-=connected(b,h)*total(a^b,h)*cut(b,a^b)
    return z
def marked(a):
    return connected(a,True)-connected(a,False)
def rational(n,d):
    g=gcd(n,d)
    return str(n//g)+"/"+str(d//g)
Z,Zh=spin(7,False),spin(7,True)
z,zh=spin(7,False,3),spin(7,True,3)
den=Z*Zh
gm=sep=sm=joint=0
for a in (1,3,5,7):
    rem=7^a
    gm+=marked(a)*total(rem,True)*cut(a,rem)
    if a&2:
        sm+=connected(a,True)*total(rem,True)*cut(a,rem)
        joint+=marked(a)*total(rem,True)*cut(a,rem)
    else:
        for b in (2,6):
            if a&b: continue
            c=rem^b
            sep+=marked(a)*marked(b)*total(c,True)*cut(a,rem)*cut(b,c)
assert sm==z*zh and 0<=z*(zh*Z-z*Zh)<=Z*joint<=Z*gm
for a in range(1,8):
    def d(e):
        return Zh*spin(7,True,a^e)-spin(7,True,a)*spin(7,True,e)
    assert d(5)>=0 and 5*d(3)+5*d(6)>=d(5)
print("B: all 7 route comparisons and spin-partition switches PASS")
print("triangle G0 Gh m gamma tau same same_marked difference")
print(rational(z,Z),rational(zh,Zh),rational(spin(7,True,1),Zh),
      *(rational(x,den) for x in (gm,sep,sm,joint,zh*Z-z*Zh)))

# Scale all Cauchy rows to integers. Use fraction-free Bareiss pivots.
for n in range(1,14):
    scale=lcm(*range(1,2*n+1,2))
    C=[[2*scale//(2*(i-j)+1) for j in range(n)] for i in range(n)]
    R=[row[:] for row in C]
    prev=1
    for k in range(n-1):
        for i in range(k+1,n):
            for j in range(k+1,n):
                a=R[k][k]*R[i][j]-R[i][k]*R[k][j]
                assert a%prev==0
                R[i][j]=a//prev
        prev=R[k][k]
    P=(2*scale)**n
    Q=1
    for j in range(1,n):
        P*=(4*j*j)**(n-j)
        Q*=(4*j*j-1)**(n-j)
    assert R[-1][-1]*Q==P
    # Inverse weights by a recurrence for the central binomial coefficient
    b=[1]
    for j in range(1,n): b.append(b[-1]*(4*j-2)//j)
    w=[(2*i+1)*b[i]*b[n-1-i] for i in range(n)]
    U=2*4**(n-1)
    inv=[[w[i]*w[n-1-j]*(2*scale//(2*(i-j)+1)) for i in range(n)] for j in range(n)]
    for i in range(n):
        for j in range(n):
            assert sum(C[i][k]*inv[k][j] for k in range(n))==(scale*U)**2*(i==j)
print("B: Bareiss determinants and exact matrix products, N=1..13 PASS")

# Rational interval endpoints plus directed division. Check reference
# exponents by raising positive quantities to integer powers.
down=Context(prec=80,rounding=ROUND_FLOOR)
up=Context(prec=80,rounding=ROUND_CEILING)
def upper(a,b):return up.divide(D(a),D(b))
def lower(a,b):return down.divide(D(a),D(b))
assert upper(11**3,4**3)<lower(12**4,5**4)
assert lower(8,3)>upper(5,2)
assert lower(1,4*144**3)>upper(1,1<<24)
assert (4*144**3)**2*2 < 1<<49
assert ((1<<9)-1)**4>128**4 * 2**7
assert (1<<50)+(1<<9)<1<<51
assert (98+3)*4 < 448-4 and 3+6+4+2+12 < 32
assert upper(38,1<<23)<lower(1,4)
assert upper(54,4096)<lower(1,64)
assert lower(1,1<<32)<lower(1,8**3*(6*49)**2)
assert 64+64<=128 and 7*128<1<<14
assert 26*65 < 1<<12 and 26<1<<10
assert 65**3 < 1<<19 and 6*65**6<1<<512
assert (1<<8)*(16*4+6*64) <= 1<<17
assert 1+38+13<=60
bridge=(6*65**3)**2*128*(2**32*2**43)**2+3*65**3
assert bridge.bit_length()<=204
# Use the full product rather than addition of logarithms.
cost=64**3*(2*(1<<204)*(1<<17))**2*(2**61)**32
power=4*(2*2-1)+6*(2*16)-1
assert power==203 and cost==1<<2414 and (4096-8)**power>cost
assert lower(100-18,3600)>upper(1,64)
assert 79<1<<8
print("B: planar and cubic constant inequalities PASS")
print("B: final prefactor before 203rd root is exactly 2^2414")

# Independent conditional counting test. K4, each edge can be fixed shut,
# fixed open or random. Marked vertex set ranges over all subsets.
from itertools import product
E=[(1,2),(1,4),(1,8),(2,4),(2,8),(4,8)]
tests=0
for env in product(range(3),repeat=6):
    coins=[e for e,i in zip(E,env) if i==2]
    fixed=[e for e,i in zip(E,env) if i==1]
    balance=[0]*16
    for outcomes in product([0,1],repeat=len(coins)):
        chosen=[e for e,t in zip(coins,outcomes) if t]
        w=9**len(chosen)*16**(len(coins)-len(chosen))
        cells=[1,2,4,8]
        for u,v in fixed+chosen:
            join=sum(c for c in cells if c&(u|v))
            cells=[c for c in cells if not c&join]+[join]
        for marks in range(16):
            green=[c for c in cells if c&marks]
            h=sum(any(u&a and v&b and a!=b for a in green for b in green) for u,v in coins)
            k=sum(bool((u|v)&c) for c in green for u,v in coins)
            o=sum(bool((u|v)&c) for c in green for u,v in chosen)
            balance[marks]+=w*(9*(k-h)-25*o)
    assert balance==[0]*16
    tests+=16
print("B: conditional marked-edge identities PASS for",tests,"environments with marked sets")
