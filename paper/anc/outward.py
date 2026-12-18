"""Interval engine B, IEEE-754 outward arithmetic and
bracketed integer nth roots. No calls to exp, log, powf or sqrt."""
from math import nextafter, inf
def low(x):return nextafter(x,-inf)
def high(x):return nextafter(x,inf)
def rval(x):
    if type(x)==int:
        assert abs(x)<2**53
        return float(x),float(x)
    return x
def times(*args):
    a,b=1.,1.
    for x in args:
        c,d=rval(x)
        assert a>=0 and c>=0
        a,b=max(0.,low(a*c)),high(b*d)
    return a,b
def add(*args):
    a,b=0.,0.
    for arg in args:
        c,d=rval(arg)
        a,b=low(a+c),high(b+d)
    return a,b
def diff(x,y):
    a,b=rval(x)
    c,d=rval(y)
    return low(a-d),high(b-c)
def quo(x,y):
    a,b=rval(x)
    c,d=rval(y)
    assert c>0 and a>=0
    return low(a/d),high(b/c)
def nth(p,q,k):
    # floor of 2^38 (p/q)^(1/k) determined by integer comparisons
    i,j=0,1
    target=p<<(38*k)
    while j**k*q<=target:j*=2
    while j-i>1:
        m=(j+i)//2
        if m**k*q<=target:i=m
        else:j=m
    assert j<2**53 and i**k*q<=target<j**k*q
    return (i*2.**-38,j*2.**-38)
def ln(x):
    # -ln(1-t) with t=1-1/x, 1<x<3.
    t=diff(1,quo(1,x))
    assert t[0]>0 and t[1]<0.67
    u=t
    total=0
    for k in range(1,129):
        total=add(total,quo(u,k))
        u=times(u,t)
    return total[0],add(total,quo(u,times(129,diff(1,t))))[1]
def verify(name,v,lo,hi):
    assert rval(lo)[1]<v[0]<=v[1]<rval(hi)[0],(name,v,lo,hi)
    print(name,'[',repr(low(v[0])),',',repr(high(v[1])),']')
def lt(x,y):assert rval(x)[1]<rval(y)[0],(x,y)
ln2=ln(2)
sqrt2=nth(2,1,2)
K=quo(ln(add(1,sqrt2)),2)
verify('Kc',K,quo(44,100),quo(45,100))
lt(quo(3,8),K)
lt(K,quo(1,2))
lt(quo(1,8),quo(times(16,K),26))
lt(times(10,K),5)
assert 4*16+4<8*16 and 6<8
# e^(2x) >= 1+2x+(2x)^2/2+(2x)^3/6 suffices for four tanh tests.
for x,w in [(quo(1,6),quo(1,8)),(quo(1,4),quo(1,5)),(K,quo(1,4)),(1,quo(1,2))]:
    t=times(2,x)
    lt(quo(add(1,w),diff(1,w)),add(1,t,quo(times(t,t),2),quo(times(t,t,t),6)))
lt(quo(1,4),ln(quo(3,2))) # cosh(1)>=3/2
verify('beta error in bits',quo(8,times(256,ln2)),quo(45,1000),quo(46,1000))
verify('adaptive error in bits',quo(ln(quo(512,512-16)),ln2),quo(45,1000),quo(46,1000))
lt(quo(46,1000),quo(1,16))
lt(quo(8,16),ln2)
assert 2*2*64==256 and 512*2**52==2**61 and 2*15-16==14
assert 1+1<4 and 2+16==18<64 and 2*16+4<3*16
lt(quo(18*3,4096),quo(1,64))
lt(quo(18*4,4096),quo(1,32))
# Coefficients in conversions and inverse. All integer tests are singletons.
assert 2*5<4**4 and 8*4+1<64 and 2**1+64<128 and 2**(4*4+7)<64**4
assert 24>6+3+8 and 4*7<256 and 4*1>1 and 1*2<4-1
lt(1,times(2,ln2))
# e^(1/8): continued Taylor nesting with the last normalized tail
# between 1 and 2, because every subsequent ratio is smaller than 1/2.
e=(1.,2.)
for k in range(18,0,-1): e=add(1,quo(e,8*k))
sinh=quo(diff(e,quo(1,e)),2)
cosh=quo(add(e,quo(1,e)),2)
t=diff(cosh,times(sqrt2,sinh))
v=diff(times(sqrt2,cosh),sinh)
verify('max derivative of inverse sinh squared',quo(times(4,v),times(t,t,t)),9,10)
assert 10*1024<2**14 and 10*16<4*2**48
lt(add(1,times(37,ln2)),38)
lt(times(8,ln2),15)
lt(ln2,1)
# 4+n <=2(n+2) and 38+3n <=19(n+2)
assert (2*19)*4<2**(34-3-8)
verify('q bound',quo(2*19,2**23),quo(45,10**7),quo(46,10**7))
r=times(2,3,3,8)
p=quo(1,times(4,r,r,r))
verify('5/2 crossing',p,quo(1,2**24),quo(84,10**9))
for w in (4,8):
    coef=quo(nth(16*w,1,8),2)
    verify('b / 2^49 divisor '+str(w),coef,quo(8,10),1)
lt(times(8,nth(2,1,4)),16)
verify('planar susceptibility sum',add(1,times(8,16,nth(128,1,4))),431,432)
lt(add(times(nth(2,1,8),2**49),2**9),2**51)
assert 2**7*2**7<512**4 and 4**4*4**7<512**4 and 4<2**(51*8)
assert 52+4==56 and 9<52 and 98*4-448+4==-13*4 and 2**13>8
assert 1*30==15*2 and 4*2==8
# Additional uniform comparison. Kernels tested by their analytic bounds.
lt(times(6,nth(2,1,3)),8)
lt(nth(8**3,1,2),24)
assert 4+4+4+2*12+4==40
lt(times(2,add(sqrt2,24)),52)
x=nth(1,2**31,2)
hs=times(x,2,2,4,40)
tr=add(times(4,56,2,x),quo(32,2**31))
verify('HS bound',hs,quo(13,1000),quo(1,64))
verify('trace bound',tr,quo(9,1000),quo(1,64))
lt(add(tr,quo(times(hs,hs),diff(1,hs))),ln2)
print('B PASS field, planar, non-extraction and extra bound')
# Cubic. Use the full products to recover powers independently.
assert 6*16<64*8 and 2*3**2>1 and 6*(64+64)<2**14
assert 294<2**11 and 2**11*2**11*8**3<2**32 and 9+18+1<32
assert (2*8)*2<64 and 8**2<256 and 65**3<524288 and 3*63>=64
assert 6*65**6<2**(2*16**2) and 2*16**2>=6*3
lt(nth(6*76,64,2),4)
assert 2**7*2**4*2==64**2 and (4*16+64*6)*256<2**17
squares=65*26*16384**2
assert squares<2**40 and 6*squares<2**43 and 26*16384**2<2**38
assert 2*6**2<128
mids=(2**32*2**43)**2
assert mids==2**150
vol=65**3
factor=3*vol+128*(6*vol)**2*mids
assert factor<2**204
# Normalize terms separately for small floating intervals, then add.
ratio=add(quo(quo(quo(quo(3*vol,2**51),2**51),2**51),2**51),
          quo((6*vol)**2,2**47))
verify('bridge normalized',ratio,quo(19,1000),quo(20,1000))
assert 2**38*(1+2**60)*2**13<2**120
cost=(2*2**204*2**17)**2
assert cost==2**444
total=cost*(2**61)**(2*16)*64**3
ex=3*4+2*16*6-1
assert ex==203 and total==2**2414 and total<(4096-8)**ex
verify('root of 2^2414',nth(total,1,ex),3799,3800)
assert 64*3*17*27==88128 and 88128*2+1==176257
assert 2**14*(1+3*26)<2**22 and 18*2**22<2**27
lt(quo(1,64),quo(diff(quo(1,18),quo(1,100)),2))
assert 2*4<64 and 2**(2*ex-1)>3**ex
lt(add(1,quo(1,diff(nth(4,1,3),1))),4)
assert 2*(3//1)+1<8
verify('slope width',quo(200,609),quo(328,1000),quo(329,1000))
verify('slope lower',quo(204,203),quo(1004,1000),quo(1005,1000))
verify('numerical slope for 4.79',quo(579,479),quo(1208,1000),quo(1209,1000))
verify('log10 2^5200',quo(times(5200,ln2),add(times(2,ln2),ln(quo(5,2)))),1565,1566)
assert 5200//100==52 and 4503599627370496==2**52
assert 2**(2447-12*203)<2448 and 2**(2448-12*203)>2449
print('B PASS cubic, losses, mixtures, interpretation and Pei')
# Alternate checks for reported roundings and elementary comparisons.
lt(ln(quo(8,3)),1)
lt(1,ln(quo(11,4)))
assert 11**3*5**4<12**4*4**3 and 4*7>=9*3 and 5*15>17*4 and 3*4==6*2
lt(quo(8,times(256,ln2)),quo(4509,100000))
lt(quo(ln(quo(32,31)),ln2),quo(4581,100000))
lt(quo(times(4,v),times(t,t,t)),quo(9075,1000))
lt(quo(38,2**23),quo(454,10**8))
assert 1+15==16<32 and 15*2==30 and 30*2==60
lt(quo(1,ln2),2)
lt(quo(32840715,10**8),quo(200,609))
lt(quo(200,609),quo(32840725,10**8))
a=quo(times(5200,ln2),add(times(2,ln2),ln(quo(5,2))))
lt(quo(1565355,1000),a)
lt(a,quo(1565365,1000))
assert 2*52==104 and 54*64<4096 and 7**4>2048
assert 2*11+9==31 and 2**31<2**32
lt(add(1,times(128,nth(128,1,4))),512)
print('B PASS auxiliary comparisons')
