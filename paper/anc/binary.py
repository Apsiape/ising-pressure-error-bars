"""Interval engine A. Binary fixed point intervals, custom rounding and series.
Run python -I -B binary.py. No file or library inputs except math.isqrt."""
from math import isqrt
S = 1 << 180
def ceildiv(a,b): return -((-a)//b)
class I:
    def __init__(self,x,y=None):
        if y is None:
            if isinstance(x,I): self.a,self.b=x.a,x.b
            else:
                assert type(x) is int
                self.a=self.b=S*x
        else: self.a,self.b=x,y
        assert self.a<=self.b
    def __neg__(self): return I(-self.b,-self.a)
    def __add__(self,x):
        x=I(x)
        return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __sub__(self,x): return self+-I(x)
    def __rsub__(self,x): return -self+x
    def __mul__(self,x):
        x=I(x)
        t=(self.a*x.a,self.b*x.a,self.a*x.b,self.b*x.b)
        return I(min(t)//S,ceildiv(max(t),S))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I(x)
        assert x.a>0
        d=[(a*S,b) for a in (self.a,self.b) for b in (x.a,x.b)]
        return I(min(a//b for a,b in d),max(ceildiv(a,b) for a,b in d))
    def __rtruediv__(self,x): return I(x)/self
    def __pow__(self,n):
        assert type(n) is int
        if n<0:return I(1)/(self**(-n))
        if n==0:return I(1)
        y=self**(n//2)
        return y*y*(self if n%2 else I(1))
    def root(self):
        assert self.a>=0
        return I(isqrt(self.a*S),isqrt(self.b*S-1)+1 if self.b else 0)
    def __lt__(self,x):return self.b<I(x).a
    def __le__(self,x):return self.b<=I(x).a
    def __ge__(self,x):return self.a>=I(x).b
    def __gt__(self,x):return self.a>I(x).b
    def __str__(self):
        def fixed(v):return ('-' if v<0 else '')+str(abs(v)//10**14)+'.'+str(abs(v)%10**14).zfill(14)
        return '['+fixed(self.a*10**14//S)+', '+fixed(ceildiv(self.b*10**14,S))+']'
def plus_tail(v,t):
    assert 0<=t
    return I(v.a,v.b+t.b)
def log(x):
    x=I(x)
    assert 1<=x<4
    z=(x-1)/(x+1)
    y=z*z
    return 2*plus_tail(sum(z*y**j/(2*j+1) for j in range(118)),z*y**118/(1-y))
def exp(x):
    x=I(x)
    assert 0<=x<=9
    s=t=I(1)
    for i in range(1,125):
        t=t*x/i
        s=s+t
    return plus_tail(s,t*x/(125-x))
def tanh(x):
    z=exp(2*x)
    return (z-1)/(z+1)
def show(key,x):print(key,str(I(x)))
b=I(2)
l=log(b)
kc=log(1+b.root())/2
show('Kc',kc)
assert I(3)/8<kc<I(1)/2 and b/16<=kc/(1+I(10)/16)
assert I(1)/8<tanh(I(1)/6) and I(1)/5<tanh(I(1)/4) and I(1)/4<tanh(kc)
assert I(1)/2<tanh(1) and l>I(1)/2
assert log((exp(1)+1/exp(1))/2)>I(1)/4
assert 4+4*I(1)/16<8 and 6<8
assert I(8)/256<=I(1)/32 and (I(8)/256)/l<I(1)/16
assert I(8)/16/l<1 and I(1)/64/(2*2)<=I(1)/256
assert I(16)/512<=I(1)/32 and log(I(32)/31)/l<I(1)/16
assert 9+52==61 and 30-16==14
assert 1/(kc+1).root()>I(1)/2 and 2+2*8==18<2**6
assert 2+I(4)/16<3 and I(3)*18/4096<I(1)/64 and I(4)*18/4096<I(1)/32
show('temperature bits at h/256',I(1)/32/l)
show('reciprocal worst bits',log(I(32)/31)/l)
# Conversion of dyadic tests. floor(d/3)>=d/5 for d>=4.
assert (b*5).root().root()<4 and 1+8*4<64
assert b.root().root()+64<128 and 16*b**2<=64
assert 2*5==10 and 10*kc<5
# Wallis, critical determinant, derivative, inverse and minor series.
assert I(1)/4+I(2)/16+I(1)/3<1 and exp(1)<4
assert (I(1)/4)/(1-I(1)/4)<I(1)/2
# pi<4. shifted half-harmonic sums <= 4+2 H_N, extra <= H_N.
assert 4*(4+2+1)<256 and (I(1)/4)/(1-I(1)/4)<I(1)/2
z=exp(2*(kc-I(1)/16))
s=(z-1/z)/2
d=4*((z+1/z)/2)/s**3
show('maximum thermal derivative',d)
assert d<1024 and 10*1024<2**14 and 10*b**-48/4<I(1)/16
assert 1+35*l+2*l<38 and 1+3*l<4 and 8*l/15<1
assert all(x<=38*y for x,y in zip([4*38,4*3+38,3],[4,4,1]))
q=38*b**(-34+8+3)
show('minor q max',q)
assert q<I(1)/4
# Planar geometry and both choices of mark.
p=(I(1)/2)**3/18
assert p.a*144<=S<=p.b*144 and 2*(1+2**2)<=2*(1+2)**2==18
pstar=p**3/4
show('long crossing lower',pstar)
assert b**-24<pstar
for a in [4,8]:
    wired=(2*I(a).root().root()).root()*b**48
    assert wired<b**49
    show('wired coefficient / 2^49, divisor '+str(a),wired/b**49)
assert 4*2*b.root().root()<16
shell=1+128*(b**7).root().root()
show('planar shell',shell)
assert shell<512 and b**49*b.root().root().root()+512<b**51
assert 8*4==32 and 32*2*2*4==512 and 4*I(4).root().root()**7<512
assert I(4).root().root().root()<b**51
assert 51<52 and 9<52 and 52+2*2==56 and 98-(448-4)//4==-13
assert b**-13<I(1)/8 and I(1)/4-I(1)/8>=I(1)/8
assert I(1)/4-I(1)/8>=I(1)/8 and 2*30==4*15
# Toeplitz refinement, zeta=N*epsilon <= 2^-31.
assert I(6)**3*2<I(8)**3 and I(8)**3<24**2
assert 4+3*(4+4+4)==40 and 2*(b.root()+24)<52
Z=8*b**-34
hs=4*40*4*Z.root()
tr=4*(52+4)*2*Z.root()+4*4*2*Z
show('refinement HS cap',hs)
show('refinement trace cap',tr)
assert hs<I(1)/64 and tr<I(1)/64 and tr+hs**2/(1-hs)<l
print('A PASS 1-4 and uniform Toeplitz estimate')
# Cubic constants. Use pi<4 and E=sum 2(1-cos).
assert I(6)*16/8<64 and I(1)/(2*3**2)<1
assert 64+64==128 and 6*128<=2**14
assert I(1)/2*(6*7**2)<2**11 and 2*11+3*3<=32 and 9+4+2+3*4+1<=32
assert I(1)/2/8/2>=I(1)/64
assert tanh(I(1)/6)**2>I(1)/256 and 65**3<2**19
assert 3*(64-1)>64 and 2*16**2==512 and 6*b**38<b**512 and 512-12>=6
assert (6*(1+I(12)/64)).root()<4 and ((b**4*64)*2*2).root()<=64
assert 256*(16*4+6*64)==114688<2**17
assert 26*65*b**28<b**40 and 6*b**40<b**43
assert 2*32+2*43==150 and 2*6**2<=128
bridge=(6*65**3)**2*128*b**150+3*65**3
show('bridge coefficient / 2^204',bridge/b**204)
assert bridge<b**204 and 26*b**28<b**38 and b**38*(b**-120+b**-60)<b**-13
assert 2*(1+204+17)==444 and 18+444+61*32==2414
power=4*(2*2-1)+6*16*2-1
assert power==203 and 2414<12*power and l<1
# exp via a reduced argument in [0,9].
C=exp(I(2414)*l/power)
show('magnetization factor',C)
assert C+8<4096 and 2*(64*3*17*27)+1==176257
assert 26*3+1<2**8 and 22+5==27 and 18<2**5
assert (I(1)/18-I(1)/100)/2>I(1)/64 and 4*2<=64
assert exp((1-I(1)/203)*l)>I(3)/2 and 2*3+1<8
assert 2**2*3**3>4**3 and 1+I(1)/(exp(2*l/3)-1)<4
assert I(1)/15-I(1)/30>I(1)/31
assert (1-I(1)/203)*2<2 and I(1)/3-I(1)/203>I(328)/1000
assert I(1)/3-I(1)/203<I(329)/1000
show('width coefficient',I(1)/3-I(1)/203)
show('limiting lower slope',1+I(1)/203)
show('log10 field magnitude for 5200',5200*l/(3*l+log(I(5)/4)))
assert 52*100==5200 and 2**52==4503599627370496
assert 1+I(100)/479>I(1208)/1000 and 1+I(100)/479<I(1209)/1000
assert 3*2**12==12288 and 1+I(1)/4096<2
# First possible improvement on trivial a_n>=n from the displayed lower bound.
assert 12*203+11==2447 and 2**11<2448<2449<2**12
print('A PASS 5-7, interpretation and Pei')

# Additional rounding, auxiliary values in the elementary bounds and the examples.
assert I(8)/3<exp(1)<I(11)/4 and (I(11)/4)**3<(I(12)/5)**4
assert 1+I(1)/3>=I(9)/7 and 1+I(1)/4>I(17)/15 and 1*2+1==3
assert I(1)/32/l<I(4509)/100000 and log(I(32)/31)/l<I(4581)/100000
assert d<I(9075)/1000 and q<I(454)/100000000
assert shell<432 and bridge/b**204<I(2)/100 and C<3800
assert I(1)/32<I(1)/16 and 1+15==16
assert 1/l<2 and 2*30==60 and 1+I(1)/3<2
assert (I(1)/3-I(1)/203)>I(32840715)/100000000
assert (I(1)/3-I(1)/203)<I(32840725)/100000000
assert 5200*l/(3*l+log(I(5)/4))>I(1565355)/1000
assert 5200*l/(3*l+log(I(5)/4))<I(1565365)/1000
assert 2*52==104 and 2*27<64 and 2**7*128**4<511**4
assert 2**11<7**4 and 64*3*18<4096 and 4*144**3<2**24
assert 2*11+3*3==31 and 2**31<2**32
print('A PASS auxiliary comparisons')
