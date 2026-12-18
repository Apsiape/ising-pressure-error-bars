"""Engine A. Exact rational intervals [x,x] unless otherwise indicated.
Run with python -I -B current_check.py. No file or network inputs."""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb


# Analytic constants by rational upper and lower bounds
# exp(1) in (8/3,11/4), directly from factorial series with geometric tail
terms = [F(1)]
for i in range(1,10):
    terms.append(terms[-1]/i)
lo, hi = sum(terms), sum(terms)+terms[-1]/9
assert F(8,3)<lo<hi<F(11,4)
assert hi**3 < (1+F(7,5))**4 and lo > F(5,2)  # 3/8<Kc<1/2
assert (1+F(1,3)) >= F(9,7) and (1+F(1,2))>=F(6,4)
assert (1+F(1,4))>=F(17,15)  # exp(2/8) > 17/15
assert 2**405 > 3**203  # 2^(1-1/203)>3/2
assert F(1,4)+F(2,16)+F(1,3) < 1  # critical product
assert F(1,144**3 * 4) > F(1,2**24)
assert (4*38)*4 < 2**23 and (38+12)*4 < 2**23 and 3*4 < 2**23
# q: (4+n)(38+3n)/(n+2)^2 <= 38
assert all(a<=38*b for a,b in zip([152,50,3],[4,4,1]))
assert 2*(2**24)**2 == 2**49
assert 1+8*16*F(7,2) < 2**9 and 2**11 < 7**4
assert 2*2**49+2**9 < 2**51 and 98-448//4+1 < -3
assert 9+4+2+3*4+1<=32
assert F(3,4096)*18 <= F(1,64)
print("A: planar analytic constant ledger PASS")

# Cauchy matrix pi*A, Gaussian elimination and direct inverse, product formula
for N in range(1,14):
    rows = [[F(2,2*i-2*j+1) for j in range(N)] +
            [F(int(i==j)) for j in range(N)] for i in range(N)]
    det = 1
    for i in range(N):
        piv = rows[i][i]
        det *= piv
        rows[i] = [v/piv for v in rows[i]]
        for k in range(N):
            if k != i:
                rows[k] = [a-rows[k][i]*b for a,b in zip(rows[k],rows[i])]
    d = F(2**N)
    for j in range(1,N):
        d /= (1-F(1,4*j*j))**(N-j)
    assert det==d
    c = [F(comb(2*j,j),4**j) for j in range(N)]
    u = [(i+F(1,2))*c[i]*c[-1-i] for i in range(N)]
    for i,j in product(range(N),repeat=2):
        assert rows[j][N+i] == u[i]*u[-1-j]/(i-j+F(1,2))
    assert 4*sum(abs(x) for row in rows for x in row[N:])<=256*N*sum(F(1,k) for k in range(1,N+1))
print("A: exact Cauchy determinant and inverse, N=1..13 PASS")

# Mixed currents. Summed edge weights for 0, even-positive and odd counts
# are 1, cosh(K)-1, sinh(K). Bulk exp(K)=2, ghost exp(h)=3/2.
E = ((0,1),(1,2),(0,2))
def currents(include_ghost):
    edges = E + (tuple((i,3) for i in range(3)) if include_ghost else ())
    for states in product(range(3), repeat=len(edges)):
        weight = F(1)
        sources = 0
        for (a,b),z in zip(edges,states):
            weight *= (1,F(1,4),F(3,4))[z] if b<3 else (1,F(1,12),F(5,12))[z]
            if z==2:
                sources ^= (1<<a)^(1<<b)
        yield sources&7,weight,states

def masses(g):
    d=[F(0)]*8
    for src,w,t in currents(g):
        d[src]+=w
    return d
x,y = masses(False), masses(True)
g0,gh,m = x[3]/x[0],y[3]/y[0],y[1]/y[0]
acc=[F(0)]*6
delta=F(0)
for src0,w0,t0 in currents(False):
    if src0: continue
    for srch,wh,th in currents(True):
        if srch not in (0,3): continue
        p = w0*wh/(x[0]*y[0])
        parts=[{i} for i in range(3)]
        for pos,(a,b) in enumerate(E):
            if t0[pos] or th[pos]:
                group=parts[a]|parts[b]
                for i in group: parts[i]=group
        green=[any(th[i+3] for i in C) for C in parts]
        together=parts[0]==parts[1]
        if srch==3:
            if not together:
                assert green[0] and green[1]
                acc[5]+=p
        else:
            for pos,(i,j) in enumerate(E):
                if t0[pos]!=2 and th[pos]!=2:
                    count = int(green[i]) + int(green[j] and parts[i]!=parts[j])
                    delta += p*(F(9,25)*count-int(green[i] and (t0[pos] or th[pos])))
            for j,flag in enumerate([True,green[0],not together and green[0] and green[1],
                                     together, together and green[0]]):
                if flag: acc[j]+=p
norm,gamma,tau,same,both,defect=acc
assert delta==3*tau*F(9,25)
print("A: mixed-current marked-edge counting PASS")
assert norm==1 and same==g0*gh and defect==gh-g0 and g0*defect<=both<=gamma
# Also test all nonconstant monomials in the route comparison, via source XOR.
for a in range(1,8):
    cov=lambda e: (y[a^e]*y[0]-y[a]*y[e])/(y[0]**2)
    assert 0<=cov(5)<=5*(cov(3)+cov(6))
print("A: all 7 route comparisons and source switches PASS")
print("triangle G0 Gh m gamma tau same same_marked difference")
print(g0,gh,m,gamma,tau,same,both,defect)

# Numerical margins of the cubic argument
assert 128*7<=2**14
assert 6*49<=2**11 and 2*11+3*3<=32
assert 26*65*2**28<=2**40 and 26*2**28<=2**38
assert 65**3<=2**19
assert 6*2**38<=2**512 and 512-12>=6
# h^6/sqrt(gamma*h*m*ln(2/h)) <=64, by m>=h/2, gamma>=m^4/64
assert 256*(16*4+6*64)<=2**17
assert 6*2**40<=2**43
assert 2*32+2*43==150
assert 3*65**3+2**150*(6*65**3)**2*128<=2**204
assert 2**39*2**13<=2**60
assert 2*(1+204+17)==444
assert 3*6+444+61*32==2414<12*203 and 12+6*32-1==203
assert 2**2414 < (4096-8)**203
assert F(1,2)*(F(1,18)-F(1,100))>F(1,64)
assert 2**14*(26*3+1)<2**22
print("A: cubic constants, 203 and surrogate bounds PASS")
