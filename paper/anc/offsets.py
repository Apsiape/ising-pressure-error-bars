"""Exact diagonal sums for the trace and conjugation estimates.

The tests use integers with a common power-of-two denominator. They cover
the offsets of all matrices of sizes 1 through 64. For the fourth-root
weights R the inequality is checked after squaring positive quantities.
"""
from math import comb

tests = 0
for n in range(1, 65):
    # w_i = W_i / D. Both u and v have denominator 2D.
    D = 4**(n-1)
    C = [comb(2*i, i) for i in range(n)]
    W = [C[i]*C[n-1-i] for i in range(n)]
    U = [(2*i+1)*W[i] for i in range(n)]
    V = U[::-1]
    R4 = [(i+1, n-i) for i in range(n)]
    for i, (a, b) in enumerate(R4):
        assert U[i]**2*b <= a*(2*D)**2
        assert V[i]**2*a <= b*(2*D)**2
        if i:
            assert U[i-1] <= U[i] and V[i-1] >= V[i]
    T0 = sum(a*b for a, b in zip(U,V))
    assert T0 <= n*(2*D)**2
    K2 = 0
    for k in range(n):
        pos = sum(U[j+k]*V[j] for j in range(n-k))
        neg = sum(U[j]*V[j+k] for j in range(n-k))
        corr = sum(W[j+k]*W[j] for j in range(n-k))
        assert pos-neg == 4*n*k*corr
        assert neg <= T0 and pos >= T0-k*(2*D)**2
        for t in (pos, neg):
            assert abs(t-T0) <= k*(2*D)**2+4*n*k*corr
        K2 += (1 if k == 0 else 2)*corr**2
        tests += 1 if k == 0 else 2
    assert n*K2 < 24**2 * D**4

print("Exact trace weights and offset inequalities PASS for", tests, "signed offsets")
# These thresholds use integer arithmetic only.
assert 640**2*64**2 < 2**31
assert (448*64)**2*2**31 < (2**31 - 32*64)**2
assert 2*(63+1) < 64*63
print("Hilbert-Schmidt, trace and logarithm margins PASS at z = 2^-31")
