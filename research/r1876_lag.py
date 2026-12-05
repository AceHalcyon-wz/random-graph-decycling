# r1876_lag.py: test Lagrange-Burmann formula against direct composition for H(B)=((1+B)/(1-(d-2)B))^{1/2}
import math
d=4; K=10; N=K+2
c=d/2**d
def gbinom(alpha,n):
    r=1.0
    for i in range(n): r*=(alpha-i)/(i+1)
    return r
# H coefficients in B
Ht=[sum(gbinom(0.5,i)*gbinom(-0.5,n-i)*(-1.0)**(n-i)*(d-2)**(n-i) for i in range(n+1)) for n in range(K+1)]
print("Ht:",[round(x,8) for x in Ht])
# B coefficients closed form
B=[0.0]*(N+1)
for k in range(1,K+1): B[k]=c**k*math.comb(k*(d-1),k-1)/k
def mul(a,b,N):
    o=[0.0]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j in range(N+1-i):
                if j<len(b) and b[j]: o[i+j]+=x*b[j]
    return o
powB=[[0.0]*(N+1) for _ in range(K+1)]; powB[0][0]=1.0
for p in range(1,K+1): powB[p]=mul(powB[p-1],B,N)
Fc=[sum(Ht[p]*powB[p][n] for p in range(K+1)) for n in range(N+1)]
# Lagrange: [x^k]H(B) = (1/k) c^k sum_p p h_p C(k(d-1), k-p)
for k in range(1,K+1):
    V=sum(p*Ht[p]*math.comb(k*(d-1),k-p) for p in range(1,min(k,K)+1))
    lag=c**k*V/k
    print(k,"comp=%.10f lag=%.10f ratio=%.6f"%(Fc[k],lag,lag/Fc[k] if Fc[k] else float('nan')))
