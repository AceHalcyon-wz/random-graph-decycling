
from math import comb
n=1200; d=4; s=n//3; e=d*n//2
def P(j): return comb(n-j,s-j)/comb(n,s)
p2,p3,p4=P(2),P(3),P(4)
cherry=n*(d*(d-1)//2); disj=comb(e,2)-cherry
E1=e*p2
print("p2 %.6f p3 %.8f p4 %.8f   beta2 %.6f beta3 %.8f beta4 %.8f"%(p2,p3,p4,(s/n)**2,(s/n)**3,(s/n)**4))
term_ch=2*cherry*p3; term_dj=2*disj*p4
print("E1 %.4f  term_cherry %.4f  term_disj %.4f"%(E1,term_ch,term_dj))
E2=E1+term_ch+term_dj
print("E2 %.4f  E1^2 %.4f  Var %.4f  Var/n %.6f"%(E2,E1*E1,E2-E1*E1,(E2-E1*E1)/n))
# hand: leading n^2 coefficient
print("coef n^2: disj*2*p4/n^2 = %.6f  vs (E)^2/n^2 = %.6f"%(2*disj*p4/n**2,(E1/n)**2))
print("E1/n %.6f"%(E1/n))
