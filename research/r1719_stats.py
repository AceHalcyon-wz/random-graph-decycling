
import sys,math,json
sys.stdout.reconfigure(encoding='utf-8')
R4=[1.1688,1.1864,1.1946,1.1741,1.1765,1.1871,1.1930,1.1973,1.2053,1.1810,1.1881,1.1999,1.1647,1.2004,1.2139]
R3=[1.2790,1.2680,1.2640,1.2612,1.2619,1.2633,1.2627,1.2488]
def st(v):
    n=len(v); m=sum(v)/n; sd=(sum((x-m)**2 for x in v)/(n-1))**0.5
    return m,sd,sd/n**0.5
print('d4',st(R4)); print('d3',st(R3))
H3=-(1/3)*math.log(1/3)-(2/3)*math.log(2/3)
H4=-(1/4)*math.log(1/4)-(3/4)*math.log(3/4)
r4=0.348832096; r3=0.127424278
print('H(1/3)=%.9f  H(1/4)=%.9f'%(H3,H4))
print('d4 H-r = %.9f   d3 H-r = %.9f'%(H3-r4,H4-r3))
