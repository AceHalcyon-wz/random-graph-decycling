exec(open('research/r1569a_support.py').read().split('n,E=cube()')[0])
n,E=cube()
print('n',n,'m',len(E),'D',2*n-len(E))
cnt,d=classify(n,E,0,3,5)
print('d',d)
for k in sorted(cnt, key=lambda x:-cnt[x]):
    print(k, cnt[k])