# -*- coding: utf-8 -*-
# R1664 diagnostic: AB conventions (Sigma1 vs Sigma(c-1) vs SigmaC(c,2)), u-law under pf / unfiltered,
# and the R1840 identity under pf-conditioning.
import sys, math, random, json
sys.stdout.reconfigure(encoding='utf-8')

def stats(n,d,k,rng):
    Astub=list(range(k))*d; Bstub=list(range(k,n))*d
    dk=len(Astub); dm=len(Bstub)
    rng.shuffle(Bstub); rng.shuffle(Astub)
    ch=Astub[:dm]; left=Astub[dm:]
    ab={}
    for i in range(dm):
        key=Bstub[i]*k+ch[i]; ab[key]=ab.get(key,0)+1
    s1=0; s2=0; s3=0.0
    for c in ab.values():
        if c>=2: s1+=1
        if c>=2: s2+=c-1
        s3+=c*(c-1)/2.0
    # per-vertex AA slot counts u_a and per-b collision pairs
    ucnt=[0]*k
    for a in left: ucnt[a]+=1
    sc2u=sum(c*(c-1)//2 for c in ucnt)
    rng.shuffle(left)
    par=list(range(k))
    def find(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    L=len(left)
    for i in range(0,L,2):
        a=find(left[i]); b=find(left[i+1])
        if a!=b: par[a]=b
    vc={}; ec={}
    for w in range(k):
        r=find(w); vc[r]=vc.get(r,0)+1
    for i in range(0,L,2):
        r=find(left[i]); ec[r]=ec.get(r,0)+1
    pf=all(ec.get(r,0)==c for r,c in vc.items())
    return pf,s1,s2,s3,sc2u,ucnt

def hyper_pred(n,d,k):
    dk=d*k; m=n-k; km=k*m
    tot=math.comb(dk,d)
    p2=sum(math.comb(d,j)*math.comb(dk-d,d-j) for j in range(2,d+1))/tot
    return km*p2, km*p2, p2

out=[]
for (n,d) in ((12,4),(15,4),(18,4),(24,4),(30,4),(16,3)):
    k=(d*n)//(2*d-2)
    if (2*d-2)*k!=d*n: k=(d*n)//(2*d-2)
    rng=random.Random(20261025+7*n)
    G=150000 if d==4 else 400000
    acc=dict(tot=G,npf=0)
    keys=['s1','s2','s3','sc2','s1f','s2f','s3f','sc2f']
    for kk in keys: acc[kk]=0.0
    uh=[0]*(d+1); uhf=[0]*(d+1); nuf=[0]*(d+1)
    for _ in range(G):
        pf,s1,s2,s3,sc2u,ucnt=stats(n,d,k,rng)
        acc['s1']+=s1; acc['s2']+=s2; acc['s3']+=s3; acc['sc2']+=sc2u
        for c in ucnt: uh[c]+=1
        if pf:
            acc['npf']+=1; acc['s1f']+=s1; acc['s2f']+=s2; acc['s3f']+=s3; acc['sc2f']+=sc2u
            for c in ucnt: uhf[c]+=1
    nh=(n)*d  # total slots counted = k*d
    tot_u=sum(uh)
    h1,h2,p2=hyper_pred(n,d,k)
    row=dict(n=n,d=d,k=k,m=n-k,G=G,npf=acc['npf'],Ppf=acc['npf']/G,
        AB1_unf=acc['s1']/G, AB2_unf=acc['s2']/G, AB3_unf=acc['s3']/G,
        Sc2u_unf=acc['sc2']/G,
        AB1_pf=acc['s1f']/max(npf:=acc['npf'],1), AB2_pf=acc['s2f']/max(npf,1),
        AB3_pf=acc['s3f']/max(npf,1), Sc2u_pf=acc['sc2f']/max(npf,1),
        hyper_AB1=h1,
        u_unf=[uh[c]/tot_u for c in range(d+1)],
        u_pf=[uhf[c]/max(sum(uhf),1) for c in range(d+1)])
    # R1840 identity check: E[sum_ab C(n_ba,2)] vs ((d-1)/(dm-1)) E[sum_a C(u_a,2)]
    dm=d*(n-k)
    row['identity_ratio_pf']=(acc['s3f']/max(npf,1))/(((d-1)/(dm-1))*(acc['sc2f']/max(npf,1)))
    row['identity_ratio_unf']=(acc['s3']/G)/(((d-1)/(dm-1))*(acc['sc2']/G))
    out.append(row)
    print(json.dumps({kk:row[kk] for kk in ('n','d','k','Ppf','AB1_unf','AB2_unf','hyper_AB1','AB1_pf','AB2_pf','Sc2u_pf','identity_ratio_pf','identity_ratio_unf','u_unf','u_pf')},ensure_ascii=False))
json.dump(out,open('logs/r1849_abconv.json','w'),indent=1)
