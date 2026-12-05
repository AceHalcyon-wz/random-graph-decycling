
p='research/r1627_tokens.py'
s=open(p,encoding='utf-8').read()
bad=[l for l in s.split('\n') if 'CT3SQ4' in l][0]
s=s.replace(bad,'')
open(p,'w',encoding='utf-8').write(s)
print('removed:',bad.strip()[:60])
