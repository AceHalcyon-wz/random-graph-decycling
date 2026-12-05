
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
raw=open('随机图去环数.md','rb').read()
L=raw.split(b'\n')
print('bytes',len(raw),'lines',len(L),'CR',raw.count(b'\r'))
def show(pat,tag):
    pb=pat.encode('utf-8')
    hits=[(i+1,l.decode('utf-8')) for i,l in enumerate(L) if l.startswith(pb)]
    print('%s: %d hit(s)'%(tag,len(hits)))
    for ln,t in hits: print('  line %d len %d chars | %s ... %s'%(ln,len(t),t[:50],t[-40:]))
show('**R1627','body'); show('| R1627 | (A4)','ledger'); show('| R1627 | 见正文','appendix')
print('R1627 occurrences total',raw.count(b'R1627'))
print('@@ leftover',raw.count(b'@@'))
nums=[int(m.group(1)) for m in re.finditer(rb'^\*\*R(\d+)\xef\xbc\x88',raw,re.M)]
print('R body titles',len(nums),'unique',len(set(nums)),'max',max(nums),'dups',[n for n in set(nums) if nums.count(n)>1])
print('has 1627',1627 in nums)
for i in (1122,1123,1124,1501,1502,1503,2016,2017,2018):
    print(i,'->',L[i-1].decode('utf-8')[:66])
