# -*- coding: utf-8 -*-
import re
data = open('随机图去环数.md','rb').read()
lines = data.split(b'\n')
print('bytes', len(data), 'lines', len(lines), 'CR', data.count(b'\r'))
def dec(i): return lines[i-1].decode('utf-8')
for i in (1117,1118,119,1063,1488,1489,1490,1996,1997,1998,1999):
    s = dec(i)
    print(i, 'len=%d' % len(s), repr(s[:60]))
# check new rows content
print('\n--- R1621 body length:', len(dec(1118)))
print('body ends with:', repr(dec(1118)[-120:]))
print('\n--- ledger 1490 starts:', repr(dec(1490)[:80]))
print('--- appendix 1999:', repr(dec(1999)[:200]))
# R-number inventory in body lines
nums = [re.match(r'\*\*(R\d{4})（', dec(i)) for i in range(1, len(lines)+1)]
got = [m.group(1) for m in nums if m]
print('\nR bodies:', len(got), 'dups:', [x for x in set(got) if got.count(x)>1])
print('last 6:', got[-6:])
