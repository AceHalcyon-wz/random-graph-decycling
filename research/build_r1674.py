
import json, sys
p='D:/Users/15272/Desktop/AI4MATH/research/r1674_blocks.json'
o=json.load(open(p,encoding='utf-8'))
blocks=[o['body'],o['ledger'],o['appendix'],o['append']]
blocks=[b.replace('%BT%',chr(96)) for b in blocks]
for i,b in enumerate(blocks):
    assert '\n' not in b and '\r' not in b, ('LF/CR in block',i)
    assert '@' not in b, ('at in block',i)
    assert b.count('$')%2==0, ('odd $',i,b.count('$'))
assert blocks[0].startswith('**R1674（'), blocks[0][:40]
assert blocks[1].count('|')==4 and blocks[2].count('|')==4, (blocks[1].count('|'),blocks[2].count('|'))
assert blocks[1].startswith('| R1674 | '), blocks[1][:30]
assert blocks[2].startswith('| R1674 | 见正文'), blocks[2][:30]
txt=('\n@@@\n').join(blocks)
open('D:/Users/15272/Desktop/AI4MATH/research/r1674_text.txt','w',encoding='utf-8',newline='').write(txt)
print('lens',[len(b) for b in blocks])
print('ok')
