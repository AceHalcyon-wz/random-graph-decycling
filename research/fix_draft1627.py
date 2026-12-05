
p='research/r1627_draft.md'
s=open(p,encoding='utf-8').read()
s=s.replace('$$ex$$','$\\mathrm{exc}$')
s=s.replace('两者在 $n\\approx40$ 处恰好交叉','两者在 $n\\approx60$ 处交叉')
open(p,'w',encoding='utf-8').write(s)
print('fixed', s.count('$$ex$$'), s.count('n\\\\approx60'))
