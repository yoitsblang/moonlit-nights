import re,sys
src=open('gbif_snake.py',encoding='utf8').read().split("FAM=[")[0]; exec(src)
for t in ('Scaphiopus couchii','Spea bombifrons','Spea multiplicata','Anaxyrus punctatus','Anaxyrus cognatus','Anaxyrus woodhousii'):
    print(t,'plain count of days: moonlit %d, %.3f of expected; dark %d, %.3f'%people({s:gt.days(t,s) for s in C} if True else 0))
