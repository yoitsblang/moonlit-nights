from within import *
import sys
B=[t for t in TOAD if os.path.exists(f'times/{t}.csv')]
if sys.argv[1]=='toads':
    for t in B: report('control: '+t,[t],[x for x in B if x!=t],10)
else:
    for t in SPA: report(t,[t],B,10)
