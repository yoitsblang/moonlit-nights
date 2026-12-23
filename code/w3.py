from within import *
import sys; B=[t for t in TOAD if os.path.exists(f'times/{t}.csv')]; k=sys.argv[1]
if k=='a': report('night snakes against toads',SN,B)
if k=='b':
    for t in SN: report(t+' against toads',[t],B,10)
if k=='c': report('night snakes against gecko',SN,['Coleonyx variegatus'],10); report('gecko against toads',['Coleonyx variegatus'],B,10)
