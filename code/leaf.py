"""The four new-snake species in the public sightings: were they searched, and what do they show?"""
from search import *
import pickle
R=pickle.load(open('res_Squamata.pkl','rb')); s=S['Squamata']; G=load(s['id'])
for o in R:
    if any(k in o['name'] for k in ('Phyllorhynchus','Sonora','Chionactis','Trimorphodon','Rena ','Leptotyphlops','Coleonyx','Tantilla')): print('searched: %s n %d Moon S %.1f best period %.2f S %.1f phi %.1f'%(o['name'],o['n'],o['moon'],o['best'],o['Sbest'],o['phi']))
for tid,nm,*_ in s['sp']:
    if any(k in nm for k in ('Phyllorhynchus','Sonora occ','Sonora ann','Trimorphodon','Chionactis')):
        n=load(tid); print('in list',nm,tid,None if n is None else int(n.sum()))
