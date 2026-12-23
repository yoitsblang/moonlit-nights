import pickle,glob,csv,os; O='results/'; os.makedirs(O,exist_ok=True); n=0
with open(O+'world_museum.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f); w.writerow('group genus ratio_lit_to_dark low95 high95 z days_moonlit days_dark'.split())
    for g in 'Chiroptera Squamata Anura Rodentia Procellariiformes Caprimulgiformes Strigiformes Scorpiones Caudata'.split():
        for k,v in sorted(pickle.load(open(f'r2_genus_{g}.pkl','rb')).items()):
            if v: w.writerow([g,k]+['%.3f'%x for x in v[:4]]+[int(v[5]),int(v[6])]); n+=1
R={}; [R.update(pickle.load(open(f,'rb'))) for f in glob.glob('ss_genus_0_*.pkl')]
with open(O+'world_sightings.csv','w',newline='',encoding='utf8') as f:
    w=csv.writer(f); w.writerow('genus odds_ratio_lit_to_dark low95 high95 seen_moon_up seen_no_moon others_moon_up others_no_moon'.split()); [w.writerow([k]+['%.3f'%x for x in v[:3]]+list(v[4:8])) for k,v in sorted(R.items())]
print(n,len(R))
