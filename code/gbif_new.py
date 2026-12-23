"""Fetch museum dates for three more night snakes, then the same evening-Moon test. usage: gbif_new.py"""
import re
src=open('gbif_get3.py',encoding='utf8').read()
new="N={'Phyllorhynchus':'GENUS','Chionactis':'GENUS','Sonora occipitalis':'SPECIES','Sonora annulata':'SPECIES','Trimorphodon':'GENUS'}"
exec(re.sub(r"N=\{.*?\}",new,src,count=1,flags=re.S))
