from pathlib import Path
import pandas as pd,urllib.request as req,json,sys,hashlib,openpyxl
R=Path(__file__).resolve().parents[1];B=R.parent
(R/'weather_raw').mkdir(exist_ok=True)
src='raw/figshare/extracted/Briwecs_data/metadata/BRIWECS_location_coordinates.csv'
a=pd.read_csv(B/src);assert set(a.Location)==set('GGE HAN KAL KIE QLB RHH'.split())
a['source']=src;a['level']='site';a['evidence']='Figshare 27910269.v1, Long and Lat'
ws=[]
for p in sorted((B/'Phase4_Agronomic_Deepening').rglob('*162_WWYL_RPT.xlsx')):
 d=openpyxl.load_workbook(p,read_only=True)
 header=' '.join(str(c) for r in d['Data'].iter_rows(max_row=12,values_only=True) for c in r)
 assert all(s in header for s in ['EXP162','PCFS','LOC04'])
 ws.append(p.name)
assert len(ws)==4
a.loc[len(a)]=['PCFS',-(117+11/60+59.3/3600),46+45/60+36.2/3600,'https://www.sciencedirect.com/science/article/abs/pii/S0168169923000972','farm reference only, not EXP162 plot GPS','46°45′36.2″ N 117°11′59.3″ W, 2021 wheat trial. EXP162 LOC04 PCFS confirmed in Data sheet: '+' '.join(ws)+' https://striperust.wsu.edu/nursery-data/']
a.to_csv(R/'audit/Site_Coordinates_Audit.csv',index=False,encoding='utf-8-sig')
c=pd.read_csv(B/'JPDP/data/BRIWECS_Expanded_Strict.csv')
sites=sorted(set(zip(c.Location,c.Year)))+[('PCFS',y) for y in range(2023,2027)]
assert len(sites)==25
for loc,y in sites:
 s=a.set_index('Location').loc[loc]
 url=f'https://power.larc.nasa.gov/api/temporal/daily/point?parameters=PRECTOTCORR,T2M,T2M_MAX,RH2M&community=AG&longitude={s.Long}&latitude={s.Lat}&start={y}0401&end={y}0731&format=JSON&time-standard=LST'
 file=R/f'weather_raw/{loc}_{y}.json'
 try:
  raw=file.read_bytes() if file.exists() else req.urlopen(url,timeout=45).read()
  data=json.loads(raw)['properties']['parameter']
  dates=pd.date_range(f'{y}-04-01',f'{y}-07-31').strftime('%Y%m%d')
  for k in ['PRECTOTCORR','T2M','T2M_MAX','RH2M']:assert set(data[k])==set(dates) and min(data[k].values())>-900
  if not file.exists():file.write_bytes(raw)
  print(file.name,len(raw),flush=True)
 except Exception as ex:
  msg=f'{url}\n{type(ex).__name__}: {ex}\n'
  if hasattr(ex,'read'):msg+=str(ex.read()[:400])
  (R/'audit/POWER_access.log').open('a',encoding='utf8').write(msg+'\n')
  sys.exit(msg)
