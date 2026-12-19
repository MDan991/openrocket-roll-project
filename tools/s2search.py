import json,sys,time,urllib.request,urllib.parse
qs=sys.argv[1:]
seen=set()
for q in qs:
  url='https://api.semanticscholar.org/graph/v1/paper/search?'+urllib.parse.urlencode({'query':q,'limit':40,'fields':'title,year,venue,externalIds,citationCount,openAccessPdf,abstract'})
  for attempt in range(6):
    try:
      d=json.load(urllib.request.urlopen(url,timeout=30)); break
    except Exception as e:
      time.sleep(10*(attempt+1)); d=None
  print('===',q, '' if d else 'FAILED')
  if not d: continue
  for p in d.get('data',[]):
    t=p['title'];a=(p.get('abstract') or '')
    if p['paperId'] in seen: continue
    if not any(k in (t+a).lower() for k in ['roll','openrocket','spin','cant']): continue
    seen.add(p['paperId'])
    oa=(p.get('openAccessPdf') or {}).get('url') or ''
    print(p.get('year'),'|',t[:110],'|',(p.get('venue') or '')[:35],'|',(p.get('externalIds') or {}).get('DOI',''),'|',oa[:90])
    if a and ('roll' in a.lower()) : print('    ABS:',a[:400].replace('\n',' '))
  time.sleep(6)
