import sys,json,urllib.request
for d in sys.argv[1:]:
    try:
        m=json.load(urllib.request.urlopen("https://api.crossref.org/works/"+d,timeout=30))['message']
        au="; ".join((a.get('family','')+", "+a.get('given','')) for a in m.get('author',[]))
        print(d,"|",m.get('title',[''])[0],"|",au,"|",(m.get('container-title') or [''])[0],m.get('volume'),m.get('issue'),m.get('page'),m.get('article-number'),m.get('issued',{}).get('date-parts'),"| event:",(m.get('event') or {}).get('name'))
    except Exception as e: print(d,"ERROR",e)
