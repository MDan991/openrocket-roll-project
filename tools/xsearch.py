import sys,json,urllib.request,urllib.parse
for q in sys.argv[1:]:
    u="https://api.crossref.org/works?rows=3&query.bibliographic="+urllib.parse.quote(q)
    for m in json.load(urllib.request.urlopen(u,timeout=30))['message']['items']:
        au="; ".join(a.get('family','') for a in m.get('author',[]))
        print(q[:30],"=>",m['DOI'],"|",m.get('title',[''])[0][:110],"|",au,"|",(m.get('container-title') or [''])[0],m.get('volume'),m.get('issue'),m.get('page'),m.get('issued',{}).get('date-parts'))
    print('--')
