"""All drawn paths and text of the first page of a PDF (vector figures), following embedded forms, as json. Arguments: file.pdf out.json. Needs pypdf; run with python3 -I on downloaded files."""
import sys,json
from pypdf import PdfReader
from pypdf.generic import ContentStream
r=PdfReader(sys.argv[1]); p=r.pages[0]
def mul(a,b): return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3],a[4]*b[0]+a[5]*b[2]+b[4],a[4]*b[1]+a[5]*b[3]+b[5])
out=[];txt=[];ops_seen={}
def run(content,res,ctm):
    st=[];lw=1;col=(0,);dash=0;sub=[];tm=tlm=(1,0,0,1,0,0)
    P=lambda x,y:(round(ctm[0]*x+ctm[2]*y+ctm[4],4),round(ctm[1]*x+ctm[3]*y+ctm[5],4))
    for a,o in ContentStream(content,r).operations:
        o=o.decode(); ops_seen[o]=ops_seen.get(o,0)+1
        if o=='q': st.append((ctm,lw,col,dash))
        elif o=='Q': ctm,lw,col,dash=st.pop()
        elif o=='cm': ctm=mul(tuple(map(float,a)),ctm)
        elif o=='w': lw=float(a[0])
        elif o=='d': dash=len(a[0]) and [float(v) for v in a[0]]
        elif o in('rg','RG','g','G','k','K','sc','scn','SC','SCN'): col=tuple(float(v) for v in a if not isinstance(v,str))
        elif o=='m': sub.append([P(*map(float,a))])
        elif o=='l': sub[-1].append(P(*map(float,a)))
        elif o=='c': sub[-1].append(P(*map(float,a[4:])))
        elif o in('v','y'): sub[-1].append(P(*map(float,a[2:])))
        elif o=='re':
            x,y,w,h=map(float,a); sub.append([P(x,y),P(x+w,y),P(x+w,y+h),P(x,y+h),P(x,y)])
        elif o=='h' and sub: sub[-1].append(sub[-1][0])
        elif o in('S','s','f','f*','F','B','B*','b','b*','n'):
            if o!='n': out.append([o,round(lw*abs(ctm[0]),3),col,sub,dash])
            sub=[]
        elif o=='Do':
            x=res['/XObject'][a[0]].get_object()
            if x['/Subtype']=='/Form':
                run(x,x.get('/Resources',res),mul(tuple(map(float,x.get('/Matrix',(1,0,0,1,0,0)))),ctm))
        elif o=='BT': tm=tlm=(1,0,0,1,0,0)
        elif o=='Tm': tm=tlm=tuple(map(float,a))
        elif o in('Td','TD'): tlm=mul((1,0,0,1,float(a[0]),float(a[1])),tlm); tm=tlm
        elif o in('Tj','TJ'):
            t=''.join(x if isinstance(x,str) else (x.decode('latin-1') if isinstance(x,bytes) else '') for x in (a[0] if o=='TJ' else [a[0]]))
            e=mul(tm,ctm); txt.append([t,round(e[4],2),round(e[5],2)])
run(p.get_contents(),p['/Resources'],(1,0,0,1,0,0))
json.dump({'paths':out,'text':txt},open(sys.argv[2],'w'))
print(sys.argv[2],len(out),len(txt))
