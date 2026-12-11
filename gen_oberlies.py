# generates the cluster-assimilation rules of Oberlies 2.2.1 (western MIA) as DiaSim disjunctions
import sys
sys.stdout.reconfigure(encoding='utf-8')
U=['p','b','t','d','ʈ','ɖ','c','ɟ','k','ɡ']            # unaspirated stops
A={'p':'pʰ','b':'bʰ','t':'tʰ','d':'dʰ','ʈ':'ʈʰ','ɖ':'ɖʰ','c':'cʰ','ɟ':'ɟʰ','k':'kʰ','ɡ':'ɡʰ'}
STOPS=U+[A[x] for x in U]; un={**{x:x for x in U},**{A[x]:x for x in U}}
NAS=['m','n','ɳ','ɲ']; SIB=['s','ʂ','ɕ']; APX=['r','l','j','w']
def rule(pairs,ctx=''):
    i=';'.join(a for a,b in pairs); o=';'.join(b for a,b in pairs)
    return '{'+i+'} > {'+o+'}'+(' / '+ctx if ctx else '')
out=[]
# O-c1 sibilant + stop > geminate with aspirated second member
out.append(('O2.2.1c1',rule([(z+' '+y, un[y]+' '+A[un[y]]) for z in SIB for y in STOPS])))
# O-c2 approximant + approximant: weaker assimilates to stronger (l > v > y > r)
power={'l':1,'w':2,'j':3,'r':4}
pp=[(a+' '+b, (a+' '+a) if power[a]<power[b] else (b+' '+b)) for a in APX for b in APX if a!=b]
out.append(('O2.2.1c2',rule(pp)))
# O-c3 approximant before stop/nasal/sibilant assimilates regressively (geminate; aspirate -> unasp+asp)
pairs=[]
for a in APX:
    for y in STOPS: pairs.append((a+' '+y, un[y]+' '+y))
    for y in NAS+SIB: pairs.append((a+' '+y, y+' '+y))
out.append(('O2.2.1c3',rule(pairs)))
# O-c4 approximant after stop/nasal/sibilant assimilates progressively
pairs=[]
for x in STOPS: 
    for a in APX: pairs.append((x+' '+a, un[x]+' '+x))
for x in NAS+SIB:
    for a in APX: pairs.append((x+' '+a, x+' '+x))
out.append(('O2.2.1c4',rule(pairs)))
# O-c5 stop + stop: first assimilates to the second
out.append(('O2.2.1c5',rule([(x+' '+y, un[y]+' '+y) for x in STOPS for y in STOPS if un[x]!=un[y]])))
# O-c6 stop + nasal: nasal assimilates to the stop; nasal + nasal: first to second
p6=[(x+' '+n, un[x]+' '+x) for x in STOPS for n in NAS]+[(n1+' '+n2, n2+' '+n2) for n1 in NAS for n2 in NAS if n1!=n2]
out.append(('O2.2.1c6',rule(p6)))
for k,r in out: print(k+'\t'+r)
