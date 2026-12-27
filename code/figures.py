# Redraws both figures. Figure 1 re-runs two copies (about a minute); Figure 2 reads ../results.
from proto import *
from PIL import Image
import numpy as np, json, os, tempfile, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'#191919','axes.labelcolor':'#191919'})
tmp=tempfile.mkdtemp()
for n,h in (('hole',3),('nohole',0)):
    run('++-++',slow(.1,ds=.05,dc=.06,T=.01,rs=150,rc=600),[(0,0,h)] if h else [],t=6,s=2,h0=.1,relax=600,R=14,every=8,NX=160,NY=72,seed=1,out=f'{tmp}/{n}')
def tile(n,k,l):
    a=np.asarray(Image.open(f'{tmp}/{n}_{k}.ppm'));return a[(l//2)*72:(l//2)*72+72,(l%2)*160:(l%2)*160+160]
cols=[('0','start'),('9','pulled long'),('10','cut in the middle'),('f','released')]
rows=[('hole',1,'with hole\nlayer 2  (+)'),('hole',2,'with hole\nlayer 3  (−)'),('hole',3,'with hole\nlayer 4  (+)'),('nohole',2,'no hole\nlayer 3  (−)')]
f,ax=plt.subplots(4,4,figsize=(10,5.1),gridspec_kw=dict(wspace=.03,hspace=.05,left=.115,right=.995,top=.94,bottom=.01))
for i,(n,l,t) in enumerate(rows):
    for j,(k,c) in enumerate(cols):
        a=ax[i,j];a.imshow(tile(n,k,l),interpolation='bilinear');a.set_xticks([]);a.set_yticks([])
        for s in a.spines.values(): s.set_color('#cccccc');s.set_linewidth(.8)
        if i==0: a.set_title(c,fontsize=11)
        if j==0: a.set_ylabel(t,rotation=0,ha='right',va='center',fontsize=9.5,labelpad=8)
f.savefig('../figures/copying.png',dpi=170);plt.close(f)
W=['+++','++-','+-+','+--','-++','-+-','--+','---'];lab=lambda x:''.join('+' if h>.8 and abs(q+1)<.1 else '-' if h<-.8 and abs(q+1)<.1 else '?' for h,q in x)
pull={j[0][1:4]:[lab(d) for d in r] for j,r in json.load(open('../results/fast_pull.json')) if j[1]==40}
cut={j[0][1:4]:r for j,r in json.load(open('../results/fast_cut.json')) if j[2]==40}
slow_={w:None for w in W}
for l in open('../results/words.jsonl'):
    r=json.loads(l);w=r['w'][1:4]
    if r['seed']==1: slow_[w]=[''.join(c if x==1 else '?' for c,x in zip(w,d)) for d in r['letters']]
C={'+':'#257de0','-':'#f47230','?':'#ffffff'}
f,ax=plt.subplots(figsize=(9.2,4.6));ax.set_xlim(-.2,16.4);ax.set_ylim(8.0,-1.7);ax.axis('off')
def word(x,y,w):
    for i,c in enumerate(w):
        ax.add_patch(plt.Rectangle((x+i*.62,y+.14),.56,.72,fc=C[c],ec='#8a8a8a' if c=='?' else C[c],lw=1,ls='--' if c=='?' else '-'))
        ax.text(x+i*.62+.28,y+.5,{'?':'×','-':'−','+':'+'}[c],ha='center',va='center',color='white' if c=='+' else '#191919',fontsize=11,fontweight='bold')
for x,h in [(0,'parent'),(3,'slow copy'),(7.6,'fast pull'),(12.2,'fast cut')]: ax.text(x,-1.0,h,fontsize=11.5,fontweight='bold')
for x in (3,7.6,12.2): ax.text(x,-.35,'daughter 1',fontsize=9,color='#666666');ax.text(x+2.1,-.35,'daughter 2',fontsize=9,color='#666666')
for i,w in enumerate(W):
    word(0,i,w)
    for x,T in ((3,slow_),(7.6,pull),(12.2,cut)): word(x,i,T[w][0]);word(x+2.1,i,T[w][1])
f.savefig('../figures/letter_rule.png',dpi=170,bbox_inches='tight',facecolor='white')
