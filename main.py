import json,os
from math import log10 as L
from statistics import median as M
def classify(t,v):
 y=[L(x)for x in v];n=len(y);s=sorted(y);g=0;gi=0
 for i in range(n-1):
  d=s[i+1]-s[i]
  if d>g:g,gi=d,i
 th=None
 if g>=.5:th=(s[gi]+s[gi+1])/2
 else:
  ys=y[::max(1,n//5000)];c0,c1=s[0],s[-1]
  for _ in range(20):
   g0=[x for x in ys if abs(x-c0)<=abs(x-c1)];g1=[x for x in ys if abs(x-c0)>abs(x-c1)]
   if not g0 or not g1:break
   n0,n1=sum(g0)/len(g0),sum(g1)/len(g1)
   if abs(n0-c0)<1e-6 and abs(n1-c1)<1e-6:c0,c1=n0,n1;break
   c0,c1=n0,n1
  if c1-c0>=.35:
   cand=(c0+c1)/2;lo=[x for x in y if x<=cand];hi=[x for x in y if x>cand]
   if lo and hi and min(hi)-max(lo)>=.15:th=cand
 A=list(range(n))
 if th is not None:
  lo=[i for i in range(n)if y[i]<=th];hi=[i for i in range(n)if y[i]>th]
  if not(len(hi)>=7 and len(lo)>=6 and t[hi[-1]]-t[hi[0]]>=14 and t[lo[-1]]-t[lo[0]]>=10 and sum(1 for i in lo if t[i]>t[hi[0]])<=len(lo)//10)and len(hi)>=5:A=hi
 at=[t[i]for i in A];ay=[y[i]for i in A];m=len(A)
 if m<15 or at[-1]-at[0]<14:return"insufficient_data",None
 gl=[False]*m
 for i in range(m):
  nb=[ay[j]for j in(i-2,i-1,i+1,i+2)if 0<=j<m]
  if len(nb)>=2 and abs(ay[i]-M(nb))>.35 and max(nb)-min(nb)<.3:gl[i]=True
 C=[(at[i],ay[i],i)for i in range(m)if not gl[i]]
 base=M([c[1]for c in C])
 mk=[False]*len(C);i=0
 while i<len(C):
  if C[i][1]>base+.07:
   j=i
   while j<len(C)and C[j][1]>base+.03:j+=1
   run=C[i:j];gb=C[i][0]-C[i-1][0]if i>0 else 0
   if(gb>=5 or i==0)and len(run)<=8 and run[-1][0]-run[0][0]<=5 and j<len(C)and abs(C[j][1]-base)<=.05 and(len(run)==1 or(run[-1][1]<run[0][1]-.05 and run[0][1]>=max(c[1]for c in run)-.03)):
    for k in range(i,j):mk[k]=True
   i=j
  else:i+=1
 C=[c for k,c in enumerate(C)if not mk[k]]
 ct=[c[0]for c in C];cy=[c[1]for c in C];mc=len(C)
 dy=cy[:]
 for i in range(mc):dy[i]=M(cy[max(0,i-1):i+2])
 def gates(ap):
  return ap>=6 and at[ap-1]-at[0]>=10 and m-ap>=7 and at[-1]-at[ap]>=14
 E=.07
 B=min(40,mc);bl=[];bs=[]
 for k in range(B):
  a,b=k*mc//B,(k+1)*mc//B;bl.append(M(dy[a:b]));bs.append(a)
 def L1(a,b,p):return sum(abs(x-p)for x in bl[a:b])
 flat=L1(0,B,M(bl))
 bt=None
 for k in range(3,B-2):
  p,q=M(bl[:k]),M(bl[k:]);c=L1(0,k,p)+L1(k,B,q)
  if bt is None or c<bt[0]:bt=(c,k,p,q)
 sk=None;i=0
 while i<mc:
  if cy[i]>=base+E:
   b=i;na=1;dip=False
   while b+1<mc:
    if cy[b+1]>=base+E:b+=1;na+=1
    elif not dip and b+2<mc and cy[b+2]>=base+E:dip=True;b+=2;na+=1
    else:break
   if b+1<mc and i>=1 and((na>=4 if dip else na>=2)or(na==1 and cy[i]>=base+.15 and any(cy[j]>=base+.08 for j in range(max(0,i-4),min(mc,i+5))if j!=i))):
    pr=M(cy[max(0,i-12):i]);po=M(cy[b+1:b+11]);ef=(max(cy[i:b+1])+sorted(cy[i:b+1])[-2])/2-pr if na>=2 else M(cy[i:b+1])-pr
    if ef>=(.16 if na==1 else .1)and abs(po-pr)<=.45*ef+.03 and gates(C[i][2]):
     sc=ef*na
     if sk is None or sc>sk[0]:sk=(sc,(ct[i-1]+ct[i])/2 if i>0 else ct[0],i,b)
   i=b+1
  else:i+=1
 df=[abs(cy[i+1]-cy[i])for i in range(mc-1)]
 sigr=max(1.4826*M(df)/1.4142,.005)if df else .01
 rm=[M(cy[max(0,i-1):i+2])for i in range(mc)]
 def rise_onset(h,e,s0):
  Cc=e-h
  if Cc<.1:return None
  dl=max(.035,1.8*sigr);thi=h+max(dl,.12*Cc);tlo=h+max(.3*dl,.04*Cc)
  for i in range(mc):
   if rm[i]<thi:continue
   if ct[-1]-ct[i]<10:continue
   if any(tlo>rm[j]>h-.25 for j in range(i,mc)if ct[j]-ct[i]<=10):continue
   if not any(cy[j]>=h+min(.12,.35*Cc)for j in range(i,mc)if ct[j]-ct[i]<=40):continue
   bk=i;cum=0.0
   while bk>0:
    if rm[bk-1]>tlo:bk-=1;continue
    s=bk-1
    while s>0 and rm[s]<=tlo:s-=1
    if rm[s]<=tlo:break
    dsp=ct[bk-1]-ct[s]
    if dsp<=2.0 and cum+dsp<=3.0:cum+=dsp;bk=s;continue
    break
   while 0<bk and rm[bk-1]<h-.25:
    s=bk-1
    while s>0 and rm[s-1]<h-.25:s-=1
    if s>0 and rm[s-1]>tlo:
     bk=s
     while bk>0 and rm[bk-1]>tlo:bk-=1
    else:break
   on=(ct[bk-1]+ct[bk])/2 if 0<bk<mc else ct[bk]
   j=i
   if j>bk and rm[j]>rm[bk] and ct[j]>ct[bk]:on=min(on,ct[bk]-(rm[bk]-h)*(ct[j]-ct[bk])/(rm[j]-rm[bk]))
   on=max(on,ct[bk]-4)
   return on,C[bk][2]
  return None
 stepok=False
 if bt and bt[0]<flat:
  c,k,p,q=bt;a=bs[k]
  if q-p>=E and gates(C[a][2]):stepok=(k,p,q,a)
 if sk:
  if stepok:
   b1=sk[2]*B//mc;b2=min(B-1,sk[3]*B//mc)
   c3=L1(0,b1,M(bl[:b1])if b1 else M(bl))+L1(b1,b2+1,M(bl[b1:b2+1]))+L1(b2+1,B,M(bl[b2+1:])if b2+1<B else M(bl))
   if c3>=.95*bt[0]:sk=None
  if sk:return"spike_recovery",min(max(sk[1],t[0]),t[-1])
 if stepok:
  k,p,q,a=stepok;post=bl[k:];tr=max(1,len(post)//3)
  cl=max(M(post[-tr:])-M(post[:tr]),M(post[-3:])-M(post[:3])if len(post)>=6 else 0)
  if cl>=.1:
   ro=rise_onset(p,M(bl[-3:]),a)
   if ro:return"sustained_rise",min(max(ro[0],t[0]),t[-1])
  w=max(1,mc//B);j=max(range(max(1,a-w),min(mc,a+w)),key=lambda j:dy[j]-dy[j-1]);return"step_stable",min(max((ct[j-1]+ct[j])/2,t[0]),t[-1])
 pw=[0];pwx=[0];pwt=[0];pwtt=[0];pwtx=[0]
 for k in range(B):
  w=bs[k+1]-bs[k]if k+1<B else mc-bs[k];tm=ct[bs[k]]
  pw.append(pw[-1]+w);pwx.append(pwx[-1]+w*bl[k]);pwt.append(pwt[-1]+w*tm);pwtt.append(pwtt[-1]+w*tm*tm);pwtx.append(pwtx[-1]+w*tm*bl[k])
 bst=None
 for k in range(3,B-2):
  wl=pw[k];wr=pw[B]-pw[k]
  if wl<4 or wr<5:continue
  ml=pwx[k]/wl;cl=sum((bs[x+1]-bs[x]if x+1<B else mc-bs[x])*(bl[x]-ml)**2 for x in range(k))
  sw=wr;st=pwt[B]-pwt[k];sx=pwx[B]-pwx[k];stt=pwtt[B]-pwtt[k];stx=pwtx[B]-pwtx[k]
  dn=sw*stt-st*st
  if dn<=0:continue
  sl=(sw*stx-st*sx)/dn
  if sl<=0:continue
  ic=(sx-sl*st)/sw;cr=0
  for x in range(k,B):
   w=bs[x+1]-bs[x]if x+1<B else mc-bs[x];r=bl[x]-(ic+sl*ct[bs[x]]);cr+=w*r*r
  climb=(ic+sl*ct[-1])-ml;cost=cl+cr
  if climb>=.1 and(bst is None or cost<bst[0]):bst=(cost,k,ml)
 if bst:
  _,k,ml=bst;a=bs[k]
  if gates(C[a][2]):
   ro=rise_onset(ml,M(bl[-3:]),a)
   if ro and gates(ro[1]):return"sustained_rise",min(max(ro[0],t[0]),t[-1])
 for mt in range(2,6):
  if mc-mt<6:continue
  tl=dy[mc-mt:];pr=dy[:mc-mt];pm=M(pr);tm=M(tl)
  if min(tl)<pm+.1 or any(x>=tm-.03 for x in pr):continue
  if tl[-1]<tl[0]-.05 and ct[mc-mt]-ct[mc-mt-1]>10:continue
  ft=ct[mc-mt];pre=max((u for u in at if u<ft),default=None)
  if pre is not None and at[-1]-(pre+ft)/2<7:return"insufficient_data",None
 return"no_change",None
if __name__=="__main__":
 G=os.getenv;I=G("MAKEFUN_INPUT_DIR","/input");O=G("MAKEFUN_OUTPUT_DIR","/output")
 for f in os.listdir(I):
  if f.endswith(".in"):
   d=json.load(open(I+"/"+f))
   try:l,o=classify(d["timestamps"],d["values"])
   except Exception:l,o="no_change",None
   open(O+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":o}))
