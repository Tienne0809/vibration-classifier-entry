import json,os
from math import*
def M(a):
 a=sorted(a);n=len(a);return a[n//2]if n%2 else(a[n//2-1]+a[n//2])/2
def S(x):
 z=[x[0]]+x+[x[-1]];return[M(z[i-1:i+2])for i in range(1,len(z)-1)]
def G(k,u):
 if k==0:return u
 if k==1:return(1/(1+exp(-(u-.38)/.1))-.021884)/.976116
 if k==2:return .45 if u<.5 else .45+1.1*(u-.5)
 return u**.7
def J(T,Y,b,d):
 for i in range(len(T)):
  w=Y[i:i+20]
  if len(w)>=5 and M(w)>=b+.5*d:
   for j in range(i,len(T)):
    if Y[j]>=b+.5*d:return j
 return len(T)-1
def P(T,Y,E,J,K):
 B=None
 for k in K:
  L=len(T)-1 if k==4 else J
  for c in range(2,L+1):
   o=T[c];D=E-o
   if D<=0:continue
   n=sg=sgg=sy=sgy=syy=0
   for j in range(len(T)):
    t=T[j];v=1. if k==4 and t>=o else(0. if t<o else G(k,(t-o)/D));y=Y[j];n+=1;sg+=v;sgg+=v*v;sy+=y;sgy+=v*y;syy+=y*y
   d=n*sgg-sg*sg
   if d<=1e-12:continue
   b=(sy*sgg-sg*sgy)/d;dd=(n*sgy-sg*sy)/d
   if dd<=0:continue
   s=syy-b*sy-dd*sgy
   if B is None or s<B[0]:B=(s,o,k,b,dd)
 return B
def F(T,Y,b,e):
 d=e-b;m=len(T);E=T[-1];s=max(1,(m+149)//150);A=T[::s];W=Y[::s];K=(0,1,2,3,4)
 B=P(A,W,E,J(A,W,b,d),K)
 if not B:return("sustained_rise",(T[0]+E)/2)
 _,o,k,b0,d0=B
 H=[j for j in range(len(A)) if abs(W[j]-b0-d0*(1. if k==4 and A[j]>=o else(0. if A[j]<o else G(k,(A[j]-o)/(E-o)))))<=.2]
 if len(H)>=max(10,len(A)//2) and len(H)<len(A):
  A2=[A[j] for j in H];W2=[W[j] for j in H];B2=P(A2,W2,E,J(A2,W2,b,d),K)
  if B2:B=B2
 _,o,k,_,_=B
 return("step_stable",o)if k==4 else("sustained_rise",o)
def classify(t,v):
 n=len(t);X=[log10(z) for z in v];R=sorted(X);Q=[]
 for i in range(n-1):
  if i+1>=5 and n-i-1>=5:Q.append((R[i+1]-R[i],i))
 Q.sort(reverse=True);A=list(range(n))
 for g,i in Q:
  if g<.15:break
  c=(R[i]+R[i+1])/2;H=[j for j in range(n) if X[j]>=c];O=[j for j in range(n) if X[j]<c]
  if min(len(H),len(O))<5:continue
  h=[t[j] for j in H];w=[t[j] for j in O];l,u=min(h),max(h)
  f=sum(1 for z in w if l<z<u)/len(w)
  if(f>=.7 or g>=.75 or(u-l<14 and l>max(w)))and not(min(w)<l and u<max(w) and u-l<14 and len(H)<15):
   A=H;break
 T=[t[j] for j in A];X=[X[j] for j in A];m=len(T)
 if m<15 or T[-1]-T[0]<14:return("insufficient_data",None)
 Y=S(X);b=M(Y[:12]);e=M(Y[-10:])if m>19 else M(Y[m//2:]);d=e-b
 l=-1
 for i in range(m):
  if Y[i]<=b+.06:l=i
 if 0<=l<m-1:
  q=m-1-l
  if 2<=q<=5 and M(Y[l+1:])>=b+.12 and all(y<b+.14 for y in Y[:l+1]) and T[-1]-(T[l]+T[l+1])/2<7:
   return("insufficient_data",None)
 R=[];s=None
 for i in range(m):
  if X[i]>=b+.14:
   if s is None:s=i
  else:
   if s is not None:R.append([s,i-1]);s=None
 if s is not None:R.append([s,m-1])
 D=[]
 for r in R:
  if D and T[r[0]]-T[D[-1][1]]<=2.:D[-1][1]=r[1]
  else:D.append(r)
 B=None
 for r0,r1 in D:
  if r1-r0+1<2 or r1>=m-1:continue
  p=min(max(X[r0:r1+1])-b,.5)
  if p<.14 or d>.6*p:continue
  if sum(1 for i in range(r0,r1+1) if X[i]>=b+.4*p)<2:continue
  a=[Y[i] for i in range(m) if T[i]>=T[r1]+4.]
  if len(a)<2 or M(a)>b+.3*p:continue
  h=b+.35*p;j=r0
  while j>0 and Y[j-1]>h:j-=1
  if j>=6 and T[j-1]-T[0]>=10 and T[j]-T[j-1]<5:
   if B is None or p>B[0]:B=(p,(T[j-1]+T[j])/2)
 if B:return("spike_recovery",B[1])
 if max(Y)-b<.09 or d<.06:return("no_change",None)
 return F(T,Y,b,e)
def main():
 i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(o,exist_ok=True)
 for n in sorted(os.listdir(i)):
  if n.endswith(".in"):
   d=json.load(open(i+"/"+n));l,a=classify(d["timestamps"],d["values"])
   open(o+"/"+n[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":a if a is None else float(a)})+"\n")
if __name__=="__main__":main()
