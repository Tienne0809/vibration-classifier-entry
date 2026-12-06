import os,json,glob
from math import log10
L="sustained_rise step_stable spike_recovery no_change insufficient_data".split()
def m(a):
 a=sorted(a);return a[len(a)//2]
def classify(t,v):
 y=[log10(x) for x in v];ys=sorted(y);n=len(y)
 k=max(range(2,max(3,n-3)),key=lambda i:ys[i+1]-ys[i])
 if ys[k+1]-ys[k]>.15:
  h=(ys[k]+ys[k+1])/2;md=m(ys[k+1:])-m(ys[:k+1])
  if md>.34 and (md>.75 or sum((y[j]>h)!=(y[j-1]>h) for j in range(1,n))!=1):
   t=[t[j] for j in range(n) if y[j]>h];y=[x for x in y if x>h];n=len(y)
 if n<15 or t[-1]-t[0]<14:return L[4],None
 s=[m(y[max(0,i-1):i+2]) for i in range(n)];b=m(s[:6]);d=[x-b for x in s]
 p=max(d);ip=d.index(p);e=m(s[-5:])-b;r=m(s[3*n//4:])-b
 if p<.09:return L[3],None
 lf=max(i for i in range(n) if d[i]<=.06)
 if 2<=n-1-lf<=5 and max(d[lf+1:])>=.12 and max(d[:lf+1])<.14:return L[4],None
 j=next((i for i in range(ip,n) if d[i]<=.06),n)
 if j<n and r<.45*p:
  i0=next((i for i in range(ip,-1,-1) if d[i]<=.06),-1)+1
  return L[2],(t[i0-1]+t[i0])/2 if i0 else t[0]
 if e<.06:return L[3],None
 i=n-1
 while i>0 and d[i-1]>.03:i-=1
 o=(t[i-1]+t[i])/2 if i else t[0]
 if e-(m(s[i+3:i+8])-b)<.3*e:return L[1],o
 for i in range(max(i,1),n-1):
  if s[i]-s[i-1]>=.3*e and s[i+1]>b+.25*e:return L[0],(t[i-1]+t[i])/2
 tc=next((t[i] for i in range(n) if d[i]>=.5*e),t[-1])
 return L[0],(tc-.4*t[-1])/.6
if __name__=="__main__":
 D,O=os.environ["MAKEFUN_INPUT_DIR"],os.environ["MAKEFUN_OUTPUT_DIR"];os.makedirs(O,exist_ok=True)
 for f in glob.glob(D+"/*.in"):
  z=json.load(open(f));a,b=classify(z["timestamps"],z["values"]);json.dump({"label":a,"onset_time":b},open(O+f[len(D):-3]+".out","w"))
