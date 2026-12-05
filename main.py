import json,math,os
R=range;N='insufficient_data'
def Q(a,q):
 a=sorted(a);n=len(a);p=q*(n-1);i=int(p)
 return a[i]+(a[min(i+1,n-1)]-a[i])*(p-i)
def S(T,V):
 x=[math.log(v)for v in V];n=len(x);s=sorted(x);t=T;v=x
 g,i=max((s[i+1]-s[i],i)for i in R(n-1))
 if g>=.35 and 2<i<n-5:
  h=(s[i]+s[i+1])/2;L=[j for j in R(n)if x[j]<=h];H=[j for j in R(n)if x[j]>h]
  u=[j for j in L if T[j]>T[H[-1]]and x[j]>s[i+1]-.6]
  if not(T[L[-1]]<T[H[0]]and T[H[-1]]-T[H[0]]>=14 and(g<1 and len(L)>=6 and T[L[-1]]-T[L[0]]>=10 or g<1.6 and len(L)>=15 and len(H)>=15 and T[L[-1]]-T[L[0]]>=14))and not(len(u)>=3 and T[u[-1]]-T[u[0]]>=5)and((i+1)/n<=.65 or g>=1):
   t=[T[j]for j in H];v=[x[j]for j in H]
 m=len(t)
 if m<15 or t[-1]-t[0]<14:return N,None
 H=[v[i*m//12:(i+1)*m//12]for i in R(12)]
 l=[Q(c,.25)for c in H];E=Q(l[:4],.5);F=Q(l[-4:],.5);D=F-E
 G=min(Q([Q(h,.75)for h in H[:4]],.5),Q(v,.75))
 f=[abs(v[i+1]-v[i])for i in R(m-1)if t[i+1]-t[i]<3]
 M=max(.12,(2.62*Q(f,.5)if f else .25)/(m/12)**.5)
 y=[Q(v[max(0,i-2):i+3],.5)for i in R(m)]
 X=[0.]
 for z in v:X+=X[-1]+z,
 def P(k):return(t[k-1]+t[k])/2 if k else t[k]
 z=0
 while z<m and v[m-1-z]>G+M:z+=1
 if 2<=z<=5:
  e=t[m-z]
  if m>z and t[-1]-(t[m-z-1]+e)/2<7 and not any(all(q>E+M for q in l[i:i+3])for i in R(9))and max(l[:-1])<Q(v[m-z:],.5)-M/2 and v[-1]>=G+.3*(v[m-z]-G):return N,None
 i=0
 while i<m:
  if y[i]>G+M:
   j=i
   while j+1<m and y[j+1]>G+M:j+=1
   if j-i>=3 and t[j]-t[i]>=1.8:
    Z=max(v[i:j+1]);o=[y[k]for k in R(j+1,m)if t[k]<=t[j]+21]
    if Z-G>M and o and Q(o,.5)<G+.6*(Z-G)and D<=max(M,.55*(Z-E)):
     k=i
     while k and y[k-1]>G+.4*M and i-k<4:k-=1
     return'spike_recovery',P(k)
   i=j+1
  else:i+=1
 if D<=M:return'no_change',None
 s0=min(R(4,m-2),key=lambda s:-X[s]**2/s-(X[m]-X[s])**2/(m-s));o=t[s0]
 w=(next((t[i*m//12]for i in R(12)if l[i]>=E+.9*D),t[-1])-o)/(t[-1]-o)
 k15=max([k for k in R(m)if t[k]<=t[-1]-15]or[0])
 if w<=.45 and y[-1]-y[k15]<=.5*M:
  j=s0
  while j and y[j-1]>E+.35*D and t[s0]-t[j-1]<=12:j-=1
  return'step_stable',P(j)
 r=m/(t[-1]-t[0]);K=max(3,min(int(3*r),m//10+1));U=max(5,min(int(10*r),m//3+1));h=max(.3*D/(t[-1]-t[0]),.004);on=None
 for i in R(3,m):
  a=max(0,i-K);b=min(m-1,i+K)
  if(y[b]-y[a])/(t[b]-t[a])>h and y[i]<E+.35*D:
   j=min(i+U,m-1)
   if y[j]-y[i]>.25*D and(y[j]-y[i])/(t[j]-t[i])>h:on=P(i);break
 if on is None:on=P(s0)
 return'sustained_rise',on
if __name__=='__main__':
 I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(O,exist_ok=True)
 for f in os.listdir(I):
  if f[-3:]=='.in':
   d=json.loads(open(I+'/'+f).readline());L,on=S(d['timestamps'],d['values'])
   open(O+'/'+f[:-3]+'.out','w').write(json.dumps({'label':L,'onset_time':on and round(on,4)})+'\n')
