import json,math,os
from statistics import median as D
R=range;I="insufficient_data"
def q(x,p):
 x=sorted(x);i=(len(x)-1)*p;a=int(i);b=min(a+1,len(x)-1);return x[a]+(x[b]-x[a])*(i-a)
def S(t,v):
 lv=[math.log(x) for x in v];n=len(lv)
 sv=sorted(lv);g,gi=max((sv[i+1]-sv[i],i) for i in R(n-1))
 at,av=t,lv
 if g>=0.35:
  th=(sv[gi]+sv[gi+1])/2
  lo=[(t[i],lv[i]) for i in R(n) if lv[i]<=th];hi=[(t[i],lv[i]) for i in R(n) if lv[i]>th]
  lt=[x[0] for x in lo];ht=[x[0] for x in hi]
  ok=len(hi)>=4 and len(lo)<=0.97*n
  if ok and lo and hi:
   if max(lt)<min(ht) and len(lo)>=6 and lt[-1]-lt[0]>=10 and ht[-1]-ht[0]>=14:ok=False
   mh=max(ht);af=[x for x in lt if x>mh]
   if len(af)>=6 and af[-1]-af[0]>=10 and min(ht)>min(lt):ok=False
  if ok:at=ht;av=[x[1] for x in hi]
 m=len(av)
 if m<15 or at[-1]-at[0]<14:return I,None
 sm=[D(av[max(0,i-2):i+3]) for i in R(m)]
 res=[av[i]-sm[i] for i in R(m)];mr=D(res)
 thr=max(4*1.4826*D([abs(r-mr) for r in res]),0.11)
 cl=[q(av[i*m//12:(i+1)*m//12],.25) for i in R(12)]
 bs=D(cl[:4]);fn=D(cl[8:]);dl=fn-bs
 eh=q(av[:m//2],.75)
 E=lambda i:sm[i]>bs+thr
 tl=0
 for i in R(m-1,-1,-1):
  if E(i):tl+=1
  else:break
 if 2<=tl<=5:
  ft=at[m-tl];lp=at[m-tl-1] if m-tl>0 else at[0]
  if at[-1]-(lp+ft)/2<7:
   if D(av[m-tl:])<=eh+thr or (ft-lp>10 and av[-1]<av[m-tl]-thr):pass
   elif dl>thr and m-tl>=22:pass
   else:return I,None
 i=0
 while i<m:
  if E(i):
   j=i
   while j<m and E(j):j+=1
   pk=max(sm[i:j])
   if j-i>=2 and at[j-1]-at[i]>=1 and any(sm[k]<=bs+thr for k in R(j,m)) and fn<=bs+0.5*(pk-bs) and i>=6 and at[i]-at[0]>=10 and at[-1]-at[i]>=14:
    k=i
    while k>0 and sm[k-1]>bs+thr:k-=1
    return "spike_recovery",(at[k-1]+at[k])/2 if k>0 else at[k]
   i=j
  else:i+=1
 if dl<=thr:return "no_change",None
 P=[0.0];P2=[0.0];Pt=[0.0];Ptt=[0.0];Pty=[0.0]
 for x,y in zip(at,sm):
  P.append(P[-1]+y);P2.append(P2[-1]+y*y);Pt.append(Pt[-1]+x);Ptt.append(Ptt[-1]+x*x);Pty.append(Pty[-1]+x*y)
 def ss(a,b):
  s=P[b]-P[a];return (P2[b]-P2[a])-s*s/(b-a)
 def sl(a,b):
  n2=b-a;sy=P[b]-P[a];st2=Pt[b]-Pt[a];dn=(Ptt[b]-Ptt[a])-st2*st2/n2
  return ss(a,b)-((Pty[b]-Pty[a])-st2*sy/n2)**2/dn if dn>0 else ss(a,b)
 s=min(R(6,m-6),key=lambda k:ss(0,k)+ss(k,m))
 a=s
 while a>0 and sm[a-1]>bs+0.5*thr:a-=1
 b=s
 while b<m-1 and sm[b]<fn-0.5*thr:b+=1
 if at[b]-at[a]<=max(7,0.25*(at[-1]-at[a])) and cl[11]-cl[8]<=thr:
  k=s
  while k>0 and sm[k-1]>bs+thr:k-=1
  return "step_stable",(at[k-1]+at[k])/2 if k>0 else at[k]
 k=min(R(6,m-6),key=lambda i:sl(0,i)+sl(i,m))
 lv2=bs+0.2*dl;j=m-1
 while j>0 and sm[j]>lv2:j-=1
 return "sustained_rise",min((at[k-1]+at[k])/2,(at[j]+at[j+1])/2 if j<m-1 else at[j])
idir=os.getenv("MAKEFUN_INPUT_DIR","/input");odir=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
os.makedirs(odir,exist_ok=True)
for f in sorted(os.listdir(idir)):
 if not f.endswith(".in"):continue
 try:
  d=json.load(open(os.path.join(idir,f)));lab,on=S(d["timestamps"],d["values"])
 except Exception:lab,on="no_change",None
 open(os.path.join(odir,f[:-3]+".out"),"w").write(json.dumps({"label":lab,"onset_time":on})+"\n")
