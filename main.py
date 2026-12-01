# negamax+TT+QS
import json,os,urllib.request as u
V=os.getenv("MAKEFUN_ENV_URL")
MATE=10**6
R=[i//4 for i in range(32)]
L=[(i%4)*2+R[i]%2 for i in range(32)]
r=range(32)
Y=(1,1,-1,-1)
H=(-1,1,-1,1)
S=[-1]*128
P=[-1]*128
for a in r:
 for b in range(4):
  c,d=R[a]+Y[b],L[a]+H[b]
  if 0<=c<8 and 0<=d<8:S[a*4+b]=c*4+d//2
  c+=Y[b];d+=H[b]
  if 0<=c<8 and 0<=d<8:P[a*4+b]=c*4+d//2
N=[chr(97+L[i])+str(R[i]+1)for i in r]
A=[0,0,40,90,160,260,420,700]
C={13,14,17,18}
B=[10000+A[R[i]]+90*(i in C)+130*(6>>i&1)for i in r]
W=[B[31-i]for i in r]
K=[30000+25*(min(L[i],7-L[i])+min(R[i],7-R[i]))for i in r]
bm=bk=wm=wk=0
side=0
quiet=0
gply=0
undo=[]
nodes=0
BUDGET=8000
TT={}
def Z(p):
 global bm,bk,wm,wk,side,quiet
 q=p.split();s=q[0];bm=bk=wm=wk=0
 for i,c in enumerate(s):
  if c=='b':bm|=1<<i
  elif c=='B':bk|=1<<i
  elif c=='w':wm|=1<<i
  elif c=='W':wk|=1<<i
 side=q[1]>'b';quiet=int(q[2]);undo.clear();TT.clear()
def Qd(kg):return(0,3)if kg else((0,1)if side==0 else(2,3))
def J(sq,kg,oc,th,pa,ca,ou):
 f,l=Qd(kg)
 a=False
 for d in range(f,l+1):
  t=P[sq*4+d]
  if t<0 or oc>>t&1:continue
  m=S[sq*4+d]
  if not th>>m&1:continue
  a=True;pa.append(t);ca.append(m)
  if not kg and(t>=28 if side==0 else t<4):ou.append((tuple(pa),tuple(ca),True))
  else:J(t,kg,oc&~(1<<m),th&~(1<<m),pa,ca,ou)
  pa.pop();ca.pop()
 if not a and ca:ou.append((tuple(pa),tuple(ca),False))
def G():
 m,k=(bm,bk)if side==0 else(wm,wk)
 th=(wm|wk)if side==0 else(bm|bk)
 oc=bm|bk|wm|wk
 ou=[];p=m|k
 while p:
  b=p&-p;s=b.bit_length()-1;p^=b
  J(s,(k>>s)&1,oc&~(1<<s),th,[s],[],ou)
 if ou:return ou
 p=m|k
 while p:
  b=p&-p;s=b.bit_length()-1;p^=b
  g=(k>>s)&1
  f,l=Qd(g)
  for d in range(f,l+1):
   t=S[s*4+d]
   if t>=0 and not oc>>t&1:ou.append(((s,t),(),not g and(t>=28 if side==0 else t<4)))
 return ou
def D(v):
 global bm,bk,wm,wk,side,quiet
 pa,ca,cr=v;f,t=pa[0],pa[-1]
 undo.append((bm,bk,wm,wk,side,quiet))
 x=0
 for c in ca:x|=1<<c
 if side==0:
  wm&=~x;wk&=~x;g=(bk>>f)&1;bm&=~(1<<f);bk&=~(1<<f)
  if cr or g:bk|=1<<t
  else:bm|=1<<t
 else:
  bm&=~x;bk&=~x;g=(wk>>f)&1;wm&=~(1<<f);wk&=~(1<<f)
  if cr or g:wk|=1<<t
  else:wm|=1<<t
 quiet=0 if ca else quiet+1;side^=1
def U():
 global bm,bk,wm,wk,side,quiet
 bm,bk,wm,wk,side,quiet=undo.pop()
def E():
 s=0
 for m,T,g in((bm,B,1),(bk,K,1),(wm,W,-1),(wk,K,-1)):
  while m:
   b=m&-m;i=b.bit_length()-1;m^=b;s+=g*T[i]
 h=0x77777777
 s+=45*((bm&bm>>1&h).bit_count()-(wm&wm>>1&h).bit_count())
 o=bm|bk|wm|wk
 s+=260*(((bm&0x0E000000)&~(o>>3)|(bm&0x0F000000)&~(o>>4)).bit_count()-((wm&0xF0)&~(o<<4)|(wm&0x70)&~(o<<3)).bit_count())
 return s if side==0 else -s
def O(v):v.sort(key=lambda m:(-len(m[1]),-sum(100+200*((bk|wk)>>c&1)for c in m[1]),not m[2]))
def X(d,a,b,p,q=0):
 global nodes
 nodes+=1
 if nodes>BUDGET:return 0
 if quiet>=40 or gply+p>=400:return 0
 v=G()
 if not v:return -MATE+p
 t=None
 if d<=0:
  if not v[0][1]or q>=12:return E()
 else:
  k=(bm,bk,wm,wk,side,quiet);e=TT.get(k)
  if e is not None and e[0]>=d:
   _,z,f,y=e
   if f==0:return z
   if f==1 and z>a:a=z
   elif f==-1 and z<b:b=z
   if a>=b:return z
   t=y
 O(v)
 if t is not None and t in v:v.remove(t);v.insert(0,t)
 s=-MATE-1;y=v[0];a0=a
 for mv in v:
  if d<=0 and not mv[1]:break
  D(mv);z=-X(d-1,-b,-a,p+1,q+1 if d<=0 else 0);U()
  if nodes>BUDGET:return 0
  if z>s:s=z;y=mv
  if z>a:a=z
  if a>=b:break
 if d>0 and len(TT)<4e5:TT[k]=(d,s,(s>=b)-(s<=a0),y)
 return s
def C():
 global nodes
 v=G()
 if len(v)==1:return v[0]
 O(v);b=v[0];nodes=0
 for d in range(2,30,2):
  w=[b]+[m for m in v if m!=b];s=-MATE-1;y=b;a=-MATE-1
  for mv in w:
   D(mv);z=-X(d-1,-MATE,-a,1);U()
   if nodes>BUDGET:break
   if z>s:s=z;y=mv
   if z>a:a=z
  if nodes>BUDGET:break
  b=y;v=w
 return b
def Q(a,b):return json.load(u.urlopen(u.Request(V+a,data=json.dumps(b).encode())))
def main():
 global gply
 g=Q("/game",{})
 while g["status"]!="done":
  while g["status"]=="your_move":
   Z(g["position"]);gply=g["plies"];s="".join(N[x]for x in C()[0])
   if s not in(l:=g["legal_moves"]):s=l[0]
   g=Q("/move",{"game":g["game"],"move":s})
  g=Q("/game",{})
if __name__=="__main__":main()
