from exact import *
N=[[one,v+i*w],[v-i*w,u*u+v*v+w*w]]
def cgroups(a,d):
 S=[one]if a else[one,t,x,y]
 if not a:
  for o in ([u,u*v,u*w] if d else [one,u*u,v,w,v*v,v*w,w*w]):
   yield mod(o*gam*z[0])
  for shear,sign in [(b,1),(e,-1)]:
   for o in ([u,u*v,u*w]if d else[u*u,v+sign*m,w,v*v-m*m,v*w,w*w]):
    yield mod(o*shear*gam)
 for s in S:
  # G rank one, B-axis N=e1
  for l in ([u*v,u*w] if d else [u*u]):
   for j in range(2):
    yield mod(s*l*((b-2*m*z[0])*mv(L,r)[j]-e*mv(L,h)[j]))
    yield mod(s*l*z[0]*L[j][1])
    yield mod(s*l*z[0]*L[1][j])
  if d:
   for j in range(2):
    for k in range(2):yield mod(s*u*L[j][k]*z[0])
    for l in [mv(L,r)[j],bar(mv(L,r)[j])]:yield mod(s*u*l*b)
    for l in [mv(L,h)[j],bar(mv(L,h)[j])]:yield mod(s*u*l*e)
  else:
   for l in [one,v,w]:
    for j in range(2):
     yield mod(s*l*(mv(L,r)[j]*(2*z[0]*(1-m*(v+i*w))+b*(m+v+i*w))+e*mv(L,h)[j]*(m-v-i*w)))
     yield mod(s*l*z[0]*(L[j][0]+L[j][1]*(v+i*w)))
def cbases(a,d):
 G=[{}for _ in range(4)]
 for o in cgroups(a,d):
  for f0 in [re(o),re(i*o)]:
   for j in range(4):
    h0=ctx.from_dict({k:v for k,v in f0.to_dict().items()if parity(k)==j})
    if h0:G[j][str(h0)]=h0
 for H in G:
  keys=set(k[1:]for f0 in H.values()for k in f0.to_dict())
  def vals(y):
   d={}
   for k,v in y.to_dict().items():d[k[1:]]=d.get(k[1:],0)+int(v)*2**k[0]
   return [d.get(k,0)for k in sorted(keys)]
  T=[];cols=[]
  for y0 in sorted(H.values(),key=lambda r:len(r.to_dict())):
   row=vals(y0)
   if fmpz_mat(T+[row]).rank()>len(T):
    T.append(row);cols.append(y0)
  yield cols
