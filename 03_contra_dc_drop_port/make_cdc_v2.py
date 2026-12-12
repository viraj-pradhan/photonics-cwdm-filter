# Contra-DC v2: uniform grating, period 345.6 nm, 50 nm teeth on each inner wall, 300 periods (lengths in nm)
import numpy as np
# all units nm
W1,W2,gap,Lam,N=450,550,200,345.6,300
th=50            # tooth height (dW/2) on each inner wall
tw=Lam/2         # tooth width
Lg=N*Lam
Lb=10000; H=1500; Ls=2000   # S-bend length, lift, straight stub
x0=-(Lb+Ls); x1=Lg+Lb+Ls
polys=[]
# WG1 straight: y from -gap/2-W1 to -gap/2
polys.append([(x0,-gap/2-W1),(x1,-gap/2-W1),(x1,-gap/2),(x0,-gap/2)])
# WG2 centre line with cosine S-bends
def s(x):
    if x< -Lb: return H
    if x<0: return H*(1-np.cos(np.pi*x/Lb))/2
    if x<=Lg: return 0.0
    if x<=Lg+Lb: return H*(1-np.cos(np.pi*(x-Lg)/Lb))/2
    return H
def ds(x):
    if -Lb<x<0: return H*np.pi/(2*Lb)*np.sin(np.pi*x/Lb)
    if Lg<x<Lg+Lb: return H*np.pi/(2*Lb)*np.sin(np.pi*(x-Lg)/Lb)
    return 0.0
yc0=gap/2+W2/2
xs=np.concatenate([[x0],np.linspace(-Lb,0,201),[Lg/2],np.linspace(Lg,Lg+Lb,201),[x1]])
xs=np.unique(xs)
bot=[];top=[]
for x in xs:
    y=yc0+s(x); m=ds(x); n=np.array([-m,1])/np.hypot(m,1)
    bot.append((x-n[0]*W2/2, y-n[1]*W2/2)); top.append((x+n[0]*W2/2, y+n[1]*W2/2))
# clip x of end points so port faces are flat
bot[0]=(x0,bot[0][1]); bot[-1]=(x1,bot[-1][1]); top[0]=(x0,top[0][1]); top[-1]=(x1,top[-1][1])
polys.append(bot+top[::-1])
# teeth: WG1 top wall (protrude up), WG2 bottom wall (protrude down), in phase
for i in range(N):
    xa=i*Lam+(Lam-tw)/2; xb=xa+tw
    polys.append([(xa,-gap/2),(xb,-gap/2),(xb,-gap/2+th),(xa,-gap/2+th)])
    polys.append([(xa,gap/2-th),(xb,gap/2-th),(xb,gap/2),(xa,gap/2)])
# write R12 DXF
L=["0","SECTION","2","ENTITIES"]
for p in polys:
    L+=["0","POLYLINE","8","0","66","1","70","1"]
    for (x,y) in p: L+=["0","VERTEX","8","0","10",f"{x:.4f}","20",f"{y:.4f}"]
    L+=["0","SEQEND"]
L+=["0","ENDSEC","0","EOF"]
open("contradc_v2.dxf","w").write("\n".join(L)+"\n")
print(len(polys),"polylines; x",x0,x1,"length",x1-x0,"WG2 top max",max(p[1] for p in top))
print("port y-centres: WG1",-gap/2-W1/2,"WG2 at ends",yc0+H)
