# Contra-DC v3: Gaussian-apodised tooth depth, per-period re-centring to 1550 nm (all lengths in nm)
import math
W1, W2, gap = 450, 550, 200
lam_c = 1550.0
N = 430
th_max, th_min = 60.0, 10.0
# effective n1+n2 vs tooth depth, from the two simulated designs:
#   v1 (20 nm teeth): drop centre 1560.92 nm with period 348   -> 4.4854
#   v2 (50 nm teeth): drop centre 1562.91 nm with period 345.6 -> 4.5223
n20, n50 = 1560.92/348.0, 1562.91/345.6
nsum = lambda th: n20 + (n50-n20)*(th-20.0)/30.0
a = math.log(th_max/th_min)               # depth falls to th_min at the grating ends
z = [(i+0.5)/N*2-1 for i in range(N)]      # -1..1 along the grating
th = [max(th_min, th_max*math.exp(-a*u*u)) for u in z]
Lam = [lam_c/nsum(t) for t in th]
Lg = sum(Lam)
Lb, H, Ls = 10000.0, 1500.0, 2000.0
x0, x1 = -(Lb+Ls), Lg+Lb+Ls
def s(x):
    if x < -Lb: return H
    if x < 0: return H*(1-math.cos(math.pi*x/Lb))/2
    if x <= Lg: return 0.0
    if x <= Lg+Lb: return H*(1-math.cos(math.pi*(x-Lg)/Lb))/2
    return H
def ds(x):
    if -Lb < x < 0: return H*math.pi/(2*Lb)*math.sin(math.pi*x/Lb)
    if Lg < x < Lg+Lb: return H*math.pi/(2*Lb)*math.sin(math.pi*(x-Lg)/Lb)
    return 0.0
polys = [[(x0,-gap/2-W1),(x1,-gap/2-W1),(x1,-gap/2),(x0,-gap/2)]]
xs = sorted(set([x0, x1, Lg/2] + [-Lb+Lb*i/200 for i in range(201)] + [Lg+Lb*i/200 for i in range(201)]))
yc0 = gap/2+W2/2; bot=[]; top=[]
for x in xs:
    y = yc0+s(x); m = ds(x); nx, ny = -m/math.hypot(m,1), 1/math.hypot(m,1)
    bot.append((x-nx*W2/2, y-ny*W2/2)); top.append((x+nx*W2/2, y+ny*W2/2))
bot[0]=(x0,bot[0][1]); bot[-1]=(x1,bot[-1][1]); top[0]=(x0,top[0][1]); top[-1]=(x1,top[-1][1])
polys.append(bot+top[::-1])
rows = ["i,x_start_nm,period_nm,tooth_width_nm,tooth_height_nm"]
x = 0.0
for i,(L,t) in enumerate(zip(Lam, th)):
    tw = L/2; xa = x+(L-tw)/2; xb = xa+tw
    polys.append([(xa,-gap/2),(xb,-gap/2),(xb,-gap/2+t),(xa,-gap/2+t)])
    polys.append([(xa,gap/2-t),(xb,gap/2-t),(xb,gap/2),(xa,gap/2)])
    rows.append(f"{i},{x:.3f},{L:.4f},{tw:.4f},{t:.3f}")
    x += L
L_ = ["0","SECTION","2","ENTITIES"]
for p in polys:
    L_ += ["0","POLYLINE","8","0","66","1","70","1"]
    for px,py in p: L_ += ["0","VERTEX","8","0","10",f"{px:.4f}","20",f"{py:.4f}"]
    L_ += ["0","SEQEND"]
L_ += ["0","ENDSEC","0","EOF"]
open("contradc_v3.dxf","w").write("\n".join(L_)+"\n")
open("teeth_v3.csv","w").write("\n".join(rows)+"\n")
print(f"periods {N}; tooth height {min(th):.1f}-{max(th):.1f} nm; period {min(Lam):.2f}-{max(Lam):.2f} nm")
print(f"grating {Lg/1000:.3f} um; device x from {x0/1000:.3f} to {x1/1000:.3f} um; TOTAL WIDTH {(x1-x0)/1000:.3f} um")
print(f"min gap {gap-2*max(th):.0f} nm; sum of tooth heights {sum(th):.0f} nm (v2: 15000)")
