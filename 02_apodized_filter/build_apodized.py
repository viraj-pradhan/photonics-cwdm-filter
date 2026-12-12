"""
Build the apodised CWDM Bragg filter from the verified uniform model.

What it does
  1. Loads ..\\02_CWDM_channel_filter\\Bragg_CWDM_h10.mph (the original file is NOT changed).
  2. Clears all old solutions.
  3. Replaces the 150 identical teeth (tooth + Array_gratting) with N = 250 individual teeth:
       - Gaussian duty-cycle apodisation  D(z) = asin( exp(-a z^2) ) / pi ,  z in [-0.5, 0.5]
         (coupling kappa ~ sin(pi D), so kappa follows the Gaussian), clipped at D_min
       - each period re-tuned so the local Bragg wavelength stays at 1550 nm
         (a narrower tooth lowers the average index; without this the band chirps)
  4. Re-links materials, mesh sizes and both ports with coordinate-based selections,
     so nothing depends on boundary numbers.
  5. Sets the sweep to 1530-1570 nm, 1 nm, ports-only output; builds geometry and mesh.
  6. Saves ..\\03_Apodized\\Bragg_CWDM_apod.mph and teeth_table.csv (x, width, period of every tooth).

Run (close the COMSOL window first, so the licence is free):
    cd 02_apodized_filter
    python build_apodized.py
Then open Bragg_CWDM_apod.mph in COMSOL and click Compute.
"""
from pathlib import Path
import math, csv, time
import mph
import jpype
JInt = jpype.JInt

# ---------------- design (from transfer-matrix coupled-mode study) ----------------
N      = 250        # periods
A_GAUSS = 5.0       # Gaussian strength
D_MIN  = 0.10       # smallest duty cycle (tooth >= ~28 nm)
LAM0   = 1550.0     # target Bragg wavelength, nm
LAM_U  = 284.5      # COMSOL-verified period for D = 0.5 (uniform design, centre 1550.12 nm)
N_LO, N_HI = 2.711, 2.745          # slab effective indices: groove (215 nm) / tooth (225 nm)
W1 = 1000.0                        # straight lead-in / lead-out, nm
# mesh (slightly coarser than the uniform model, because the device is 1.6x longer)
H_GLOBAL, H_CORE, H_TEETH = 100, 25, 5   # nm

HERE = Path(__file__).resolve().parent
SRC  = HERE.parent / "02_CWDM_channel_filter" / "Bragg_CWDM_h10.mph"
DST  = HERE / "Bragg_CWDM_apod.mph"

# ---------------- tooth table ----------------
def nbar(D):
    return N_LO + D * (N_HI - N_LO)

scale = LAM_U / (LAM0 / (2 * nbar(0.5)))      # slab -> COMSOL calibration (~0.999)
teeth, x = [], W1
for i in range(N):
    z = (i + 0.5) / N - 0.5
    g = math.exp(-A_GAUSS * z * z)
    D = math.asin(max(g, math.sin(math.pi * D_MIN))) / math.pi
    lam_i = scale * LAM0 / (2 * nbar(D))
    teeth.append((i, round(x, 4), round(D * lam_i, 4), round(lam_i, 4), round(D, 5)))
    x += lam_i
W_TOTAL = x + W1
print(f"{N} teeth, grating {x - W1:.1f} nm, device {W_TOTAL:.1f} nm, "
      f"tooth width {min(t[2] for t in teeth):.1f}-{max(t[2] for t in teeth):.1f} nm")

with open(HERE / "teeth_table.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["index", "x_start_nm", "tooth_width_nm", "period_nm", "duty_cycle"])
    w.writerows(teeth)

# ---------------- COMSOL ----------------
t0 = time.time()
client = mph.start(cores=4)
model = client.load(str(SRC))
j = model.java
comp = j.component("comp1")
geom = comp.geom("geom1")

for tag in list(j.sol().tags()):                 # drop old results (keeps file small)
    try:
        j.sol(tag).clearSolutionData()
    except Exception:
        pass

j.param().set("N", str(N))
j.param().set("w", f"{W_TOTAL:.4f}[nm]", "Total device length (apodised)")

# remove the uniform teeth
for tag in ("arr1", "r9"):
    if tag in list(geom.feature().tags()):
        geom.feature().remove(tag)

# cumulative selection that collects every new tooth
if "csel1" not in list(geom.selection().tags()):
    geom.selection().create("csel1", "CumulativeSelection")
geom.selection("csel1").label("Teeth")

for i, xs, wd, lam_i, D in teeth:
    tag = f"t{i}"
    r = geom.create(tag, "Rectangle")
    r.label(f"tooth {i}")
    r.set("pos", [f"{xs}", "h2"])
    r.set("size", [f"{wd}", "h1"])
    r.set("contributeto", "csel1")
geom.run()

sel = comp.selection()
def fresh(tag, kind):
    if tag in list(sel.tags()):
        sel.remove(tag)
    return sel.create(tag, kind)

# core + teeth (material, domains)
u = fresh("uniCore", "Union"); u.label("Core + teeth")
u.set("input", ["geom1_r1_dom", "geom1_csel1_dom"])

# port boundaries by coordinates: edges wholly inside x = 0 (or w), y from -h3 to h2+h1+h4 (PML edges excluded)
ytop = "h2+h1+h4+1"
for tag, xc in (("boxL", "0"), ("boxR", "w")):
    b = fresh(tag, "Box"); b.label("Port 1 edges" if tag == "boxL" else "Port 2 edges")
    b.set("entitydim", JInt(1)); b.set("condition", "inside")
    b.set("xmin", f"{xc}-1"); b.set("xmax", f"{xc}+1")
    b.set("ymin", "-h3-1"); b.set("ymax", ytop)
up = fresh("uniPorts", "Union"); up.label("Ports (both)")
up.set("entitydim", JInt(1)); up.set("input", ["boxL", "boxR"])

comp.material("mat3").selection().named("uniCore")
ewfd = comp.physics("ewfd")
ewfd.feature("port1").selection().named("boxL")
ewfd.feature("port2").selection().named("boxR")

mesh = comp.mesh("mesh1")
mesh.feature("size").set("hmax", str(H_GLOBAL))
mesh.feature("size1").selection().named("geom1_r1_dom")
mesh.feature("size1").set("hmax", str(H_CORE))
mesh.feature("size2").selection().named("geom1_csel1_dom")
mesh.feature("size2").set("hmax", str(H_TEETH))
mesh.run()
nelem = mesh.getNumElem()
print(f"mesh: {nelem} elements")

std = j.study("std1")
std.feature("param").setIndex("plistarr", "range(1530,1,1570)", 0)
std.feature("param").setIndex("punit", "nm", 0)
std.feature("param").active(True)
std.feature("wave").setEntry("outputmap", "ewfd", "selection")
std.feature("wave").setEntry("outputselectionmap", "ewfd", "uniPorts")

# sanity checks
nL = len(list(sel("boxL").entities(1))); nR = len(list(sel("boxR").entities(1)))
nC = len(list(sel("uniCore").entities(2)))
print(f"port 1 edges: {nL} (expect 3), port 2 edges: {nR} (expect 3), core+teeth domains: {nC} (expect {N + 1})")

model.save(str(DST))
print(f"saved {DST}  ({time.time() - t0:.0f} s)")
client.remove(model)
