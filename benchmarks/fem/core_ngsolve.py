"""Inductance for one turn of an E core with a gap, in 3D, with the curl elements of NGSolve. Lengths in mm. Symmetry: one eighth.

    pip install ngsolve
    python core_ngsolve.py width height leg depth gap permeability order
    python core_ngsolve.py 25.05 25.1 7.25 7.25 0.5 1620 3
"""
import sys, time
from ngsolve import *
from netgen.occ import *
W, H, leg, D, gap, mu = map(float, sys.argv[1:7]); order = int(sys.argv[7])
win = (W - 2 * leg) / 2; hole = 0.12 * win; thick = 0.76 * win; length = 0.86 * (H - leg)
far = 3 * W
def box(x0, x1, y0, y1, z0, z1): return Box(Pnt(x0, y0, z0), Pnt(x1, y1, z1))
air = box(0, far, 0, far, 0, far)
core = box(0, W/2, 0, H/2, 0, D/2) - box(leg/2, W/2 - leg/2, 0, H/2 - leg/2, 0, D/2) - box(0, leg/2, 0, gap/2, 0, D/2)
a, b = leg/2 + hole, D/2 + hole
outer = box(0, a + thick, 0, length/2, 0, b + thick)
# the same corners as the program: round, around the ones of the hole
corner = Cylinder(Pnt(a, 0, b), Y, r=thick, h=length/2)
coil = (box(0, a + thick, 0, length/2, 0, b) + box(0, a, 0, length/2, 0, b + thick) + corner) - box(0, a, 0, length/2, 0, b)
core.mat("core"); coil.mat("coil")
g = box(0, leg/2, 0, gap/2, 0, D/2); g.mat("gap"); g.maxh = max(gap, 0.6)
rest = air - core - coil - g; rest.mat("air")
geo = Glue([core, coil, g, rest])
for q in geo.faces:
    c = q.center
    q.name = "x0" if c.x < 1e-6 else "y0" if c.y < 1e-6 else "z0" if c.z < 1e-6 else "far" if max(c.x, c.y, c.z) > far - 1e-6 else "inner"
for e in geo.edges:
    c = e.center
    if c.x < leg/2 + 1e-6 and c.z < D/2 + 1e-6 and abs(c.y - gap/2) < 1e-6 and (c.x > leg/2 - 1e-6 or c.z > D/2 - 1e-6): e.maxh = max(gap / 3, 0.15)
t0 = time.time()
mesh = Mesh(OCCGeometry(geo).GenerateMesh(maxh=far/5, grading=0.4, segmentsperedge=1))
# B is normal to y = 0 and tangent to x = 0 and z = 0, so A x n = 0 at x = 0 and z = 0 and far away
mesh.Curve(2)
V = HCurl(mesh, order=order, dirichlet="x0|z0|far", nograds=True)
u, v = V.TnT()
mu0 = 4e-7 * pi * 1e-3                           # H/mm
nu = CoefficientFunction([1 / (mu0 * (mu if m == "core" else 1.0)) for m in mesh.GetMaterials()])
# 1 ampere-turn. Around the hole, clockwise in the straight parts and in the corner
J = 1 / (thick * length)
dx, dz = x - a, z - b
r = sqrt(dx * dx + dz * dz)
jx = IfPos(-dx, 1, IfPos(-dz, 0, dz / r)); jz = IfPos(-dz, -1, IfPos(-dx, 0, -dx / r))
Jc = CoefficientFunction((J * jx, 0, J * jz))
A = BilinearForm(V, symmetric=True); A += SymbolicBFI(nu * InnerProduct(curl(u), curl(v))); A += SymbolicBFI(1e-6 * nu * InnerProduct(u, v))
f = LinearForm(V); f += SymbolicLFI(InnerProduct(Jc, v), definedon=mesh.Materials("coil"), bonus_intorder=4)
pre = Preconditioner(A, "bddc")
gf = GridFunction(V)
with TaskManager():
    A.Assemble(); f.Assemble()
    inv = CGSolver(A.mat, pre.mat, maxiter=2000, tol=1e-9)
    gf.vec.data = inv * f.vec
    energy = Integrate(nu * InnerProduct(curl(gf), curl(gf)), mesh)          # 2 W of an eighth, for 1 A turn
L = 8 * energy
print("order %d, %d tetrahedra, %d unknowns, %d steps, %.1f s: AL = %.2f nH" % (order, mesh.ne, V.ndof, inv.GetSteps(), time.time() - t0, 1e9 * L), flush=True)
