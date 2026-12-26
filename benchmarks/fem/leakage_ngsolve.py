"""Leakage of the transformer of tests_design (E 42/21/15, 20 and 5 turns of Litz wire), with the curl elements of NGSolve.
Lengths in mm. Symmetry: one eighth. One ampere-turn in a coil, and one against it in the other.

    pip install ngsolve
    python leakage_ngsolve.py order
"""
import sys, time
from ngsolve import *
from netgen.occ import *
W, H, leg, D, mu = 42.15, 42, 11.95, 14.95, 2300; order = int(sys.argv[1])
far = 3 * W
def box(x0, x1, y0, y1, z0, z1): return Box(Pnt(x0, y0, z0), Pnt(x1, y1, z1))
air = box(0, far, 0, far, 0, far)
core = box(0, W/2, 0, H/2, 0, D/2) - box(leg/2, W/2 - leg/2, 0, H/2 - leg/2, 0, D/2)
length = 26
def ring(a, b, thick):
    corner = Cylinder(Pnt(a, 0, b), Y, r=thick, h=length/2)
    q = (box(0, a + thick, 0, length/2, 0, b) + box(0, a, 0, length/2, 0, b + thick) + corner) - box(0, a, 0, length/2, 0, b)
    q.maxh = 1.5
    return q
strand = 0.1 + 0.083 * 0.1**0.4
ta, tb = 1.155 * 60**0.5 * strand, 1.155 * 200**0.5 * strand
a1, b1 = 7, 8.5; a2, b2 = a1 + ta + 0.2, b1 + ta + 0.2
core.mat("core"); c1 = ring(a1, b1, ta); c1.mat("one"); c2 = ring(a2, b2, tb); c2.mat("two")
rest = air - core - c1 - c2; rest.mat("air")
geo = Glue([core, c1, c2, rest])
for q in geo.faces:
    c = q.center
    q.name = "x0" if c.x < 1e-6 else "y0" if c.y < 1e-6 else "z0" if c.z < 1e-6 else "far" if max(c.x, c.y, c.z) > far - 1e-6 else "inner"
t0 = time.time()
mesh = Mesh(OCCGeometry(geo).GenerateMesh(maxh=far/5, grading=0.4, segmentsperedge=1))
# B is normal to y = 0 and tangent to x = 0 and z = 0, so A x n = 0 at x = 0 and z = 0 and far away
mesh.Curve(2)
V = HCurl(mesh, order=order, dirichlet="x0|z0|far", nograds=True)
u, v = V.TnT()
mu0 = 4e-7 * pi * 1e-3                           # H/mm
nu = CoefficientFunction([1 / (mu0 * (mu if m == "core" else 1.0)) for m in mesh.GetMaterials()])
def J(a, b, thick):
    dx, dz = x - a, z - b; r = sqrt(dx * dx + dz * dz); j = 1 / (thick * length)
    return CoefficientFunction((j * IfPos(-dx, 1, IfPos(-dz, 0, dz / r)), 0, j * IfPos(-dz, -1, IfPos(-dx, 0, -dx / r))))
A = BilinearForm(V, symmetric=True); A += SymbolicBFI(nu * InnerProduct(curl(u), curl(v))); A += SymbolicBFI(1e-6 * nu * InnerProduct(u, v))
f = LinearForm(V); f += SymbolicLFI(InnerProduct(J(a1, b1, ta), v), definedon=mesh.Materials("one"), bonus_intorder=4); f += SymbolicLFI(-InnerProduct(J(a2, b2, tb), v), definedon=mesh.Materials("two"), bonus_intorder=4)
pre = Preconditioner(A, "bddc")
gf = GridFunction(V)
with TaskManager():
    A.Assemble(); f.Assemble()
    inv = CGSolver(A.mat, pre.mat, maxiter=2000, tol=1e-9)
    gf.vec.data = inv * f.vec
    energy = Integrate(nu * InnerProduct(curl(gf), curl(gf)), mesh)          # 2 W of an eighth, for 1 A turn
L = 8 * energy
print("order %d, %d unknowns, %d steps, %.1f s: leakage %.4f uH" % (order, V.ndof, inv.GetSteps(), time.time() - t0, 400e6 * L), flush=True)
