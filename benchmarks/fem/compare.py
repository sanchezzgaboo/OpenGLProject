"""Compares the magnetic field of this program with two finite element programs:
FEMM 4.2 (https://www.femm.info), in 2D and with symmetry around an axis, and NGSolve (https://ngsolve.org), in 3D.

    python compare.py femm    [benchmarks_magnetic.exe]     needs FEMM in C:/femm42
    python compare.py ngsolve [benchmarks_magnetic.exe]     needs: pip install ngsolve numpy

A number after the program calculates only that case.

The lengths are in cm and the currents in A. The errors are divided by the strength of the field at each point.
"""
import math, os, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAM = os.path.abspath(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "../../build/benchmarks_magnetic.exe"))
FEMM = "C:/femm42/bin/femm.exe"
ONLY = slice(int(sys.argv[3]), int(sys.argv[3]) + 1) if len(sys.argv) > 3 else slice(None)


def ours(wires, points, radius):
    text = "".join(f"wire {i} {curve}\n" for i, curve in wires) + "".join("point %.15g %.15g %.15g\n" % tuple(p) for p in points)
    lines = subprocess.run([PROGRAM, "0.01", str(radius)], input=text, capture_output=True, text=True, check=True).stdout.split("\n")
    field = [tuple(map(float, l.split())) for l in lines[: len(points)]]
    segments, first, each = lines[len(points)].split()[1:]
    return field, int(segments), float(first), float(each)


def ring_exact(R, radius, r, z, n=100):
    """Field (r, z) of a ring with 1 A, in all its round section, with elliptic integrals. Lengths in cm"""
    def elliptic(m):
        a, b, c, s, p = 1.0, math.sqrt(1 - m), math.sqrt(m), m / 2, 1.0
        while c > 1e-15: a, b, c = (a + b) / 2, math.sqrt(a * b), (a - b) / 2; s += p * c * c; p *= 2
        return math.pi / (2 * a), math.pi / (2 * a) * (1 - s)
    u, v, br, bz = r - R, z, 0.0, 0.0
    outside = math.hypot(u, v) >= radius
    # Polar coordinates around the center of the section, or around the place if it is inside
    x0, y0 = (0, 0) if outside else (u, v)
    for i in range(n):
        t = 2 * math.pi * (i + 0.5) / n
        c, s = math.cos(t), math.sin(t)
        m = x0 * c + y0 * s
        high = -m + math.sqrt(max(0, m * m - x0 * x0 - y0 * y0 + radius * radius))
        for k in range(n):
            l = high * (k + 0.5) / n
            Q, h = R + x0 + l * c, z - y0 - l * s
            share = l * high / n * 2 * math.pi / n / (math.pi * radius * radius)
            a2, b2 = (Q + r) ** 2 + h * h, (Q - r) ** 2 + h * h
            K, E = elliptic(4 * Q * r / a2)
            f = share * 4e-7 * math.pi / (2 * math.pi * math.sqrt(a2)) * 100
            bz += f * (K + (Q * Q - r * r - h * h) / b2 * E)
            if r > 0: br += f * h / r * (-K + (Q * Q + r * r + h * h) / b2 * E)
    return br, bz


def line_exact(circles, radius, x, y):
    """Straight wires without end, with the same current in all the section"""
    b = [0.0, 0.0]
    for i, cx, cy in circles:
        dx, dy = x - cx, y - cy
        f = 2e-7 * i / max(dx * dx + dy * dy, radius * radius) * 100
        b[0] -= f * dy; b[1] += f * dx
    return tuple(b)


def report(name, points, labels, a, b, fem, own, exact=None):
    error = [math.dist(x, y) / math.hypot(*y) for x, y in zip(a, b)]
    print(f"\n{name}\n   FEM: {fem}\n   this program: {own}")
    for p, l, x, y, e in zip(points, labels, a, b, error):
        print("   (%6.2f, %6.2f, %6.2f)  %-22s this %10.4f uT   FEM %10.4f uT   difference %.3f%%" % (*p, l, math.hypot(*x) * 1e6, math.hypot(*y) * 1e6, e * 100))
    if exact:
        off = lambda f: [math.dist(x, y) / math.hypot(*y) * 100 for x, y in zip(f, exact)]
        for who, f in (("this program", a), ("FEM", b)): print("   from the exact field, %-12s " % who + "  ".join("%.3f%%" % e for e in off(f)))
    print("   largest difference %.3f%%, mean %.3f%%" % (max(error) * 100, sum(error) / len(error) * 100))


# ------------------------------------------------------------------ FEMM

def run_femm(axis, circles, points, radius, size, mesh):
    """circles: (current, x, y) of the section of each wire. axis: the wires are rings around the axis y"""
    folder = tempfile.mkdtemp()
    path = lambda n: os.path.join(folder, n).replace("\\", "/")
    s = ["newdocument(0)", f'mi_probdef(0, "centimeters", "{"axi" if axis else "planar"}", 1e-8, {0 if axis else 100}, 30)',
         'mi_addmaterial("Air", 1, 1, 0)', 'mi_addmaterial("Wire", 1, 1, 0)']
    for k, (i, x, y) in enumerate(circles):
        s += [f'mi_addcircprop("c{k}", {i}, 1)', f"mi_addnode({x - radius}, {y})", f"mi_addnode({x + radius}, {y})",
              f"mi_addarc({x - radius}, {y}, {x + radius}, {y}, 180, 2)", f"mi_addarc({x + radius}, {y}, {x - radius}, {y}, 180, 2)",
              f"mi_addblocklabel({x}, {y})", f"mi_selectlabel({x}, {y})", f'mi_setblockprop("Wire", 0, {radius / 8 * mesh}, "c{k}", 0, 0, 1)', "mi_clearselected()"]
    # Seven layers of materials around it act as a space without end
    s += [f"mi_makeABC(7, {size}, 0, 0, {0})"]
    air = (size * 0.8 if axis else 0.0, size * (0.3 if axis else 0.8))
    s += [f"mi_addblocklabel({air[0]}, {air[1]})", f"mi_selectlabel({air[0]}, {air[1]})", f'mi_setblockprop("Air", 0, {size / 70 * mesh}, "<None>", 0, 0, 0)', "mi_clearselected()",
          f'mi_saveas("{path("p.fem")}")', "mi_analyze(1)", "mi_loadsolution()", f'h = openfile("{path("out.txt")}", "w")']
    for x, y in points:
        s += [f"A, B1, B2 = mo_getpointvalues({x}, {y})", 'write(h, format("%.12g %.12g\\n", B1, B2))']
    s += ["n = mo_numelements()", 'write(h, n, "\\n")', "closefile(h)", "quit()"]
    open(path("p.lua"), "w").write("\n".join(s))
    start = time.time()
    subprocess.run([FEMM, "-lua-script=" + path("p.lua"), "-windowhide"], timeout=100)
    seconds = time.time() - start
    rows = open(path("out.txt")).read().split("\n")
    return [tuple(map(float, r.split())) for r in rows[: len(points)]], int(float(rows[len(points)])), seconds


def femm():
    ring = lambda R, z: f"({R}cos(t), {R}sin(t), {z})"
    line = lambda x, y: f"({x}, {y}, t) {{-infty<t<infty}}"
    c = 1.2
    phase = [(c * math.cos(k * 2 * math.pi / 3), c * math.sin(k * 2 * math.pi / 3)) for k in range(3)]
    currents = [100 * math.cos(0.4 - k * 2 * math.pi / 3) for k in range(3)]
    coil = [round(-1.8 + 0.4 * k, 10) for k in range(10)]
    cases = [
        ("Loop, radius 3, wire of radius 0.1", True, 0.1, [(1, 3, 0)], [(0, 0, "center"), (0, 1, "on the axis"), (0, 4, "far, on the axis"), (1.5, 0, ""), (2.5, 0.5, "near the wire"), (4, -1, ""), (3.05, 0.02, "inside of the wire")]),
        ("Loop, radius 3, wire of radius 0.5", True, 0.5, [(1, 3, 0)], [(0, 0, "center"), (0, 1, "on the axis"), (1.5, 0, ""), (2.3, 0.3, "near the wire"), (4, -1, ""), (3.51, 0.01, "at the surface"), (3.25, 0.1, "inside of the wire"), (2.75, 0.1, "inside of the wire")]),
        ("Helmholtz coils, radius 2.5", True, 0.1, [(100, 2.5, 1.25), (100, 2.5, -1.25)], [(0, 0, "center"), (0, 1.25, ""), (1, 0.5, ""), (3, 0, ""), (2.2, 1.4, "near a wire"), (4, 3, "")]),
        ("Coil of 10 turns, radius 1.5", True, 0.1, [(1, 1.5, z) for z in coil], [(0, 0, "center"), (0, 2, "end"), (1, 0, ""), (1.2, 0.2, "near the turns"), (2, 0, "outside"), (3, 3, "outside")]),
        ("Two parallel wires, 10 and -10 A", False, 0.3, [(10, 1.5, 0), (-10, -1.5, 0)], [(0, 0, "center"), (0, 2, ""), (1, 0.5, "near a wire"), (3, 1, ""), (1.65, 0.05, "inside of a wire"), (-4, -2, "")]),
        ("Three phases at 0.4 rad", False, 0.2, [(i, *p) for i, p in zip(currents, phase)], [(0, 0, "center"), (0.7, 0.7, ""), (2, -1, ""), (-1, 2, ""), (1.25, 0.05, "inside of a wire"), (4, 0, "")]),
    ]
    for name, axis, radius, circles, places in cases[ONLY]:
        labels = [p[2] for p in places]
        flat = [p[:2] for p in places]
        found, elements, seconds = run_femm(axis, circles, flat, radius, 8, 1)
        wires = [(i, ring(x, y) if axis else line(x, y)) for i, x, y in circles]
        points = [(x, 0, y) if axis else (x, y, 0) for x, y in flat]
        field, segments, first, each = ours(wires, points, radius)
        fem = [(a, 0, b) if axis else (a, b, 0) for a, b in found]
        if axis and sum(x[2] * y[2] for x, y in zip(field, fem)) < 0: fem = [tuple(-v for v in p) for p in fem]     # FEMM: positive is out of the screen
        if axis:
            exact = []
            for r, z in flat:
                parts = [ring_exact(R, radius, r, z - h) for _, R, h in circles]
                exact.append((sum(c[0] * p[0] for c, p in zip(circles, parts)), 0, sum(c[0] * p[1] for c, p in zip(circles, parts))))
        else: exact = [(*line_exact(circles, radius, *p), 0) for p in flat]
        report(name, points, labels, field, fem, f"{elements} triangles, {seconds:.1f} s with its window", f"{segments} segments, {first:.2f} ms and {each * 1000:.1f} us for each point", exact)


# ------------------------------------------------------------------ NGSolve

def ngsolve():
    from netgen.occ import Axes, Axis, Cylinder, Glue, OCCGeometry, Pnt, Sphere, Vec, WorkPlane
    from ngsolve import BilinearForm, CGSolver, CoefficientFunction, GridFunction, HCurl, LinearForm, Mesh, Preconditioner, TaskManager, curl, dx, sqrt, x, y, z

    a = 0.3                                                         # radius of the wires
    def bend(center, axis, start, angle, R):
        """Part of a ring: its section moves around the axis. start: direction from the center to the section"""
        face = WorkPlane(Axes(Pnt(*(c + R * u for c, u in zip(center, start))), n=cross(axis, start), h=Vec(*axis))).Circle(a).Face()
        solid = face.Revolve(Axis(Pnt(*center), Vec(*axis)), angle)
        p = (x - center[0], y - center[1], z - center[2])
        d = (axis[1] * p[2] - axis[2] * p[1], axis[2] * p[0] - axis[0] * p[2], axis[0] * p[1] - axis[1] * p[0])
        size = sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
        return solid, CoefficientFunction(tuple(v / size for v in d))

    def cross(n, u): return Vec(n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0])
    def straight(start, direction, length): return Cylinder(Pnt(*start), Vec(*direction), r=a, h=length), CoefficientFunction(direction)

    # Each case: pieces (solid, direction of the current, current) and the same wires as they are written in the program
    X, Y, V = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    ring = lambda c, n, u, R, i: [(*bend(c, n, u, 180, R), i), (*bend(c, n, tuple(-q for q in u), 180, R), i)]
    linked = ring((-1, 0, 0), V, X, 2, 10) + ring((1, 0, 0), Y, X, 2, 6)
    track = [(*straight((2, -1.5, 0), Y, 3), 10), (*bend((1, 1.5, 0), V, X, 90, 1), 10), (*straight((1, 2.5, 0), (-1, 0, 0), 2), 10), (*bend((-1, 1.5, 0), V, Y, 90, 1), 10),
             (*straight((-2, 1.5, 0), (0, -1, 0), 3), 10), (*bend((-1, -1.5, 0), V, (-1, 0, 0), 90, 1), 10), (*straight((-1, -2.5, 0), X, 2), 10), (*bend((1, -1.5, 0), V, (0, -1, 0), 90, 1), 10)]
    cases = [
        ("Two linked rings, radius 2, 10 and 6 A", linked, [(10, "(-1+2cos(t), 2sin(t), 0)"), (6, "(1+2cos(t), 0, -2sin(t))")],
         [(0, 0, 0, "center"), (0, 1, 1, ""), (-1, 0, 1.5, ""), (1.5, 1, -1, ""), (0.5, 0.8, 0.5, ""), (3, 2, 2, ""), (1.1, 0.1, 0, "inside of a wire")]),
        ("Coil with straight sides and round corners, 10 A", track,
         [(10, "(2, t, 0) {-1.5<=t<=1.5}"), (10, "(1+cos(t), 1.5+sin(t), 0) {0<=t<=pi/2}"), (10, "(-t, 2.5, 0) {-1<=t<=1}"), (10, "(-1+cos(t), 1.5+sin(t), 0) {pi/2<=t<=pi}"),
          (10, "(-2, -t, 0) {-1.5<=t<=1.5}"), (10, "(-1+cos(t), -1.5+sin(t), 0) {pi<=t<=3pi/2}"), (10, "(t, -2.5, 0) {-1<=t<=1}"), (10, "(1+cos(t), -1.5+sin(t), 0) {3pi/2<=t<=2pi}")],
         [(0, 0, 0, "center"), (1, 1, 0.5, ""), (0, 2, 1, ""), (1.3, 1.8, 0.5, "near a corner"), (3, 0, 1, ""), (0, 0, 3, ""), (2.1, 0.3, 0.1, "inside of the wire")]),
    ]
    def rings(points):
        """The exact field of the two linked rings"""
        total = []
        for p in points:
            b = [0.0, 0.0, 0.0]
            for (cx, n, i) in ((-1, 2, 10), (1, 1, 6)):              # n: its axis is z or y
                o = 3 - n
                d = [p[0] - cx, p[1], p[2]]
                r = math.hypot(d[0], d[o])
                br, bz = ring_exact(2, a, r, d[n])
                b[n] += i * bz
                if r > 0: b[0] += i * br * d[0] / r; b[o] += i * br * d[o] / r
            total.append(tuple(b))
        return total

    for name, pieces, wires, places in cases[ONLY]:
        start = time.time()
        inner = Sphere(Pnt(0, 0, 0), 5)
        outer = Sphere(Pnt(0, 0, 0), 30)
        outer.faces.name = "far"
        air = inner
        for k, (solid, _, _) in enumerate(pieces):
            solid.mat(f"w{k}")
            solid.maxh = 0.8 * a
            air = air - solid
        air.maxh = 0.7
        with TaskManager():
            mesh = Mesh(OCCGeometry(Glue([p[0] for p in pieces] + [air, outer - inner])).GenerateMesh(maxh=7, grading=0.4))
            mesh.Curve(3)
            # The same current in all the section, in A/m2 with the lengths in cm
            density = mesh.MaterialCF({f"w{k}": d * (i / (math.pi * a * a * 1e-4)) for k, (_, d, i) in enumerate(pieces)}, default=CoefficientFunction((0, 0, 0)))
            space = HCurl(mesh, order=2, nograds=True, dirichlet="far")
            u, w = space.TnT()
            form = BilinearForm(space, symmetric=True)
            form += curl(u) * curl(w) * dx + 1e-6 * u * w * dx
            before = Preconditioner(form, "bddc")
            form.Assemble()
            f = LinearForm(density * w * dx("w.*", bonus_intorder=4)).Assemble()
            A = GridFunction(space)
            A.vec.data = CGSolver(form.mat, before.mat, tol=1e-8, maxiter=300) * f.vec
        # The derivatives are in cm, so curl curl A = J becomes B = mu0 (0.01 m) curl A
        B = curl(A) * (4e-7 * math.pi * 0.01)
        points = [p[:3] for p in places]
        fem = [tuple(B(mesh(*p))) for p in points]
        seconds = time.time() - start
        field, segments, first, each = ours(wires, points, a)
        report(f"{name}, wire of radius {a}", points, [p[3] for p in places], field, fem, f"{mesh.ne} tetrahedra, {space.ndof} unknowns, {seconds:.1f} s",
               f"{segments} segments, {first:.2f} ms and {each * 1000:.1f} us for each point", rings(points) if len(wires) == 2 else None)


if __name__ == "__main__":
    {"femm": femm, "ngsolve": ngsolve}[sys.argv[1]]()
