"""The same bricks in SU2 8.6 (https://su2code.github.io), another program of open source. Its unknowns are at the corners and not at the centers.

    tests_air export folder                     the bricks, and the results of this program
    python su2.py make folder/name.txt case     more: --split 2 (each brick in 8), --model laminar or sst, --rounds 600
    SU2_CFD -t 4 flow.cfg                       inside of case
    python su2.py read folder/name.txt case     both results
"""
import argparse, csv, pathlib
import numpy as np

def load(path):
    d = {"lines": []}
    for line in open(path):
        name, *v = line.split()
        if name == "lines": d["lines"].append(np.array(v, float))
        else: d[name] = np.array(v, float)
    d["shape"] = [len(l) - 1 for l in d["lines"]]
    d["body"] = d["body"].astype(int).reshape(d["shape"][::-1]).transpose(2, 1, 0)        # [x, y, z]
    return d

def split(d, n):
    if n < 2: return d
    d["lines"] = [np.append((l[:-1, None] + np.diff(l)[:, None] * np.arange(n) / n).ravel(), l[-1]) for l in d["lines"]]
    for k in range(3): d["body"] = d["body"].repeat(n, k)
    d["shape"] = list(d["body"].shape)
    return d

def make(d, case, model, rounds):
    case = pathlib.Path(case); case.mkdir(parents=True, exist_ok=True)
    shape, air = d["shape"], d["body"] < 0
    node = lambda p: p[..., 0] + (shape[0] + 1) * (p[..., 1] + (shape[1] + 1) * p[..., 2])
    cells = np.argwhere(air)
    box = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
    corners = node(cells[:, None, :] + box)
    walls = {"body": []}
    for a in range(3):
        b, c = (a + 1) % 3, (a + 2) % 3
        for up in (0, 1):
            next_ = cells.copy(); next_[:, a] += 2 * up - 1
            out = (next_[:, a] < 0) | (next_[:, a] >= shape[a])
            solid = ~out; solid[~out] = ~air[tuple(next_[~out].T)]
            for mask, name in ((out, "xyz"[a] + str(up)), (solid, "body")):
                p = cells[mask].copy(); p[:, a] += up
                ring = []
                for s, t in ((0, 0), (1, 0), (1, 1), (0, 1)): q = p.copy(); q[:, b] += s; q[:, c] += t; ring.append(node(q))
                walls.setdefault(name, []).append(np.stack(ring, 1))
    walls = {n: np.concatenate(v) for n, v in walls.items()}
    used, inverse = np.unique(corners, return_inverse=True); corners = inverse.reshape(-1, 8)
    nx, ny = shape[0] + 1, shape[1] + 1
    points = np.column_stack([d["lines"][0][used % nx], d["lines"][1][used // nx % ny], d["lines"][2][used // nx // ny]])
    with open(case / "mesh.su2", "w", newline="\n") as f:
        f.write("NDIME= 3\nNELEM= %d\n" % len(corners)); np.savetxt(f, np.column_stack([np.full(len(corners), 12), corners]), "%d")
        f.write("NPOIN= %d\n" % len(points)); np.savetxt(f, points, "%.12g")
        f.write("NMARK= %d\n" % len(walls))
        for n, v in walls.items(): f.write("MARKER_TAG= %s\nMARKER_ELEMS= %d\n" % (n, len(v))); np.savetxt(f, np.column_stack([np.full(len(v), 9), np.searchsorted(used, v)]), "%d")
    T0, rho, nu, conduction, capacity = d["air"]
    side = dict(zip(("x0", "x1", "y0", "y1", "z0", "z1"), d["sides"].astype(int)))
    hot = d["bodies"].max() > T0
    speed = np.linalg.norm(d["wind"])
    of = lambda kind: [n for n, v in side.items() if v == kind]
    text = {
        "SOLVER": "INC_NAVIER_STOKES" if model == "laminar" else "INC_RANS", "KIND_TURB_MODEL": "NONE" if model == "laminar" else "SST", "MATH_PROBLEM": "DIRECT",
        "INC_DENSITY_MODEL": "CONSTANT", "INC_ENERGY_EQUATION": "YES" if hot else "NO", "INC_DENSITY_INIT": rho, "INC_VELOCITY_INIT": "( %.10g, %.10g, %.10g )" % tuple(d["wind"]), "INC_TEMPERATURE_INIT": T0 + 273.15, "INC_NONDIM": "DIMENSIONAL",
        "FLUID_MODEL": "CONSTANT_DENSITY", "SPECIFIC_HEAT_CP": capacity / rho, "VISCOSITY_MODEL": "CONSTANT_VISCOSITY", "MU_CONSTANT": rho * nu, "CONDUCTIVITY_MODEL": "CONSTANT_CONDUCTIVITY", "THERMAL_CONDUCTIVITY_CONSTANT": conduction, "TURBULENT_CONDUCTIVITY_MODEL": "CONSTANT_PRANDTL_TURB", "PRANDTL_TURB": 0.9,
        "REF_AREA": 1, "REF_LENGTH": 1, "REF_ORIGIN_MOMENT_X": 0, "REF_ORIGIN_MOMENT_Y": 0, "REF_ORIGIN_MOMENT_Z": 0, "FREESTREAM_TURBULENCEINTENSITY": 0.05, "FREESTREAM_TURB2LAMVISCRATIO": 10,
        ("MARKER_ISOTHERMAL" if hot else "MARKER_HEATFLUX"): "( body, %.10g )" % (d["bodies"].max() + 273.15 if hot else 0),
        "MARKER_FAR": "( %s )" % ", ".join(of(2) + of(3)), "MARKER_SYM": "( %s )" % ", ".join(of(1)) if of(1) else "NONE", "MARKER_MONITORING": "( body )", "MARKER_PLOTTING": "( body )",
        "NUM_METHOD_GRAD": "WEIGHTED_LEAST_SQUARES", "CFL_NUMBER": 15, "CFL_ADAPT": "NO", "ITER": rounds, "LINEAR_SOLVER": "FGMRES", "LINEAR_SOLVER_PREC": "ILU", "LINEAR_SOLVER_ERROR": 0.05, "LINEAR_SOLVER_ITER": 8, "MGLEVEL": 0,
        "CONV_NUM_METHOD_FLOW": "FDS", "MUSCL_FLOW": "YES", "SLOPE_LIMITER_FLOW": "VENKATAKRISHNAN_WANG", "VENKAT_LIMITER_COEFF": 0.05, "TIME_DISCRE_FLOW": "EULER_IMPLICIT", "CONV_NUM_METHOD_TURB": "SCALAR_UPWIND", "MUSCL_TURB": "NO", "TIME_DISCRE_TURB": "EULER_IMPLICIT", "CFL_REDUCTION_TURB": 1.0,
        "CONV_RESIDUAL_MINVAL": -30, "CONV_FIELD": "RMS_PRESSURE", "MESH_FILENAME": "mesh.su2", "MESH_FORMAT": "SU2", "OUTPUT_FILES": "( RESTART_ASCII )", "RESTART_FILENAME": "result.csv", "CONV_FILENAME": "history", "TABULAR_FORMAT": "CSV", "OUTPUT_WRT_FREQ": 100000,
        "SCREEN_OUTPUT": "( INNER_ITER, RMS_PRESSURE, RMS_VELOCITY-X, FORCE_X, FORCE_Y, TOTAL_HEATFLUX )", "SCREEN_WRT_FREQ_INNER": 25, "HISTORY_OUTPUT": "( ITER, RMS_RES, AERO_COEFF, HEAT )",
    }
    (case / "flow.cfg").write_text("".join("%s= %s\n" % v for v in text.items()), newline="\n")
    print("%s: %d bricks, %d points, %s" % (case.name, len(corners), len(points), model))

def read(d, case):
    case = pathlib.Path(case); ours = d["result"]
    with open(case / "history.csv") as f: rows = [{k.strip().strip('"'): v for k, v in r.items() if k} for r in csv.DictReader(f)]
    last, early = rows[-1], rows[max(0, len(rows) - 100)]
    rho = d["air"][1]; push = 0.5 * rho * np.dot(d["wind"], d["wind"])
    get = lambda r, *names: next((float(r[n]) for n in names if n in r), float("nan"))
    force = lambda r: np.array([get(r, "CFx"), get(r, "CFy")]) * push
    F, G = force(last), force(early)
    print("%s after %d rounds, the force changed %.1e in the last 100" % (case.name, len(rows), np.linalg.norm(F - G) / np.linalg.norm(F)))
    say = lambda name, a, b, unit: print("   %s: this program %.4g, SU2 %.4g %s (%+.1f %%)" % (name, a, b, unit, 100 * (a / b - 1)))
    say("force along x", ours[0], F[0], "N")
    if abs(F[1]) > 1e-3 * abs(F[0]): say("force along y", ours[1], F[1], "N"); say("turn around z", ours[2], get(last, "CMz") * push, "N m")
    if d["bodies"].max() > d["air"][0]: say("heat", ours[3], abs(get(last, "HF", "TotalHeat", "Heat_Total")), "W")
    if "house" in case.name:                                # to the right through the plane x = 0, inside of the house
        with open(case / "result.csv") as f: head = [v.strip().strip('"') for v in f.readline().split(",")]; v = np.loadtxt(f, delimiter=",", usecols=range(len(head)))
        at = {n: v[:, i] for i, n in enumerate(head)}
        on = (np.abs(at["x"]) < 1e-9) & (np.abs(at["y"]) < 0.13001) & (np.abs(at["z"]) < 1e-9)
        k = np.argsort(at["y"][on]); y, u = at["y"][on][k], at["Velocity_x"][on][k]
        say("air through the middle", ours[4], (np.diff(y) * (u[1:] + u[:-1]) / 2).sum() * (d["lines"][2][-1] - d["lines"][2][0]), "m3/s")

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("what", choices=["make", "read"]); p.add_argument("bricks"); p.add_argument("case")
    p.add_argument("--split", type=int, default=1); p.add_argument("--model", default="laminar"); p.add_argument("--rounds", type=int, default=600)
    a = p.parse_args()
    d = split(load(a.bricks), a.split)
    make(d, a.case, a.model, a.rounds) if a.what == "make" else read(d, a.case)
