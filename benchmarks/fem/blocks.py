"""A second way to calculate magnetic fields with iron that saturates, to check the finite elements of the program (tests/test_fem.cpp).

    python blocks.py          needs: pip install numpy scipy

It shares nothing with the program: here the plane is a grid of rectangles that become larger far away, with bilinear elements, a wall
with A = 0 at 60 times the size, and forces from the tension of the field along a line in the air. Two grids give the value for an endless one.
Lengths in cm.
"""
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as la

MU0 = 4e-7 * math.pi


def axis(marks, h, far):
    """Coordinates with all the marks, steps about h near them, and larger ones far away"""
    marks = sorted(marks)
    out = []
    for a, b in zip(marks, marks[1:]):
        n = max(2, int(math.ceil((b - a) / h)))
        t = np.linspace(0, 1, n + 1)
        t = t - 0.8 * np.sin(2 * math.pi * t) / (2 * math.pi)       # smaller steps near the marks
        out += list(a + (b - a) * t[:-1])
    out.append(marks[-1])
    growth, up, down = 1.25, [], []
    step, x = out[-1] - out[-2], out[-1]
    while x < far: step *= growth; x += step; up.append(x)
    step, x = out[1] - out[0], out[0]
    while x > -far: step *= growth; x -= step; down.append(x)
    return np.array(down[::-1] + out + up)


def curve(mu, js):
    """H, dH/dB and the energy, from a table of B = mu0 H + (2 js / pi) atan(pi mu0 (mu - 1) H / (2 js))"""
    h = np.concatenate([[0], np.logspace(-2, 9, 20000)])
    k = math.pi * MU0 * (mu - 1) / (2 * js)
    b = MU0 * h + 2 * js / math.pi * np.arctan(k * h)
    slope = 1 / (MU0 + MU0 * (mu - 1) / (1 + (k * h) ** 2))
    co = MU0 * h ** 2 / 2 + 2 * js / math.pi * (h * np.arctan(k * h) - np.log1p((k * h) ** 2) / (2 * k))
    return lambda x: (np.interp(x, b, h), np.interp(x, b, slope), np.interp(x, b, h * b - co))


def solve(pieces, h, axial=False, probe=None, line=None):
    """pieces: (x0, x1, y0, y1, {mu, js, br (up), ampere-turns})"""
    xs = {p[0] for p in pieces} | {p[1] for p in pieces}
    ys = {p[2] for p in pieces} | {p[3] for p in pieces}
    if axial: xs.add(0.0)
    for v in ([line] if line is not None else []): ys.add(v)
    far = 60 * max(abs(v) for v in xs | ys)
    x, y = axis(xs, h, far), axis(ys, h, far)
    if axial: x = x[x >= 0]
    x, y = x * 0.01, y * 0.01
    nx, ny = len(x), len(y)
    cx, cy = (x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2
    CX, CY = np.meshgrid(cx, cy, indexing="ij")
    region = -np.ones(CX.shape, int)
    for k, p in enumerate(pieces):
        region[(CX > p[0] * 0.01) & (CX < p[1] * 0.01) & (CY > p[2] * 0.01) & (CY < p[3] * 0.01)] = k
    dx, dy = np.meshgrid(np.diff(x), np.diff(y), indexing="ij")
    ix, iy = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), indexing="ij")
    nodes = np.stack([(ix + a) * ny + iy + b for a, b in ((0, 0), (1, 0), (0, 1), (1, 1))], -1).reshape(-1, 4)
    region, dx, dy, x0 = region.ravel(), dx.ravel(), dy.ravel(), x[ix].ravel()
    J, br = np.zeros(len(dx)), np.zeros(len(dx))
    linear = np.full(len(dx), 1 / MU0)
    irons = []
    for k, p in enumerate(pieces):
        m, inside = p[4], region == k
        if "at" in m: J[inside] = m["at"] / ((p[1] - p[0]) * (p[3] - p[2]) * 1e-4)
        br[inside] = m.get("br", 0)
        linear[inside] = 1 / (MU0 * m.get("mu", 1))
        if "js" in m: irons.append((inside, curve(m["mu"], m["js"])))
    g = 0.5 - 0.5 / math.sqrt(3)
    points = [(a, b) for a in (g, 1 - g) for b in (g, 1 - g)]
    free = np.ones(nx * ny, bool)
    grid = np.arange(nx * ny).reshape(nx, ny)
    for edge in (grid[0], grid[-1], grid[:, 0], grid[:, -1]): free[edge] = False
    data = []
    for a, b in points:
        n = np.array([(1 - a) * (1 - b), a * (1 - b), (1 - a) * b, a * b])
        nx_ = np.array([-(1 - b), 1 - b, -b, b])[None, :] / dx[:, None]
        ny_ = np.array([-(1 - a), -a, 1 - a, a])[None, :] / dy[:, None]
        r = x0 + a * dx
        w = dx * dy / 4 * (2 * math.pi * r if axial else 1)
        gx = nx_ + (n[None, :] / r[:, None] if axial else 0)
        data.append((n, gx, ny_, w))
    sign = 1 if axial else -1                # Bup = +dA/dr + A/r around the axis, and -dA/dx in the plane
    load = np.zeros(nx * ny)
    A = np.zeros(nx * ny)
    rows, cols = np.repeat(nodes, 4, 1).ravel(), np.tile(nodes, (1, 4)).ravel()
    for n, gx, gy, w in data:
        np.add.at(load, nodes, w[:, None] * J[:, None] * n[None, :] + sign * (linear * br * w)[:, None] * gx)

    def state(A, all=True):
        """Energy, and its first and second derivatives. The solution is where the energy is smallest"""
        energy, first, second = -load @ A, -load, 0
        for n, gx, gy, w in data:
            bx, by = (gx * A[nodes]).sum(1), (gy * A[nodes]).sum(1)
            b = np.hypot(bx, by)
            nu, extra, e = linear.copy(), np.zeros(len(b)), linear * b * b / 2
            for inside, f in irons:
                h, slope, e[inside] = f(b[inside])
                nu[inside] = np.where(b[inside] > 1e-9, h / np.maximum(b[inside], 1e-30), linear[inside])
                extra[inside] = (slope - nu[inside]) / np.maximum(b[inside], 1e-9) ** 2
            energy += (w * e).sum()
            if not all: continue
            along = bx[:, None] * gx + by[:, None] * gy
            first = first + np.bincount(nodes.ravel(), ((nu * w)[:, None] * along).ravel(), nx * ny)
            second = second + (nu * w)[:, None, None] * (gx[:, :, None] * gx[:, None, :] + gy[:, :, None] * gy[:, None, :]) \
                + (extra * w)[:, None, None] * along[:, :, None] * along[:, None, :]
        return energy, first, second

    whole = np.linalg.norm(load[free])
    for step in range(60):
        energy, first, second = state(A)
        wrong = np.linalg.norm(first[free]) / whole
        if wrong < 1e-8: break
        K = sp.csr_matrix((second.ravel(), (rows, cols)), shape=(nx * ny,) * 2)[free][:, free]
        way = np.zeros(nx * ny)
        way[free] = -la.spsolve(K.tocsc(), first[free])
        part, down = 1.0, first[free] @ way[free]
        while part > 1e-6 and state(A + part * way, False)[0] > energy + 1e-4 * part * down: part /= 2
        A = A + part * way
        if part <= 1e-6: break                # only rounding is left
        out = {"steps": step, "wrong": wrong}
    links = np.zeros(len(pieces))
    for q, (n, gx, gy, w) in enumerate(data):
        a = (n[None, :] * A[nodes]).sum(1)
        for k, p in enumerate(pieces): links[k] += (a * w)[region == k].sum() / ((p[1] - p[0]) * (p[3] - p[2]) * 1e-4)
    out["links"] = links
    if probe:
        k = np.argmin(np.hypot(x0 + dx / 2 - probe[0] * 0.01, y[iy].ravel() + dy / 2 - probe[1] * 0.01))
        gx = np.mean([d[1][k] for d in data], 0); gy = np.mean([d[2][k] for d in data], 0)
        out["b"] = math.hypot(gx @ A[nodes[k]], gy @ A[nodes[k]])
    if line is not None:                     # up, of what is over the line
        j = int(np.argmin(abs(y - line * 0.01)))
        total = 0
        for side in (j - 1, j):              # the mean of both sides
            e = iy.ravel() == side
            ax, ay, an = (A[nodes[e]] * np.array([-.5, .5, -.5, .5])).sum(1) / dx[e], (A[nodes[e]] * np.array([-.5, -.5, .5, .5])).sum(1) / dy[e], A[nodes[e]].mean(1)
            r = x0[e] + dx[e] / 2
            up, across = ax + (an / r if axial else 0), ay
            total += ((up ** 2 - across ** 2) / (2 * MU0) * dx[e] * (2 * math.pi * r if axial else 1)).sum() / 2
        out["force"] = -total
    return out


def endless(case):
    name, key, pieces, h, more = case
    get = (lambda s: s["force"]) if isinstance(key, str) else (lambda s: s["links"] @ key)
    a, b = (get(solve(pieces, s, **more)) for s in (h * 2, h))
    return f"{name:42s} {a:.6g} {b:.6g} -> {b + (b - a) / 3:.6g}"


def cases():
    steel, iron = dict(mu=1500, js=2.05), dict(mu=5000, js=2.15)
    yield "magnet over steel, force down (N/m)", "force", [(-1, 1, 0, 1, dict(mu=1.05, br=1.3)), (-1.5, 1.5, -1.2, -0.5, steel)], 0.08, dict(line=-0.25)
    for i in (400, 3000, 12000):
        core = [(-3, 3, -3, 3, iron), (-2, 2, -2, 2, {}), (-2, -1.6, -1.5, 1.5, dict(at=i)), (-3.4, -3, -1.5, 1.5, dict(at=-i))]
        yield f"core with {i} A, flux of a turn (Wb/m)", np.array([0, 0, 1, -1]), core, 0.1, {}
    for i in (400, 20000):
        plunger = [(0, 0.9, 1.5, 3.5, steel), (1, 1.5, -1, 1, dict(at=i)), (0, 0.9, -1, 1.2, steel)]
        yield f"plunger, {i} A, force up (N)", "force", plunger, 0.08, dict(axial=True, line=1.35)
        yield f"plunger, {i} A, flux of a turn (Wb)", np.array([0, 1, 0]), plunger, 0.08, dict(axial=True, line=1.35)


if __name__ == "__main__":
    from multiprocessing import Pool
    with Pool(3) as pool:
        for text in pool.imap(endless, list(cases())): print(text, flush=True)
