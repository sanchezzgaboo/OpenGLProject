"""Simulates buck converters with QSPICE, for the comparison with the formulas of the program.

    python benchmarks/spice/buck.py              writes tests/data/buck_*.csv, which tests_simulation reads
    python benchmarks/spice/buck.py --time       also tells how long QSPICE takes

It needs QSPICE (https://www.qorvo.com/design-hub/design-tools/interactive/qspice) in its usual folder.
Each file has the time in ms, the voltage of the load and the current of the inductor.
"""
import bisect, csv, os, subprocess, sys, tempfile, time

QSPICE = os.environ.get("QSPICE", r"C:\Program Files\QSPICE")
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests", "data")
SAMPLES = 400

# f in kHz, L in mH, C in mF and time in ms, as in the example of the program
#   load:   resistor, or a resistor with an inductor M in series
#   diode:  the lower switch is a Schottky diode, and the current cannot go back
CASES = {
    "resistor":  dict(V=24, D=0.5, f=20, L=0.1, C=0.1, R=4, time=5),
    "low_duty":  dict(V=12, D=0.275, f=10, L=0.22, C=0.047, R=1.5, time=5),
    "inductive": dict(V=24, D=0.4, f=20, L=0.1, C=0.1, R=4, M=0.5, time=5),
    "losses":    dict(V=24, D=0.5, f=20, L=0.1, C=0.1, R=4, r=0.15, time=5),
    "diode":     dict(V=24, D=0.5, f=20, L=0.1, C=0.1, R=4, time=5, diode=True),
}


def netlist(V, D, f, L, C, R, time, M=0, r=0, diode=False):
    period, edge = 1e-3 / f, 1e-9             # the switch changes in the middle of each edge
    load = f"Rload out load {R}\nLload load 0 {M}m" if M else f"Rload out 0 {R}"
    low = "D1 0 sw DS\n.model DS D(Is=1u N=1.05 Rs=5m)" if diode else "S2 sw 0 0 g LOW\n.model LOW SW(Ron=1u Roff=100Meg Vt=-0.5 Vh=0)"
    series = f"Rs sw a {r}\nL1 a out {L}m" if r else f"L1 sw out {L}m"
    return f"""* Buck converter
Vin in 0 {V}
Vg g 0 PULSE(0 1 0 {edge} {edge} {D * period - edge:.12g} {period:.12g})
S1 in sw g 0 HIGH
.model HIGH SW(Ron=1u Roff=100Meg Vt=0.5 Vh=0)
{low}
{series}
C1 out 0 {C}m
{load}
.tran 0 {time}m 0 20n uic
.options reltol=1e-7 abstol=1e-9 vntol=1e-9
.end
"""


def simulate(name, case):
    with tempfile.TemporaryDirectory() as folder:
        with open(os.path.join(folder, "buck.cir"), "w") as file:
            file.write(netlist(**case))
        start = time.perf_counter()
        subprocess.run([os.path.join(QSPICE, "QSPICE64.exe"), "buck.cir"], cwd=folder, check=True, capture_output=True, timeout=120)
        seconds = time.perf_counter() - start
        subprocess.run([os.path.join(QSPICE, "QUX.exe"), "-Export", "buck.qraw", "V(out),I(L1)", "all", "CSV"], cwd=folder, check=True, capture_output=True, timeout=120)
        with open(os.path.join(folder, "buck.csv")) as file:
            rows = [[float(v) for v in row] for row in list(csv.reader(file))[1:]]
    times = [row[0] for row in rows]
    path = os.path.join(DATA, f"buck_{name}.csv")
    with open(path, "w", newline="\n") as file:
        for k in range(1, SAMPLES + 1):
            # Not a multiple of the period, so the samples are in all the parts of the wave
            t = case["time"] * 1e-3 * (k - 0.381966) / SAMPLES
            i = min(max(bisect.bisect_left(times, t), 1), len(times) - 1)
            a, b = rows[i - 1], rows[i]
            w = (t - a[0]) / (b[0] - a[0]) if b[0] > a[0] else 0
            file.write(f"{t * 1e3:.10g},{a[1] + (b[1] - a[1]) * w:.9g},{a[2] + (b[2] - a[2]) * w:.9g}\n")
    print(f"{name:10} {len(rows):7} points" + (f", {seconds:.2f} s" if "--time" in sys.argv else ""))


os.makedirs(DATA, exist_ok=True)
for name, case in CASES.items():
    simulate(name, case)
