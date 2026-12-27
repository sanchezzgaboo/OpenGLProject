# Writes the pages of the docs that repeat what the program says: docs/OPTIONS.md, docs/FUNCTIONS.md and docs/EXAMPLES.md
#   python docs/make.py            writes them
#   python docs/make.py --check    only says if they are not up to date, for the tests
# The texts are in src/help.cpp, and in the lines with # of each example. Change them there, and not in these three pages
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTE = "<!-- Written by docs/make.py. Do not change it here: change {} and run it again -->\n\n"


def unescape(s):
    return s.encode("latin-1", "backslashreplace").decode("unicode_escape").encode("latin-1").decode("utf-8") if "\\" in s else s


def tables():
    source = (ROOT / "src/help.cpp").read_text(encoding="utf-8")
    parts = source.split("functionHelps() {", 1)
    text = r'"((?:[^"\\]|\\.)*)"'
    rows = [[unescape(x) for x in m] for m in re.findall(r"^\s*\{" + r",\s*".join([text] * 3) + r"\},", parts[0], re.M)]
    functions = [[unescape(x) for x in m] for m in re.findall(r"^\s*\{" + r",\s*".join([text] * 4) + r"\},", parts[1], re.M)]
    return rows, functions


def cell(s):
    return s.replace("|", "\\|").replace("\n", " ")


def code(s):
    return "`" + cell(s) + "`"


def groups(items, key):
    out = {}
    for item in items:
        out.setdefault(key(item), []).append(item)
    return out


def anchor(s):
    return re.sub(r"[^a-z0-9 -]", "", s.lower()).replace(" ", "-")


PANELS = {
    "Materials": "Simulate, Materials. The pieces and the parts are in the list of lines, and these are the options of the calculation. Some rows are only there when they do something.",
    "Smoke film": "Simulate, Materials, Smoke, Film. How it works is in [the page of the film](GAS.md).",
    "Wires": "Simulate, Wires: the magnetic field of currents that go through thin wires.",
    "Antennas": "Simulate, Antennas: wires with a source of radio frequency.",
    "Equations": "Simulate, Equations: what changes with time, from a formula for its derivative.",
    "Quantum": "Simulate, Quantum: one particle in a potential.",
    "Lines": "Simulate, Lines: a cable or a track, with a source and a load.",
    "Motor": "Simulate, Motor: a stepper motor with its drive. How it works is in [the page of the motor](MOTOR.md).",
}


def options(rows):
    out = "# All the options of the simulations\n\n" + NOTE.format("src/help.cpp")
    out += "The program shows the same texts: leave the mouse for a moment over the name of a row. The buttons and the boxes of each row have their own text too.\n\n"
    names = groups(rows, lambda r: r[0])
    out += "\n".join(f"- [{n}](#{anchor(n)})" for n in names) + "\n"
    for name, some in names.items():
        out += f"\n## {name}\n\n{PANELS[name]}\n\n| Row | What it is |\n|---|---|\n"
        out += "".join(f"| **{cell(row)}** | {cell(text)} |\n" for _, row, text in some)
    return out


KEYS = {"\\frac{d}{dx}": "d/dx", "\\frac{\\partial}{\\partial x}": "d/dx, partial", "log_": "log_a(x)", "oint_(|z|=1) ": "oint_(|z|=1)"}


def functions_page(functions):
    out = "# All the functions and symbols\n\n" + NOTE.format("src/help.cpp")
    out += "Write them with the keyboard, or click them in **Functions** or in the menu **Insert**. In the program, the same text appears when the mouse is over each button, and **Help** has a search.\n\n"
    names = groups(functions, lambda f: f[1])
    out += "\n".join(f"- [{n}](#{anchor(n)})" for n in names) + "\n"
    for name, some in names.items():
        out += f"\n## {name}\n\n| Write | What it does | Example |\n|---|---|---|\n"
        for keys, _, text, example in some:
            shown = KEYS.get(keys, keys + " )" if keys.endswith("(") else keys)
            out += f"| {code(shown)} | {cell(text)} | {code(example)} |\n"
    return out


CHECK = "How to check:"
# Where each topic is explained
MORE = {"Motors": "[the motor and its drive](MOTOR.md)", "Smoke": "[the film](GAS.md) and [the final state](FLOW.md)", "Magnetic materials": "[the method and its tests](FEM.md)", "Electric fields": "[the method and its tests](FEM.md)", "Induced currents": "[the method and its tests](FEM.md)", "Electromagnetic waves": "[the method and its tests](FEM.md)"}


def example_files():
    """The ones of the repository. A graph that somebody saved in the folder is not in the page"""
    try:
        names = subprocess.run(["git", "ls-files", "-z", "examples"], cwd=ROOT, capture_output=True, check=True).stdout.decode("utf-8").split("\0")
        files = [ROOT / n for n in names if n.endswith(".graph") and (ROOT / n).exists()]
    except (OSError, subprocess.CalledProcessError):
        files = []
    return sorted(files or (ROOT / "examples").glob("*/*.graph"), key=lambda f: (f.parent.name.lower(), f.stem.lower()))


def examples_page():
    topics = {}
    for file in example_files():
        notes = [line[1:].strip() for line in file.read_text(encoding="utf-8").splitlines() if line.startswith("#")]
        topics.setdefault(file.parent.name, []).append((file.stem, [n for n in notes if n]))
    count = sum(len(t) for t in topics.values())
    out = "# All the examples\n\n" + NOTE.format("the lines with # of the file of the example")
    out += f"There are {count}. Open them in the menu **Examples**. The same text is in the program, in the window **About this graph**: the button **i** at the right side shows it and hides it.\n\n"
    out += " | ".join(f"[{t}](#{anchor(t)})" for t in topics) + "\n"
    for topic, some in topics.items():
        out += f"\n## {topic}\n\n"
        if topic in MORE:
            out += f"More about it: {MORE[topic]}.\n\n"
        for name, notes in some:
            text = [n for n in notes if not n.startswith(CHECK)]
            checks = [n[len(CHECK):].strip() for n in notes if n.startswith(CHECK)]
            out += f"- **{name}**. " + " ".join(text) + "".join(f"\n  - *How to check it*: {c}" for c in checks) + "\n"
    return out


def main():
    rows, functions = tables()
    assert len(rows) > 80 and len(functions) > 100, "the texts of src/help.cpp were not found"
    pages = {"OPTIONS.md": options(rows), "FUNCTIONS.md": functions_page(functions), "EXAMPLES.md": examples_page()}
    old = []
    for name, text in pages.items():
        path = ROOT / "docs" / name
        now = path.read_text(encoding="utf-8") if path.exists() else ""
        if now == text:
            continue
        old.append(name)
        if "--check" not in sys.argv:
            path.write_text(text, encoding="utf-8", newline="\n")
    print(("Not up to date: " if "--check" in sys.argv else "Written: ") + ", ".join(old) if old else "All the pages are up to date")
    return 1 if old and "--check" in sys.argv else 0


if __name__ == "__main__":
    sys.exit(main())
