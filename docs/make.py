# Writes the pages of the docs that repeat what the program says: docs/OPTIONS.md, docs/FUNCTIONS.md and docs/EXAMPLES.md.
# And the graphs of the road, in readme.md and in docs/road.html, from docs/road.txt
#   python docs/make.py            writes them
#   python docs/make.py --check    only says if they are not up to date, for the tests
# The texts are in src/document/help.cpp, and in the lines with # of each example. Change them there, and not in these three pages
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NOTE = "<!-- Written by docs/make.py. Do not change it here: change {} and run it again -->\n\n"


def unescape(s):
    return s.encode("latin-1", "backslashreplace").decode("unicode_escape").encode("latin-1").decode("utf-8") if "\\" in s else s


def tables():
    source = (ROOT / "src/document/help.cpp").read_text(encoding="utf-8")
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
    out = "# All the options of the simulations\n\n" + NOTE.format("src/document/help.cpp")
    out += "The program shows the same texts: leave the mouse for a moment over the name of a row. The buttons and the boxes of each row have their own text too.\n\n"
    names = groups(rows, lambda r: r[0])
    out += "\n".join(f"- [{n}](#{anchor(n)})" for n in names) + "\n"
    for name, some in names.items():
        out += f"\n## {name}\n\n{PANELS[name]}\n\n| Row | What it is |\n|---|---|\n"
        out += "".join(f"| **{cell(row)}** | {cell(text)} |\n" for _, row, text in some)
    return out


KEYS = {"\\frac{d}{dx}": "d/dx", "\\frac{\\partial}{\\partial x}": "d/dx, partial", "log_": "log_a(x)", "oint_(|z|=1) ": "oint_(|z|=1)"}


def functions_page(functions):
    out = "# All the functions and symbols\n\n" + NOTE.format("src/document/help.cpp")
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
MORE = {"Motors": "[the motor and its drive](MOTOR.md)", "Solids": "[how solids bend and move](SOLIDS.md)", "Smoke": "[the film](GAS.md) and [the final state](FLOW.md)", "Magnetic materials": "[the method and its tests](FEM.md)", "Electric fields": "[the method and its tests](FEM.md)", "Induced currents": "[the method and its tests](FEM.md)", "Electromagnetic waves": "[the method and its tests](FEM.md)"}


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


SIZES = {"S": "some hours", "M": "some days", "L": "some weeks", "XL": "more"}


def road():
    """The steps of docs/road.txt. One can start when all that it needs is done"""
    branches, steps = {}, {}
    for line in (ROOT / "docs/road.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        c = [x.strip() for x in line.split("|")]
        if c[0] == "branch":
            branches[c[1]] = {"name": c[2], "about": c[3]}
            continue
        assert len(c) == 8 and c[1] not in steps and c[2] in branches, line
        done = c[0] == "done"
        steps[c[1]] = {"branch": c[2], "state": c[0], "day" if done else "size": c[3], "name": c[4], "needs": [n.strip() for n in c[5].split(",") if n.strip()], "gives": c[6], "page" if done else "check": c[7]}
    for id, s in steps.items():
        for n in s["needs"]:
            assert n in steps and (s["state"] != "done" or steps[n]["state"] == "done"), f"{id} needs {n}"
        if s["state"] != "done":
            s["state"] = "open" if all(steps[n]["state"] == "done" for n in s["needs"]) else "waits"
    def after(id, seen):
        for k, s in steps.items():
            if id in s["needs"] and k not in seen:
                seen.add(k)
                after(k, seen)
        return seen
    for id, s in steps.items():
        s["opens"] = len(after(id, set()))
    return branches, steps


def picture(steps, chosen, others=()):
    """A graph of Mermaid, that GitHub draws. The shapes say the same as the colors"""
    shape = {"done": '["{}"]', "open": '(["{}"])', "waits": '{{{{"{}"}}}}'}
    out = "```mermaid\nflowchart LR\n"
    out += "    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff\n    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px\n"
    out += "    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4\n    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111\n"
    for id in list(chosen) + [o for o in others if o not in chosen]:
        s = steps[id]
        # Lines of about 20 letters, because the graph is wide
        words, lines = s["name"].split(" "), [""]
        for w in words:
            if len(lines[-1]) + len(w) > 19 and lines[-1]:
                lines.append("")
            lines[-1] = (lines[-1] + " " + w).strip()
        out += f"    {id}_" + shape[s["state"]].format("<br/>".join(lines)) + ":::" + (s["state"] if id in chosen else "other") + "\n"
    for id in chosen:
        for n in steps[id]["needs"]:
            out += f"    {n}_ {'-->' if steps[id]['state'] == 'done' else '-.->'} {id}_\n"
    return out + "```\n"


def road_section(branches, steps):
    count = {k: sum(s["state"] == k for s in steps.values()) for k in ("done", "open", "waits")}
    out = f"**{count['done']}** steps are done, **{count['open']}** can start now, and **{count['waits']}** wait for another one.\n\n"
    out += "### How it grew\n\nEach arrow goes from something to what needed it.\n\n"
    out += picture(steps, [k for k, s in steps.items() if s["state"] == "done"])
    out += "\n### What comes next\n\nOpen a branch to walk through it. A box is done, a round one can start now, and one with a dashed border waits for the ones before it. The gray boxes are from other branches.\n\n"
    for b, about in branches.items():
        some = {k: s for k, s in steps.items() if s["branch"] == b}
        missing = {k: s for k, s in some.items() if s["state"] != "done"}
        near = [k for k, s in some.items() if s["state"] == "done"]
        others = [n for s in some.values() for n in s["needs"] if n not in some]
        out += f"<details>\n<summary><b>{about['name']}</b>: {about['about'][0].lower() + about['about'][1:]}. {len(near)} done, {sum(s['state'] == 'open' for s in missing.values())} can start, {sum(s['state'] == 'waits' for s in missing.values())} wait</summary>\n\n"
        out += picture(steps, list(some), list(dict.fromkeys(others)))
        out += "\nDone: " + ", ".join(f"[{steps[k]['name']}]({steps[k]['page'][len('readme.md'):] if steps[k]['page'].startswith('readme.md') else steps[k]['page']})" if steps[k]["page"] else steps[k]["name"] for k in near) + ".\n\n"
        out += "| Missing | What it gives | How to know that it is right | Needs | Size |\n|---|---|---|---|---|\n"
        for k, s in missing.items():
            needs = [n for n in s["needs"] if steps[n]["state"] != "done"]
            out += f"| **{cell(s['name'])}** | {cell(s['gives'])} | {cell(s['check'])} | " + (", ".join(steps[n]["name"] for n in needs) if needs else "Nothing, it can start") + f" | {s['size']} |\n"
        out += "\n</details>\n\n"
    first = sorted((s for s in steps.values() if s["state"] == "open"), key=lambda s: (-s["opens"], list(SIZES).index(s["size"])))[:10]
    out += "### Good places to start\n\nThe ones that can start now and that open the most:\n\n| Step | Branch | Steps that wait for it | Size |\n|---|---|---|---|\n"
    out += "".join(f"| **{s['name']}** | {branches[s['branch']]['name']} | {s['opens']} | {s['size']} |\n" for s in first)
    out += "\nThe sizes are only a guess: " + ", ".join(f"{k} is {v}" for k, v in SIZES.items()) + ".\n"
    return out


def between(text, start, end, inside):
    a, b = text.index(start) + len(start), text.index(end)
    return text[:a] + inside + text[b:]


def main():
    rows, functions = tables()
    assert len(rows) > 80 and len(functions) > 100, "the texts of src/document/help.cpp were not found"
    pages = {"OPTIONS.md": options(rows), "FUNCTIONS.md": functions_page(functions), "EXAMPLES.md": examples_page()}
    branches, steps = road()
    pages["../readme.md"] = between((ROOT / "readme.md").read_text(encoding="utf-8"), "<!-- The road. docs/make.py writes it from docs/road.txt -->\n\n", "<!-- End of the road -->", road_section(branches, steps) + "\n")
    data = json.dumps({"branches": branches, "steps": steps}, ensure_ascii=False, indent=0).replace("</", "<\\/")
    pages["road.html"] = between((ROOT / "docs/road.html").read_text(encoding="utf-8"), '<script id="road" type="application/json">\n', "\n</script>", data)
    old = []
    for name, text in pages.items():
        path = ROOT / "docs" / name
        now = path.read_text(encoding="utf-8") if path.exists() else ""
        if now == text:
            continue
        old.append(name.replace("../", ""))
        if "--check" not in sys.argv:
            path.write_text(text, encoding="utf-8", newline="\n")
    print(("Not up to date: " if "--check" in sys.argv else "Written: ") + ", ".join(old) if old else "All the pages are up to date")
    return 1 if old and "--check" in sys.argv else 0


if __name__ == "__main__":
    sys.exit(main())
