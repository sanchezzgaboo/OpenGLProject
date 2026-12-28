# Figures for a document

Any plot of the program can go to a document as a figure with the letters of LaTeX: a graph, the values along a cut, the signals of a motor, a transmission line, a surface or the colors of a field.

- [In one minute](#in-one-minute)
- [Which file to choose](#which-file-to-choose)
- [Why not only PGFPlots](#why-not-only-pgfplots)
- [What can be changed](#what-can-be-changed)
- [Names, units and formulas](#names-units-and-formulas)
- [Several graphs, one under the other](#several-graphs-one-under-the-other)
- [Measurements and their errors](#measurements-and-their-errors)
- [Notes and marks](#notes-and-marks)
- [Change it later](#change-it-later)
- [From the command line](#from-the-command-line)
- [How it is made](#how-it-is-made)
- [What it cannot do](#what-it-cannot-do)

## In one minute

1. Make the graph, and press **Ctrl + P** (or **File**, **Figure for a document...**). The window shows the page as it will be printed.
2. In **For**, choose where it goes: an article of one or two columns, a report, slides...
3. Click **Save as...** and save the PDF in the folder of your document.
4. Click **Copy LaTeX** and paste it where the figure goes:

```latex
\begin{figure}[htbp]
  \centering
  \includegraphics{voltage.pdf}
  \caption{Write here what it shows.}
  \label{fig:voltage}
\end{figure}
```

There is no `width=...` on purpose. The figure already has its size in centimetres, so its letters keep the size that you chose, and they are the same in all your figures. If you change its width in LaTeX, the letters change too.

To know how wide your column is, write `\the\linewidth` in the document, compile it, and divide that number by 28.45. That is the width in centimetres.

## Which file to choose

| File | What it is | When |
|---|---|---|
| **PDF** | Lines and letters without pixels, with the letters of LaTeX (Latin Modern) | Almost always |
| **PDF and LaTeX texts** | The drawing in a PDF, and a small `.tex` that writes the names and the numbers with the font of your document | The document has another font, or the names have commands of your own |
| **PGFPlots code** | A `.tex` with an `axis` and the points of the curves | You want to change it by hand, or your professor asks for it |
| **SVG** | The same drawing for the web, Word or Inkscape | It is not for LaTeX |
| **PNG** | Pixels | Something that does not accept the others |

With **PDF and LaTeX texts** the document needs `\usepackage{graphicx}` and `\usepackage{xcolor}`, and the figure is added with `\input{voltage.tex}`. It can have another width, and the letters stay equal: write `\def\figurewidth{0.8\linewidth}` before it. With **PGFPlots code** it needs `\usepackage{pgfplots}`.

## Why not only PGFPlots

[PGFPlots](https://ctan.org/pkg/pgfplots) by Christian Feuersänger is excellent, and this window has many of its options with the same meaning. But LaTeX has to calculate and draw every point again each time that you compile, in a language that was made for texts. With a few figures of some hundred points it takes many seconds, and a drawing in space or a field of colors can take more, or need more memory than LaTeX has.

Here the figure is drawn once, by a program that already knows the curves. LaTeX only puts a finished page in its place, which is as quick as a photo.

A PDF from this window and the same curves in PGFPlots look almost equal, and a document can have both.

## What can be changed

Leave the mouse over the name of a row to see what it does. All the rows are in [the list of options](OPTIONS.md#figure).

| Page | What it has |
|---|---|
| **Figure** | The size on the paper, the letters, the thickness of the lines, the title, the frame, the grid, the small marks, the proportion, the colors, and where the names of the lines go |
| **Axes** | For each one: its name, its limits, linear or logarithmic, where the numbers are, how they are written, and another unit |
| **Lines** | For each curve: its name, in which graph it is, if it is a line, steps, bars, stems, marks or an area, its dashes, its thickness, its marks and its color |
| **Notes** | Texts on the graph, with an arrow if you want |

The colors are the ones of the list, but darker when they would not be seen on white. **Only black** draws each line with other dashes, for a journal without colors. In a document that can be printed in gray, add dashes or marks too.

To have the same look in all the figures of a document, click **Copy the look** at the end of the page **Figure**, open another graph, and click **Paste the look**. The names, the limits and the notes of that graph do not change.

## Names, units and formulas

What goes between `$` is a formula, as in LaTeX:

```
Voltage $v_C$ (V)
$\frac{1}{\sqrt{LC}}$ (rad/s)
```

The numbers of an axis can have all their digits (`0.002`), a power of ten next to the axis, prefixes such as `k` and `m`, or be parts of pi. If the graph is in seconds and you want milliseconds, write `1000` in **Multiplied by** and `Time (ms)` in the name.

To name some places, as a book does, write them in **Only at**, and what is written there in **Written as**. For a converter with the duty cycle `D` and the period `T`: `0, D T, T` and `$0$, $DT$, $T$`. They follow the sliders.

## Several graphs, one under the other

As the signals of a converter, with the same time for all of them. In the page **Lines**, write in **Graph** the number of the graph where each curve goes: 1 is the first one, 2 the one under it. They share the horizontal axis, and each one has its own name and its own limits.

The example **Figures, Signals of a converter** does it, with `0`, `DT` and `T` in the axis of the time. **Bode diagram of a filter** has a logarithmic axis, the same one for the gain and for the phase.

## Measurements and their errors

A table of the list is drawn with marks. In the page **Lines**, open it and write in **Error** what goes over and under each point:

| Write | What it is |
|---|---|
| `0.05` | The same for all the points |
| `5%` | A part of each value |
| `0.02 y + 0.05` | As in the datasheet of an instrument: 2% of the value, and something more |

The example **Figures, Measurements with their errors** has the points, the bars and the line of `fit(...)`.

## Notes and marks

In the page **Notes**, click **+ Add a note** and then the place of the figure where it goes. Drag it to move it. Its place is in the values of the axes, and it can be a formula, so a note at `(D T, V)` follows the sliders. With **Arrow to** an arrow starts at the text.

The points of the list, the answers of `solve(...)` and the ones of `extrema(...)` are drawn with marks. The gray points of interest that appear when a curve is selected are only for the screen: write a note at the ones that you need.

## Change it later

The options are saved in the `.graph`, with the name of the file. So:

- **Ctrl + E** writes the same file again after a change.
- With **Save it each time that the graph is saved**, **Ctrl + S** saves the graph and its figure. LaTeX finds the new one the next time that it compiles.
- The names, the limits and the places can have sliders, so a figure with other values is only a slider that moves.

## From the command line

Without opening the window, for a script or a `Makefile`:

```
OpenGLGrapher buck.graph --figure voltage.pdf
OpenGLGrapher buck.graph --figure voltage.svg --fig width 12 --fig height 6
OpenGLGrapher --example "Circuits/Charge of a capacitor" --figure charge.pgf.tex
```

The end of the name says which file it is: `.pdf`, `.svg`, `.png`, `.tex` (a PDF and the texts of LaTeX) or `.pgf.tex` (PGFPlots). The names of the options after `--fig` are the ones of the file `.graph`, after `figure.`.

## How it is made

1. **The curves**. The screen has pixels, but a figure needs points. So each curve is calculated again with the processor, with more points where it turns and with its jumps and poles separated, until the error on the paper is less than what a printer can show. Regions, streamlines and marks do the same.
2. **The numbers of the axes**. Steps of 1, 2 or 5, so the texts do not touch each other.
3. **The letters**. They come from the fonts Latin Modern, which are the ones of LaTeX, and the formulas are placed with the same rules as in the program.
4. **The page**. A list of lines, areas and texts in points of 1/72 of an inch, that is written as PDF, SVG or pixels.
5. The surfaces and the fields of colors are images inside of the page, at 300 points per inch or more. Their axes, their numbers and their scale are still lines and letters.

The tests check the points against the functions, the axes against known cases, and that the files can be opened. The documents with the figures of the examples were also compiled with pdfLaTeX of TeX Live 2025.

## What it cannot do

- In the PDF and the SVG the letters are shapes, so they cannot be selected or searched. In **PDF and LaTeX texts** they are real text.
- There are no polar axes, axes that go backwards, or a second vertical axis at the right side. For two units, use two graphs, one under the other.
- The drawing of the motor is not a figure, only its signals.
- In **PGFPlots code** the surfaces and the fields of colors are images too.
