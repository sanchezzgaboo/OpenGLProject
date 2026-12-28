// The figure as code of PGFPlots (C. Feuersaenger), for the ones that want to change it inside of their document. The points are already
// calculated and are as few as possible, so LaTeX has less work than with a formula. See figure.h
#include "figure/figure.h"
#include "figure/letters.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace figure {

static std::string number(double v, int digits = 6) {
    char t[40];
    std::snprintf(t, sizeof t, "%.*g", digits, v);
    return std::string(t) == "-0" ? "0" : t;
}

// The page as it is, for the drawings in space
static std::string tikz(const Page& page, const std::shared_ptr<const Image>& image, const std::string& name) {
    std::string s = "\\begin{tikzpicture}[x=1bp, y=1bp]\n\\useasboundingbox (0,0) rectangle (" + number(page.width, 5) + "," + number(page.height, 5) + ");\n";
    const auto at = [](glm::dvec2 p) { return "(" + number(p.x, 5) + "," + number(p.y, 5) + ")"; };
    const auto ink = [](glm::vec3 c) { return "{rgb,1:red," + number(c.r, 3) + ";green," + number(c.g, 3) + ";blue," + number(c.b, 3) + "}"; };
    for (const Item& i : page.items) {
        if (i.type == Item::Text) {
            // The side is a point of the text, so it is an anchor
            const std::string up = i.side.y < 0 ? "base" : i.side.y < 0.25 ? "south" : i.side.y > 0.75 ? "north" : "", across = i.side.x < 0.25 ? "west" : i.side.x > 0.75 ? "east" : "";
            const std::string anchor = up.empty() && across.empty() ? "center" : up + (up.empty() || across.empty() ? "" : " ") + across;
            s += "\\node[anchor=" + anchor + ", inner sep=0pt" + (i.degrees != 0 ? ", rotate=" + number(i.degrees, 4) : "") + ", font=\\fontsize{" + number(i.size, 3) + "}{" + number(1.2 * i.size, 3) + "}\\selectfont] at " + at(i.at) + " {" + forLatex(i.text) + "};\n";
        } else if (i.type == Item::Picture && i.image == image) {
            s += "\\node[anchor=south west, inner sep=0pt] at " + at(i.low) + " {\\includegraphics[width=" + number(i.high.x - i.low.x, 5) + "bp, height=" + number(i.high.y - i.low.y, 5) + "bp]{" + name + "-image.png}};\n";
        } else if (i.type == Item::Picture) {                        // the scale of the colors, in 32 parts
            const int parts = std::min(32, i.image->height);
            for (int k = 0; k < parts; k++) {
                const unsigned char* c = &i.image->pixels[(size_t)((k + 0.5) / parts * i.image->height) * 4 * i.image->width];
                const double tall = (i.high.y - i.low.y) / parts;
                s += "\\fill[color=" + ink(glm::vec3(c[0], c[1], c[2]) / 255.0f) + "] " + at({i.low.x, i.high.y - (k + 1) * tall}) + " rectangle " + at({i.high.x, std::min(i.high.y, i.high.y - k * tall + 0.2)}) + ";\n";
            }
        } else {
            s += (i.type == Item::Fill ? "\\fill[color=" : "\\draw[line width=" + number(i.width, 3) + "bp, line join=round, color=") + ink(i.color) + (i.opacity < 1 ? ", opacity=" + number(i.opacity, 3) : "") + "]";
            size_t p = 0;
            for (const char v : i.path.verbs) {
                if (v == 'M') s += " " + at(i.path.points[p++]);
                else if (v == 'L') s += " -- " + at(i.path.points[p++]);
                else if (v == 'C') { s += " .. controls " + at(i.path.points[p]) + " and " + at(i.path.points[p + 1]) + " .. " + at(i.path.points[p + 2]); p += 3; }
                else s += " -- cycle";
            }
            s += ";\n";
        }
    }
    return s + "\\end{tikzpicture}\n";
}

std::string pgfplots(const Options& o, const Data& d, const std::string& name) {
    const Drawing drawing = layout(o, d);
    std::string s = "% Made by OpenGL Grapher. In the preamble: \\usepackage{pgfplots} \\pgfplotsset{compat=1.17}";
    if (drawing.panels.size() > 1) s += " \\usepgfplotslibrary{groupplots}";
    s += "\n";
    if (d.space) return s + "% The drawing in space is an image. Its box and its texts are of TikZ\n" + tikz(drawing.page, d.image, name);
    s += "\\begin{tikzpicture}\n";
    std::vector<std::string> colors;
    int colored = 0;
    std::vector<Series> series = d.series;
    for (Series& q : series) if (o.colors == Options::Black) { q.color = glm::vec3(0); if (!q.data && q.dash == 1 && !q.lines.empty() && q.plot == 0) q.dash = 1 + colored++ % 4; }
    const auto colorOf = [&](glm::vec3 c) {
        const std::string text = number(c.r, 4) + "," + number(c.g, 4) + "," + number(c.b, 4);
        for (size_t i = 0; i < colors.size(); i++) if (colors[i] == text) return "graph" + std::string(1, (char)('A' + i % 26)) + (i >= 26 ? std::string(1, (char)('A' + i / 26)) : "");
        colors.push_back(text);
        const size_t i = colors.size() - 1;
        const std::string made = "graph" + std::string(1, (char)('A' + i % 26)) + (i >= 26 ? std::string(1, (char)('A' + i / 26)) : "");
        s += "\\definecolor{" + made + "}{rgb}{" + text + "}\n";
        return made;
    };
    for (const Series& q : series) colorOf(q.color);
    const bool many = drawing.panels.size() > 1;
    const double em = o.letters;
    if (many) s += "\\begin{groupplot}[group style={group size=1 by " + std::to_string(drawing.panels.size()) + ", vertical sep=" + number(0.9 * em) + "bp, xticklabels at=edge bottom}]\n";
    static const char* const marks[] = {"none", "*", "o", "square*", "triangle*", "diamond*", "x", "+", "asterisk"};
    for (size_t at = 0; at < drawing.panels.size(); at++) {
        const Panel& p = drawing.panels[at];
        const int k = p.index;
        const bool last = at + 1 == drawing.panels.size();
        const auto font = [&](double size) { return "\\fontsize{" + number(size, 4) + "}{" + number(1.2 * size, 4) + "}\\selectfont"; };
        s += many ? "\\nextgroupplot[\n" : "\\begin{axis}[\n";
        const glm::dvec2 size = p.high - p.low;
        s += "  scale only axis, width=" + number(size.x, 5) + "bp, height=" + number(size.y, 5) + "bp,\n  xmin=" + number(p.from.x, 8) + ", xmax=" + number(p.to.x, 8) + ", ymin=" + number(p.from.y, 8) + ", ymax=" + number(p.to.y, 8) + ",\n";
        if (p.logX) s += "  xmode=log,\n";
        if (p.logY) s += "  ymode=log,\n";
        s += "  font=" + font(em) + ", unbounded coords=jump, clip mode=individual, scaled ticks=false,\n";
        if (d.image) s += "  axis on top,\n";
        s += std::string("  axis lines=") + (o.frame == Options::Box ? "box" : o.frame == Options::Left ? "left, axis line style={-}" : o.frame == Options::Middle ? "middle, inner axis line style={-stealth}" : "none") + ",\n";
        s += std::string("  tick align=") + (o.marks == 1 ? "outside" : "inside") + (o.frame == Options::Left || (o.marks == 1 && o.frame == Options::Box) ? ", tick pos=lower" : "") + (o.marks == 2 ? ", major tick length=0pt, minor tick length=0pt" : "") + ",\n";
        if (o.grid) s += std::string("  grid=") + (o.grid > 1 ? "both" : "major") + (d.image ? ", major grid style={white, opacity=0.35, line width=0.4bp}, minor grid style={white, opacity=0.15, line width=0.3bp},\n" : ", major grid style={gray!35, line width=0.4bp}, minor grid style={gray!15, line width=0.3bp},\n");
        for (const bool vertical : {false, true}) {
            const Ticks& t = vertical ? p.y : p.x;
            const Axis& a = vertical ? o.y[k] : o.x;
            const std::string n = vertical ? "y" : "x";
            std::string major, small, names;
            for (const Tick& q : t.all) {
                if (q.text.empty()) { small += (small.empty() ? "" : ",") + number(q.value, 8); continue; }
                major += (major.empty() ? "" : ",") + number(q.value, 8); names += (names.empty() ? "{" : ",{") + (q.text == " " || (!vertical && !last) ? "" : forLatex(q.text)) + "}";
            }
            s += "  " + n + "tick={" + major + "}, " + n + "ticklabels={" + names + "}, minor " + n + "tick={" + small + "},\n";
            if (a.degrees) s += "  " + n + "ticklabel style={rotate=" + std::to_string(a.degrees) + (vertical ? "" : a.degrees > 0 ? ", anchor=north east" : ", anchor=north west") + "},\n";
            const std::string label = vertical ? (a.label.empty() ? d.y[k] : a.label) : a.label.empty() ? d.x : a.label;
            if (!label.empty() && (vertical || last)) s += "  " + n + "label={" + forLatex(label) + "},\n";
            if (!t.factor.empty() && (vertical || last)) s += vertical ? "  extra description/.append code={\\node[anchor=south west, inner sep=2pt] at (axis description cs:0,1) {" + t.factor + "};},\n"
                                                                       : "  extra description/.append code={\\node[anchor=north east, inner sep=0pt, yshift=-1.6em] at (axis description cs:1,0) {" + t.factor + "};},\n";
        }
        if (!o.title.empty() && at == 0) s += "  title={" + forLatex(o.title) + "},\n";
        if (p.legend != Options::None) {
            static const char* const places[] = {"north east", "north east", "north west", "south east", "south west", "", "", "outer north east", ""};
            if (p.legend == Options::Above) s += "  legend style={at={(0.5,1.03)}, anchor=south, legend columns=-1},\n";
            else if (p.legend == Options::Below) s += "  legend style={at={(0.5,-0.25)}, anchor=north, legend columns=-1},\n";
            else s += std::string("  legend pos=") + places[p.legend] + ", legend columns=" + std::to_string(p.columns) + ",\n";
            s += std::string("  legend cell align=left") + (o.legendFrame ? ", legend style={draw=black!55, line width=0.4bp}" : ", legend style={draw=none}") + ",\n";
        }
        if (d.bar.used() && o.showBar) {
            s += "  colorbar, colormap={graph}{";
            const size_t n = std::min<size_t>(d.bar.colors.size(), 17);
            for (size_t i = 0; i < n; i++) { const glm::vec3 c = d.bar.colors[i * (d.bar.colors.size() - 1) / std::max<size_t>(n - 1, 1)]; s += "rgb=(" + number(c.r, 3) + "," + number(c.g, 3) + "," + number(c.b, 3) + ") "; }
            const auto meta = [&](double v) { return number(d.bar.log ? std::log10(v) : v); };       // of the logarithm, it has the exponents
            s += "}, point meta min=" + meta(d.bar.low) + ", point meta max=" + meta(d.bar.high) + ", colorbar style={/pgf/number format/1000 sep={}, ylabel={" + forLatex(o.bar.label.empty() ? d.bar.title : o.bar.label) + "}" + (d.bar.log ? ", yticklabel={$10^{\\pgfmathprintnumber{\\tick}}$}" : "") + "},\n";
        }
        s += "]\n";
        if (d.image && at == 0) s += "\\addplot graphics[xmin=" + number(d.imageLow.x, 8) + ", xmax=" + number(d.imageHigh.x, 8) + ", ymin=" + number(d.imageLow.y, 8) + ", ymax=" + number(d.imageHigh.y, 8) + "]{" + name + "-image.png};\n";
        std::vector<std::string> written;
        const bool legends = p.legend != Options::None;
        for (const Series& q : series) if (q.panel == k) {
            const std::string color = colorOf(q.color);
            const glm::dvec2 far = 3.0 * (p.to - p.from);
            // The points in units of the paper choose which ones are needed. TeX cannot work with numbers that are too far
            const auto points = [&](const std::vector<glm::dvec2>& l, bool all) {
                std::vector<glm::dvec2> page;
                for (glm::dvec2 v : l) {
                    if (!p.logX) v.x = std::clamp(v.x, p.from.x - far.x, p.to.x + far.x); else v.x = std::clamp(v.x, p.from.x * 1e-3, p.to.x * 1e3);
                    if (!p.logY) v.y = std::clamp(v.y, p.from.y - far.y, p.to.y + far.y); else v.y = std::clamp(v.y, p.from.y * 1e-3, p.to.y * 1e3);
                    page.push_back(p.toPage(v));
                }
                if (!all) page = simpler(page, 0.04);
                for (glm::dvec2& v : page) v = p.toValue(v);
                return page;
            };
            const auto pairOf = [&](glm::dvec2 v) { return "(" + number(v.x) + "," + number(v.y) + ")"; };
            if (!q.region.empty() && q.fill > 0) {
                s += "\\begin{scope}\\clip (axis cs:" + number(p.from.x, 8) + "," + number(p.from.y, 8) + ") rectangle (axis cs:" + number(p.to.x, 8) + "," + number(p.to.y, 8) + ");\n\\fill[" + color + ", fill opacity=" + number(q.fill, 3) + ", even odd rule]";
                for (const auto& loop : q.region) { const auto v = points(loop, false); for (size_t i = 0; i < v.size(); i++) s += (i ? " -- (axis cs:" : "\n  (axis cs:") + number(v[i].x) + "," + number(v[i].y) + ")"; s += " -- cycle"; }
                s += ";\n\\end{scope}\n";
            }
            if (q.lines.empty()) continue;
            std::string look = "color=" + color + ", line width=" + number(q.width, 3) + "bp";
            if (q.dash > 1) look += std::string(", ") + DASH_CODES[q.dash];
            if (q.opacity < 1) look += ", opacity=" + number(q.opacity, 3);
            const int kind = q.mark ? q.mark : q.plot == 3 || q.plot == 4 ? 1 : 0;
            if (kind) look += std::string(", mark=") + marks[kind] + ", mark size=" + number(q.size, 3) + "bp, mark options={solid}"; else look += ", no marks";
            if (kind && q.each > 1) look += ", mark repeat=" + std::to_string(q.each);
            if (q.plot == 1) look += ", const plot";
            if (q.plot == 2) look += ", ybar, area legend, fill=" + color + ", fill opacity=0.75";
            if (q.plot == 3) look += ", ycomb";
            if (q.plot == 4) look += ", only marks";
            if (q.plot == 5) look += ", area legend, fill=" + color + ", fill opacity=" + number(q.fill > 0 ? q.fill : 0.25, 3);
            if (q.ends) look += ", -stealth";
            if (!q.errors.empty()) look += ", error bars/.cd, y dir=both, y explicit";
            const bool named = legends && !q.name.empty() && std::find(written.begin(), written.end(), q.name) == written.end();
            const auto plot = [&](const std::vector<std::vector<glm::dvec2>>& lines, bool first) {
                s += "\\addplot[" + look + (first && named ? "" : ", forget plot") + "] coordinates {";
                size_t inLine = 0, point = 0;
                for (size_t i = 0; i < lines.size(); i++) {
                    if (i) s += " (nan,nan)";
                    for (const glm::dvec2& v : points(lines[i], q.data || q.plot >= 2)) {
                        s += (inLine++ % 6 ? " " : "\n  ") + pairOf(v);
                        if (!q.errors.empty()) s += " +- (0," + number(point < q.errors.size() ? q.errors[point] : 0) + ")";
                        point++;
                    }
                }
                s += q.plot == 5 ? "\n} \\closedcycle;\n" : "\n};\n";
            };
            if (q.ends || q.plot == 5) for (size_t i = 0; i < q.lines.size(); i++) plot({q.lines[i]}, i == 0); else plot(q.lines, true);     // an arrow, or a region, for each one
            if (named) { s += "\\addlegendentry{" + forLatex(q.name) + "}\n"; written.push_back(q.name); }
        }
        static const char* const anchors[] = {"west", "east", "south", "north", "south west", "south east", "north west", "north east", "center"};
        for (const Note& n : o.notes) if (n.panel == k) {
            const double x = numberOf(n.x, d.constants), y = numberOf(n.y, d.constants), u = numberOf(n.toX, d.constants), v = numberOf(n.toY, d.constants);
            const auto far = [&](double a, double b) { const glm::dvec2 at = p.toPage({a, b}); return !(at.x > p.low.x - size.x && at.x < p.high.x + size.x && at.y > p.low.y - size.y && at.y < p.high.y + size.y); };
            if (!std::isfinite(x) || !std::isfinite(y) || far(x, y)) continue;
            if (std::isfinite(u) && std::isfinite(v) && !far(u, v)) s += "\\draw[-stealth] (axis cs:" + number(x) + "," + number(y) + ") -- (axis cs:" + number(u) + "," + number(v) + ");\n";
            s += std::string("\\node[anchor=") + anchors[std::clamp(n.side, 0, 8)] + "] at (axis cs:" + number(x) + "," + number(y) + ") {" + forLatex(n.text) + "};\n";
        }
        if (!many) s += "\\end{axis}\n";
    }
    if (many) s += "\\end{groupplot}\n";
    return s + "\\end{tikzpicture}\n";
}

} // namespace figure
