import json, os
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import BOOK as B
man = json.load(open(os.path.join(B, "manifest.json")))
PART_INTRO = {
 0: "Equilibrium statistics, densities of states, carrier concentrations, transport and generation–recombination: the physics every later model is built on.",
 1: "Electrostatics and transport of p–n homojunctions and metal–semiconductor contacts.",
 2: "From the exact one-dimensional MOS electrostatics to the four-terminal MOSFET: charge-sheet and gradual-channel models, subthreshold conduction and intrinsic capacitances.",
 3: "What happens when the channel shrinks: scaling rules, two-dimensional electrostatics, threshold roll-off, parasitics, velocity saturation and multi-gate (FinFET) control.",
 4: "Every derivation-type question of the 2020–2022 mid- and end-semester papers, derived from first principles and checked against the official solutions.",
}
lines = [r"\input{preamble}", r"\begin{document}", r"\frontmatter", r"\input{front}",
         r"\tableofcontents", r"\listoffigures", r"\mainmatter"]
cur = None
for p_i, pname, tex in man:
    if p_i != cur:
        cur = p_i
        lines.append(r"\part{%s}" % pname)
        lines.append(r"\begin{center}\begin{minipage}{0.8\textwidth}\itshape\large %s\end{minipage}\end{center}" % PART_INTRO[p_i])
        chs = [t for (pi, pn, t) in man if pi == p_i]
        items = []
        for t in chs:
            src = open(os.path.join(B, t)).read()
            import re as _re
            lab = _re.search(r"\\label\{(c\d\d-[^}]*)\}", src).group(1)
            sm = _re.search(r"\\chaptermark\{(.*?)\}\n", src)
            items.append(r"\item[\ref{%s}] %s \dotfill\ \pageref{%s}" % (lab, sm.group(1) if sm else "", lab))
        lines.append(r"\vspace{6mm}\begin{center}\begin{minipage}{0.7\textwidth}\begin{description}[leftmargin=2.2em,labelwidth=1.8em,itemsep=2pt]" + "\n".join(items) + r"\end{description}\end{minipage}\end{center}\vfill\clearpage")
    lines.append(r"\input{%s}" % os.path.relpath(tex, B).replace(".tex", ""))
if os.path.exists(os.path.join(B, "appendix.tex")):
    lines += [r"\appendix", r"\part{Mathematical Methods and Reference}",
              r"\begin{center}\begin{minipage}{0.8\textwidth}\itshape\large The mathematics used throughout the book but never shown in the lecture notes, the numerical methods behind every figure, a consolidated list of corrections, and a guide to reproducing every result.\end{minipage}\end{center}",
              r"\vspace{6mm}\begin{center}\begin{minipage}{0.7\textwidth}\begin{description}[leftmargin=2.2em,labelwidth=1.8em,itemsep=2pt]"
              + "\n".join(r"\item[\ref{%s}] %s \dotfill\ \pageref{%s}" % (l, t, l) for l, t in [
                ("app:notation", "Notation, Constants and Conventions"), ("app:calculus", "Series, Special Functions and Calculus Tools"),
                ("app:ode", "Differential Equations of Device Physics"), ("app:2d", "Two-Dimensional Electrostatics"),
                ("app:stat", "Statistical Mechanics and Quantum Tools"), ("app:electro", "Electrostatic and Capacitance Tools"),
                ("app:numerics", "Numerical Methods"), ("app:errata", "Consolidated Corrections"), ("app:repro", "Reproducing the Results")])
              + r"\end{description}\end{minipage}\end{center}\vfill\clearpage", r"\input{appendix}"]
if os.path.exists(os.path.join(B, "back.tex")):
    lines += [r"\backmatter", r"\input{back}"]
lines.append(r"\end{document}")
open(os.path.join(B, "main.tex"), "w").write("\n".join(lines) + "\n")
print("main.tex written")
