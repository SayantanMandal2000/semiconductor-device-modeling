"""Convert the PMMD notebooks into book chapters (markdown), extracting figures and numerical output."""
import json, base64, re, os, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import BOOK, notebook

PARTS = [
    ("Semiconductor Fundamentals", [
        ("statistical_distributions", "Occupation Statistics"),
        ("density_of_states", "Density of States"),
        ("free_carrier_statistics", "Free-Carrier Statistics"),
        ("extrinsic_semiconductors", "Extrinsic Semiconductors"),
        ("carrier_transport", "Carrier Transport"),
        ("generation_recombination", "Generation and Recombination"),
    ]),
    ("Junctions", [
        ("homojunction_electrostatics", "Homojunction Electrostatics"),
        ("pn_junction_transport", "p–n Junction Transport"),
        ("metal_semiconductor", "Metal–Semiconductor Junctions"),
    ]),
    ("The MOS System and the MOSFET", [
        ("mos_capacitor", "The Two-Terminal MOS Structure"),
        ("mos_electrostatics", "Exact MOS Electrostatics"),
        ("mos_capacitances", "MOS Capacitances and C–V"),
        ("mos3t_electrostatics", "Three-Terminal MOS"),
        ("mosfet_iv", "MOSFET I–V: Charge-Sheet and GCA"),
        ("mosfet_iv_approaches", "MOSFET I–V: Alternative Approaches"),
        ("mosfet_subthreshold", "Subthreshold Conduction"),
        ("mosfet_capacitances", "MOSFET Intrinsic Capacitances"),
    ]),
    ("Scaling and Nanoscale MOSFETs", [
        ("scaling_theory", "Scaling Theory"),
        ("short_channel_effects", "Short-Channel Effects"),
        ("vt_rolloff_parasitics", "V_t Roll-off and Parasitics"),
        ("velocity_saturation", "Velocity Saturation"),
        ("finfet_electrostatics", "FinFET Electrostatics"),
    ]),
    ("Solved Examinations", [
        ("pmmd_midsem_2020_2021_derivations", "Mid-Semester 2020 and 2021"),
        ("pmmd_2020_endsem_derivations", "End-Semester 2020"),
        ("pmmd_2021_endsem_derivations", "End-Semester 2021"),
        ("pmmd_2022_exam_derivations", "End- and Mid-Semester 2022"),
    ]),
]

FIX = [  # characters/sequences that trip pandoc or LaTeX
    (" ", " "),
]

SYM = {"≈": r"\approx", "≤": r"\le", "≥": r"\ge", "≪": r"\ll", "≫": r"\gg", "→": r"\rightarrow",
       "←": r"\leftarrow", "↔": r"\leftrightarrow", "×": r"\times", "±": r"\pm", "∝": r"\propto",
       "∞": r"\infty", "√": r"\surd", "∂": r"\partial", "∫": r"\int", "Δ": r"\Delta", "⁻": "^-",
       "κ": r"\kappa", "λ": r"\lambda", "μ": r"\mu", "µ": r"\mu", "α": r"\alpha", "β": r"\beta", "γ": r"\gamma",
       "θ": r"\theta", "φ": r"\phi", "ψ": r"\psi", "σ": r"\sigma", "τ": r"\tau", "ε": r"\varepsilon",
       "ρ": r"\rho", "π": r"\pi", "Ω": r"\Omega", "η": r"\eta", "ξ": r"\xi", "ν": r"\nu", "ω": r"\omega", "δ": r"\delta",
       "Γ": r"\Gamma", "Φ": r"\Phi", "Λ": r"\Lambda", "°": r"^\circ", "·": r"\cdot", "∼": r"\sim", "≡": r"\equiv", "≠": r"\neq",
       "²": "^2", "³": "^3", "¹": "^1", "⁰": "^0", "⁴": "^4", "⁵": "^5", "⁶": "^6", "⁷": "^7", "⁸": "^8", "⁹": "^9",
       "₀": "_0", "₁": "_1", "₂": "_2", "₃": "_3", "ℏ": r"\hbar", "∇": r"\nabla", "⊥": r"\perp", "∥": r"\parallel",
       "⟨": r"\langle", "⟩": r"\rangle", "½": r"\tfrac12", "⅔": r"\tfrac23", "⅗": r"\tfrac35", "¼": r"\tfrac14", "¾": r"\tfrac34"}

SUP = dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")); SUB = dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
def fix_text_symbols(txt):
    # replace unicode math symbols in prose (outside math/code) by \( \) inline math
    parts = re.split(r"(\$\$.*?\$\$|\$[^$\n]+?\$|```.*?```|`[^`]*`)", txt, flags=re.S)
    for i in range(0, len(parts), 2):
        seg = parts[i]
        seg = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+", lambda m: "\\(^{" + "".join(SUP[c] for c in m.group(0)) + "}\\)", seg)
        seg = re.sub("[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "\\(_{" + "".join(SUB[c] for c in m.group(0)) + "}\\)", seg)
        keys = [k for k in SYM if k not in SUP and k not in SUB]
        seg = re.sub("|".join(map(re.escape, keys)), lambda m: "\\(" + SYM[m.group(0)] + "\\)", seg)
        seg = seg.replace("\\)\\(", "")
        parts[i] = seg
    return "".join(parts)

NBMAP = {}
def fix_lists_and_refs(txt):
    lines = txt.split("\n"); out = []
    for i, ln in enumerate(lines):
        is_item = re.match(r"^\s*([-*+]|\d+\.)\s+", ln) is not None
        if is_item and out and out[-1].strip() and not re.match(r"^\s*([-*+]|\d+\.)\s+", out[-1]) \
           and not out[-1].lstrip().startswith("|") and not re.match(r"^\s{2,}\S", out[-1]):
            out.append("")
        out.append(ln)
    txt = "\n".join(out)
    def nbref(m):
        name = m.group(1)
        if name in NBMAP:
            k, short = NBMAP[name]
            return f"Chapter {k} ({short})"
        return m.group(0)
    txt = re.sub(r"\*?([a-z0-9_]+)\.ipynb\*?", nbref, txt)
    return txt

def clean_md(src, first, short):
    lines = src.split("\n")
    out = []
    for ln in lines:
        if ln.startswith("# "):
            if first:
                title = ln[2:].strip()
                out.append(f"# {title}")
                first = False
                continue
            ln = "## " + ln[2:]
        m = re.match(r"^(#{2,4})\s+(\d+(\.\d+)*\.?)\s+(.*)", ln)
        if m:
            ln = f"{m.group(1)} {m.group(4)}"
        out.append(ln)
    txt = "\n".join(out)
    # drop the notebook's own "Contents" list (the book has a real ToC)
    txt = re.split(r"\n\*\*Contents\*\*", txt)[0] if "**Contents**" in txt else txt
    for a, b in FIX:
        txt = txt.replace(a, b)
    txt = fix_text_symbols(txt)
    txt = fix_lists_and_refs(txt)
    return txt, first

def split_wide_displays(t):
    """Break long display equations joined by \\qquad into stacked gather* lines."""
    def split_top(body):
        out, depth, buf, i = [], 0, "", 0
        while i < len(body):
            c = body[i]
            if c == "{": depth += 1
            elif c == "}": depth -= 1
            if depth == 0 and body.startswith("\\qquad", i):
                piece = buf.rstrip()
                out.append(piece); buf = ""; i += len("\\qquad"); continue
            buf += c; i += 1
        out.append(buf)
        return [x.strip() for x in out if x.strip()]
    def repl(m):
        body = m.group(1)
        if "\\qquad" not in body or len(body) < 110 or "\\tag" in body or "\\begin" in body:
            return m.group(0)
        pieces = split_top(body)
        if len(pieces) < 2:
            return m.group(0)
        return "\\begin{gather*}\n" + "\\\\\n".join(pieces) + "\n\\end{gather*}"
    return re.sub(r"\\\[(.*?)\\\]", repl, t, flags=re.S)

def convert(nbname, short, chap_idx):
    nb = json.load(open(notebook(nbname, executed=True)))
    nfig = sum("image/png" in o.get("data", {}) for c in nb["cells"] if c["cell_type"] == "code" for o in c.get("outputs", []))
    # Some notebooks continued figure numbers from earlier stand-alone plot scripts.
    # Estimate that offset from references made right after a figure is shown.
    from collections import Counter
    cand, k_seen, prev_had_fig = Counter(), 0, False
    for c in nb["cells"]:
        if c["cell_type"] == "code":
            nf = sum("image/png" in o.get("data", {}) for o in c.get("outputs", []))
            k_seen += nf; prev_had_fig = nf > 0
        else:
            if prev_had_fig:
                for mm in re.finditer(r"\b(?:Figure|Fig\.|Fig)\s?(\d+)(?!\.\d)(?!\d)", "".join(c["source"])):
                    cand[int(mm.group(1)) - k_seen] += 1
            prev_had_fig = False
    offset = cand.most_common(1)[0][0] if cand else 0
    if offset < 0: offset = 0
    def figref(m):
        word, n, rest = m.group(1), int(m.group(2)), m.group(3) or ""
        n2 = n - offset
        if 1 <= n2 <= nfig:
            return f"Figure {chap_idx}.{n2}{rest}"
        return "the figure above" if word.startswith("Fig") and offset else m.group(0)
    md_parts, first, last_heading, fig_k = [], True, short, 0
    for cell in nb["cells"]:
        src = "".join(cell["source"])
        if cell["cell_type"] == "markdown":
            txt, first = clean_md(src, first, short)
            txt = re.sub(r"\b(Figure|Fig\.|Fig)\s?(\d+)(?!\.\d)(?!\d)([a-z]?)", figref, txt)
            for ln in txt.split("\n"):
                m = re.match(r"^(#{2,4})\s+(.*)", ln)
                if m:
                    last_heading = m.group(2).strip()
            md_parts.append(txt)
            continue
        # code cell: keep printed output and figures, not the code itself
        for o in cell.get("outputs", []):
            if o.get("output_type") == "stream":
                text = "".join(o["text"]).rstrip()
                lines = text.split("\n")
                if len(lines) > 40:
                    lines = lines[:40] + ["... (output truncated)"]
                md_parts.append("**Computed output.**\n\n```\n" + "\n".join(lines) + "\n```")
            data = o.get("data", {})
            if "image/png" in data:
                fig_k += 1
                fn = f"figs/{nbname}_{fig_k:02d}.png"
                with open(os.path.join(BOOK, fn), "wb") as f:
                    f.write(base64.b64decode(data["image/png"]))
                cap = re.sub(r"[\[\]]", "", last_heading)
                cap = re.sub(r"^\d+(\.\d+)*\.?\s*", "", cap)
                md_parts.append(f"![{short}: {cap}.]({fn}){{width=100%}}")
    md = "\n\n".join(md_parts) + "\n"
    path = os.path.join(BOOK, "chapters", f"{chap_idx:02d}_{nbname}.md")
    open(path, "w").write(md)
    return path, fig_k

if __name__ == "__main__":
    idx, total = 0, 0
    manifest = []
    k = 0
    for pname, chs in PARTS:
        for nbname, short in chs:
            k += 1; NBMAP[nbname] = (k, short.replace("V_t", "$V_t$"))
    for p_i, (pname, chs) in enumerate(PARTS):
        for nbname, short in chs:
            idx += 1
            path, nf = convert(nbname, short, idx)
            total += nf
            tex = path.replace(".md", ".tex")
            r = subprocess.run(["pandoc", path, "-f", "markdown+tex_math_dollars+tex_math_single_backslash+pipe_tables-raw_html",
                                "-t", "latex", "--top-level-division=chapter", "--columns=60", f"--id-prefix=c{idx:02d}-",
                                "-o", tex], capture_output=True, text=True, cwd=BOOK)
            if r.returncode or r.stderr.strip():
                print("PANDOC", nbname, r.stderr[:500])
            t = open(os.path.join(BOOK, tex)).read()
            t = t.replace("\\begin{verbatim}", "\\begin{OutBlock}").replace("\\end{verbatim}", "\\end{OutBlock}")
            t = split_wide_displays(t)
            pre = f"c{idx:02d}-"
            for a in ["\\label{", "\\hypertarget{", "\\hyperlink{", "\\ref{", "\\pageref{"]:
                t = t.replace(a, a + pre)
            t = t.replace("\\hyperref[", "\\hyperref[" + pre)
            # short running head
            m = re.search(r"\\chapter\{.*?\\label\{[^}]*\}\}", t, flags=re.S)
            if m:
                t = t[:m.end()] + "\n\\chaptermark{" + short.replace("V_t", "$V_t$") + "}\n" + t[m.end():]
            open(os.path.join(BOOK, tex), "w").write(t)
            manifest.append((p_i, pname, tex))
    json.dump(manifest, open(os.path.join(BOOK, "manifest.json"), "w"))
    print(f"{idx} chapters, {total} figures")

# ---- replace notebook PNGs by the IEEE-style re-renders (same names, same order) ----
import shutil, glob
from PIL import Image
n_rep = 0
for f in glob.glob(os.path.join(BOOK, "figs_ieee", "*.png")):
    dst = os.path.join(BOOK, "figs", os.path.basename(f))
    if os.path.exists(dst):
        im = Image.open(f)
        if im.mode != "RGB":
            bg = Image.new("RGB", im.size, "white"); bg.paste(im, mask=im.split()[-1] if im.mode == "RGBA" else None); im = bg
        im.save(dst, optimize=True); n_rep += 1
for f in glob.glob(os.path.join(BOOK, "figs", "app_*.png")):
    im = Image.open(f)
    if im.mode != "RGB":
        bg = Image.new("RGB", im.size, "white"); bg.paste(im, mask=im.split()[-1]); bg.save(f, optimize=True)
print(f"{n_rep} figures replaced by IEEE re-renders")
