"""Re-execute a notebook's code cells with IEEE styling and save its figures (in display order).
Usage: python rerender.py <notebook_name>   -> writes figures/<name>_NN.png"""
import sys, json, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import FIGURES, NOTEBOOKS, notebook
import ieee_style
ieee_style.install(); ieee_style.install_thin(); ieee_style.install_symbols()
import matplotlib.pyplot as plt

name = sys.argv[1]
nb = json.load(open(notebook(name)))
outdir = FIGURES; os.makedirs(outdir, exist_ok=True)
k = 0
def text_boxes(fig, r):
    items = []
    for i, ax in enumerate(fig.axes):
        for t in (ax.title, ax.xaxis.label, ax.yaxis.label):
            if t.get_text() and t.get_visible():
                items.append((i, "t", t.get_window_extent(r)))
        leg = ax.get_legend()
        if leg is not None:
            items.append((i, "l", leg.get_window_extent(r)))
        items.append((i, "a", ax.get_window_extent(r)))
    return items

def n_overlaps(fig):
    r = fig.canvas.get_renderer()
    items = text_boxes(fig, r); n = 0
    for x in range(len(items)):
        for y in range(x + 1, len(items)):
            i, ki, bi = items[x]; j, kj, bj = items[y]
            if i == j and "a" in (ki, kj):
                continue                          # own labels/legend vs own axes: fine
            if ki == "a" and kj == "a":
                continue
            if i == j and "l" in (ki, kj) and "a" in (ki, kj):
                continue                          # legend inside its own axes: fine
            if bi.overlaps(bj):
                ov = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
                oh = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
                if ov > 2 and oh > 2:
                    n += 1
    return n

def show(*a, **kw):
    global k
    fig = plt.gcf()
    for attempt in range(4):
        try:
            fig.canvas.draw()
            if n_overlaps(fig) == 0:
                break
        except Exception:
            break
        w, h = fig.get_size_inches()
        fig.set_size_inches(w*1.15, h*1.08)
        try:
            if not any(getattr(ax, "_colorbar", None) for ax in fig.axes):
                fig.tight_layout()
        except Exception:
            pass
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is not None:
            leg.get_frame().set_linewidth(0.5)
    k += 1
    fig.savefig(f"{outdir}/{name}_{k:02d}.png")
    plt.close(fig)
plt.show = show
ns = {"__name__": "__main__"}
os.chdir(os.path.dirname(notebook(name)))
for i, c in enumerate(nb["cells"]):
    if c["cell_type"] != "code":
        continue
    src = "".join(c["source"])
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src, f"<{name} cell {i}>", "exec"), ns)
    if "plt" in ns:
        ns["plt"].show = show
expected = sum("image/png" in o.get("data", {}) for c in nb["cells"] if c["cell_type"] == "code" for o in c.get("outputs", []))
print(f"{name}: {k} figures (notebook has {expected})")
