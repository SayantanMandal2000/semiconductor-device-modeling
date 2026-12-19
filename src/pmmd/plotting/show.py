"""Show plots on the local screen: interactive matplotlib windows, or the saved image files.

    pmmd profile --L 100nm --show        # windows open after the run; close them to finish
    export PMMD_SHOW=1                       # make --show the default (--no-show turns it off)
    export PMMD_BACKEND=TkAgg                # force one matplotlib backend

``pick_backend()`` chooses an interactive backend (QtAgg, TkAgg, GTK, macOS) when a display
is available. WSL on Windows 11 has a display (WSLg); the backend needs a GUI toolkit in
the Python environment, e.g. ``sudo apt install python3-tk`` (TkAgg) or ``pip install PyQt6``
(QtAgg). When no window can be opened (no display, no toolkit, or the window fails),
``show()`` opens the saved PNG files in the system image viewer instead: Windows Photos
from Windows and WSL, ``open`` on macOS, ``xdg-open`` on Linux.
"""
from __future__ import annotations

import os
import pathlib
import platform
import shutil
import subprocess
import sys

INTERACTIVE = ("QtAgg", "TkAgg", "GTK4Agg", "GTK3Agg", "MacOSX", "WXAgg")


def is_wsl() -> bool:
    return sys.platform.startswith("linux") and "microsoft" in platform.release().lower()


def has_display() -> bool:
    """True when windows can be shown: Windows, macOS, or Linux with X11/Wayland (WSLg included)."""
    if sys.platform in ("win32", "darwin"):
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def wanted(flag: bool | None) -> bool:
    """--show / --no-show if given, else the PMMD_SHOW environment variable."""
    if flag is not None:
        return flag
    return os.environ.get("PMMD_SHOW", "").strip().lower() in ("1", "true", "yes", "on")


def pick_backend() -> tuple[str | None, str]:
    """Switch matplotlib to the first interactive backend that loads; (backend or None, reason)."""
    import matplotlib
    if not has_display():
        matplotlib.use("Agg", force=True)
        return None, "no display (DISPLAY/WAYLAND_DISPLAY not set)"
    pref = os.environ.get("PMMD_BACKEND")
    tried = []
    for b in ([pref] if pref else []) + [b for b in INTERACTIVE if b != pref]:
        try:
            matplotlib.use(b, force=True)
            import matplotlib.pyplot as plt
            plt.switch_backend(b)
            return b, ""
        except Exception:  # noqa: BLE001 - missing toolkit, wrong platform
            tried.append(b)
    matplotlib.use("Agg", force=True)
    hint = "sudo apt install python3-tk" if sys.platform.startswith("linux") else "pip install PyQt6"
    return None, f"no GUI toolkit for matplotlib (tried {', '.join(tried)}; install one: {hint})"


def open_file(path: str | os.PathLike) -> bool:
    """Open a file in the system viewer without waiting; False if no viewer is available."""
    path = pathlib.Path(path).resolve()
    try:
        if sys.platform == "win32":
            os.startfile(path)  # type: ignore[attr-defined]  # noqa: S606
            return True
        if sys.platform == "darwin":
            subprocess.Popen(["open", str(path)])
            return True
        if is_wsl() and shutil.which("explorer.exe") and shutil.which("wslpath"):
            win = subprocess.run(["wslpath", "-w", str(path)], capture_output=True, text=True).stdout.strip()
            subprocess.Popen(["explorer.exe", win], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
        if shutil.which("xdg-open") and has_display():
            subprocess.Popen(["xdg-open", str(path)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
    except OSError:
        pass
    return False


def show(files, backend: str | None, say=print) -> str:
    """Show the open matplotlib figures in windows (blocks until they are closed), or open
    ``files`` in the system viewer. Returns how they were shown: window | viewer | none."""
    files = [pathlib.Path(f) for f in files]
    if backend:
        import matplotlib.pyplot as plt
        n = len(plt.get_fignums())
        if n:
            pl = "s" if n > 1 else ""
            gif = " (animations play in their window)" if any(f.suffix == ".gif" for f in files) else ""
            say(f"showing {n} figure{pl} ({backend}){gif}; close the window{pl} to finish")
            try:
                plt.show()
                return "window"
            except Exception as exc:  # noqa: BLE001 - e.g. Tcl/Qt cannot connect to the display
                say(f"  could not open a window ({exc}); opening the image files instead")
    opened = [f for f in files if open_file(f)]
    if opened:
        say(f"opened {len(opened)} image{'s' if len(opened) > 1 else ''} in the system viewer")
        return "viewer"
    if files:
        say("no window or image viewer available; the plots are in: " + ", ".join(str(f) for f in files))
    return "none"
