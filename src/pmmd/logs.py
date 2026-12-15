"""Run logging for pmmd, in the style of production simulation tools.

Every run gets a short run ID and writes, in a dedicated folder that is not tracked by git:

    logs/
    ├── pmmd-sim/<command>_<YYYYmmdd_HHMMSS>_<run id>.log     human-readable run log
    ├── pmmd-sim/<command>_<YYYYmmdd_HHMMSS>_<run id>.jsonl   the same events, one JSON object per line
    ├── pmmd-sim/history.log                                  one line per run (rotated at 5 MB)
    ├── pmmd-sim/history.jsonl                                one JSON record per run
    └── python/<name>_<YYYYmmdd_HHMMSS>_<run id>.log/.jsonl   runs from Python (pmmd.logs.enable)

A run log has three parts:
  header   run ID, start time (ISO 8601 with UTC offset), command, working directory,
           user and host, platform, Python and package versions, git branch / commit /
           uncommitted changes
  events   ``<time> <LEVEL> run=<id> <component> <event> key=value ...``; INFO for each bias
           point, WARNING when a point needs bias-step splits or does not converge, DEBUG
           for each Gummel iteration (``--log-level DEBUG``)
  summary  status, exit code, wall time, bias points (converged / failed), Gummel
           iterations (total, mean, max), splits, solver time, peak memory, artifacts

Only the newest ``KEEP_RUNS`` (200) run logs per folder are kept. The folder is ``./logs``
unless ``log_dir``/``--log-dir`` or ``PMMD_LOG_DIR`` say otherwise.

From Python or a notebook:

    import pmmd.logs
    run = pmmd.logs.enable("my_study")       # logs/python/my_study_<time>_<id>.log
    ...                                      # DD2D runs are now logged
    pmmd.logs.finish()                       # writes the summary and closes the files
"""
from __future__ import annotations

import datetime
import getpass
import json
import logging
import os
import pathlib
import platform
import socket
import subprocess
import sys
import time
import uuid

KEEP_RUNS = 200
HISTORY_MAX_BYTES = 5 * 1024 * 1024
RULE, THIN = "=" * 100, "-" * 100

_state: dict = {}


# ------------------------------------------------------------------ helpers
def now() -> datetime.datetime:
    return datetime.datetime.now().astimezone()


def iso(t: datetime.datetime | float | None = None) -> str:
    """ISO 8601 with milliseconds and UTC offset, e.g. 2026-12-10T22:08:09.869+05:30."""
    if t is None:
        t = now()
    elif isinstance(t, (int, float)):
        t = datetime.datetime.fromtimestamp(t).astimezone()
    return t.isoformat(timespec="milliseconds")


def log_dir(base: str | os.PathLike | None = None) -> pathlib.Path:
    """Root folder for logs: ``base``, else $PMMD_LOG_DIR, else ./logs."""
    return pathlib.Path(base or os.environ.get("PMMD_LOG_DIR") or "logs")


def _fmt(v) -> str:
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:.6g}"
    s = str(v)
    return f'"{s}"' if (" " in s or s == "") else s


def event(logger: logging.Logger, level: int, name: str, json_only: bool = False, **fields) -> None:
    """Log a structured event: human form ``name k=v ...``; JSON form {"event": name, **fields}.

    ``json_only`` events (run_start, run_end) go to the .jsonl file only; the human log shows
    the same information as the header and summary blocks.
    """
    if logger.isEnabledFor(level):
        fields = {k: (bool(v) if type(v).__name__ in ("bool_", "bool") else v) for k, v in fields.items()}
        msg = name + ("  " + " ".join(f"{k}={_fmt(v)}" for k, v in fields.items()) if fields else "")
        logger.log(level, msg, extra={"event": name, "fields": fields, "json_only": json_only})


def git_info(path: str | os.PathLike = ".") -> dict:
    """Branch, commit and whether there are uncommitted changes (empty dict outside a repository)."""
    def run(*a):
        return subprocess.run(["git", *a], cwd=path, capture_output=True, text=True, timeout=5).stdout.strip()
    try:
        commit = run("rev-parse", "--short", "HEAD")
        if not commit:
            return {}
        return dict(branch=run("rev-parse", "--abbrev-ref", "HEAD"), commit=commit,
                    dirty=bool(run("status", "--porcelain", "--untracked-files=no")))
    except (OSError, subprocess.SubprocessError):
        return {}


def environment() -> dict:
    vers = {}
    for mod in ("pmmd", "numpy", "scipy", "matplotlib"):
        try:
            vers[mod] = __import__(mod).__version__
        except Exception:  # noqa: BLE001
            vers[mod] = "?"
    try:
        user = getpass.getuser()
    except Exception:  # noqa: BLE001
        user = "?"
    return dict(user=user, host=socket.gethostname(), platform=platform.platform(),
                python=platform.python_version(), packages=vers, cwd=os.getcwd(), pid=os.getpid(),
                git=git_info())


def peak_memory_mb() -> float | None:
    try:
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return r / 1024 / 1024 if sys.platform == "darwin" else r / 1024
    except Exception:  # noqa: BLE001
        return None


# ------------------------------------------------------------------ formatters and handlers
class _RunFilter(logging.Filter):
    def filter(self, record):
        record.run_id = _state.get("run_id", "-")
        record.component = record.name.rsplit(".", 1)[-1]
        return True


class HumanFormatter(logging.Formatter):
    def format(self, record):
        if getattr(record, "raw", False):
            return record.getMessage()
        line = f"{iso(record.created)} {record.levelname:<7} run={record.run_id} {record.component:<8} " \
               f"{record.getMessage()}"
        if record.exc_info:
            line += "\n" + self.formatException(record.exc_info)
        return line


class JsonFormatter(logging.Formatter):
    def format(self, record):
        d = dict(ts=iso(record.created), level=record.levelname, run_id=record.run_id, logger=record.name,
                 event=getattr(record, "event", "message"))
        d.update(getattr(record, "fields", None) or {})
        if not hasattr(record, "event"):
            d["message"] = record.getMessage()
        if record.exc_info:
            d["exception"] = self.formatException(record.exc_info)
        return json.dumps(d, default=str)


class _NoRaw(logging.Filter):
    def filter(self, record):
        return not getattr(record, "raw", False)


class _NoJsonOnly(logging.Filter):
    def filter(self, record):
        return not getattr(record, "json_only", False)


class _Stats(logging.Handler):
    """Collects solver statistics from bias_point events for the run summary."""

    def __init__(self):
        super().__init__(logging.DEBUG)
        self.points = self.failed = self.splits = self.iters = self.iter_max = 0
        self.solve_time = 0.0
        self.cont_err = 0.0
        self.warnings = self.errors = 0

    def emit(self, record):
        if record.levelno >= logging.ERROR:
            self.errors += 1
        elif record.levelno >= logging.WARNING:
            self.warnings += 1
        if getattr(record, "event", "") == "bias_point":
            f = record.fields
            self.points += 1
            self.failed += 0 if f.get("converged") else 1
            self.splits += f.get("splits", 0)
            self.iters += f.get("gummel", 0)
            self.iter_max = max(self.iter_max, f.get("gummel", 0))
            self.solve_time += f.get("time_s", 0.0)
            self.cont_err = max(self.cont_err, f.get("cont_err", 0.0))


# ------------------------------------------------------------------ run lifecycle
def _prune(folder: pathlib.Path, keep: int) -> None:
    # runs in parallel share the folder: a file listed here may be gone before its stat
    def mtime(p: pathlib.Path) -> float | None:
        try:
            return p.stat().st_mtime
        except OSError:
            return None
    stamped = [(m, p) for p in folder.glob("*_*.log") if (m := mtime(p)) is not None]
    logs = [p for _, p in sorted(stamped)]
    for old in logs[: max(0, len(logs) - keep)]:
        for p in (old, old.with_suffix(".jsonl")):
            try:
                p.unlink()
            except OSError:
                pass


def enable(name: str = "run", level: str | int = "INFO", base: str | os.PathLike | None = None,
           subdir: str = "python", command: str | None = None, details: dict | None = None,
           keep: int = KEEP_RUNS) -> pathlib.Path:
    """Start a logged run: open <name>_<time>_<id>.log and .jsonl, write the header, return the .log path."""
    finish(quiet=True)
    folder = log_dir(base) / subdir
    folder.mkdir(parents=True, exist_ok=True)
    run_id = uuid.uuid4().hex[:8]
    start = now()
    stem = f"{name}_{start:%Y%m%d_%H%M%S}_{run_id}"
    path = folder / f"{stem}.log"
    lvl = level if isinstance(level, int) else getattr(logging, str(level).upper())

    root = logging.getLogger("pmmd")
    root.setLevel(lvl)
    filt = _RunFilter()
    human = logging.FileHandler(path, encoding="utf-8")
    human.setFormatter(HumanFormatter()); human.addFilter(filt); human.addFilter(_NoJsonOnly())
    js = logging.FileHandler(path.with_suffix(".jsonl"), encoding="utf-8")
    js.setFormatter(JsonFormatter()); js.addFilter(filt); js.addFilter(_NoRaw())
    stats = _Stats(); stats.addFilter(filt)
    for h in (human, js, stats):
        root.addHandler(h)
    env = environment()
    _state.update(run_id=run_id, start=start, t0=time.perf_counter(), path=path, folder=folder,
                  handlers=[human, js, stats], extra_handlers=[], stats=stats, name=name, subdir=subdir,
                  base=base, command=command or name, env=env, details=details or {}, artifacts=[], output=None)

    g = env["git"]
    git = (f"{g['branch']} @ {g['commit']} ({'uncommitted changes' if g['dirty'] else 'clean'})"
           if g else "not a git checkout")
    pk = env["packages"]
    head = [RULE, f"{subdir} run {run_id}", RULE,
            f"start       {iso(start)}",
            f"command     {command or name}",
            f"cwd         {env['cwd']}",
            f"user@host   {env['user']}@{env['host']}  (pid {env['pid']})",
            f"platform    {env['platform']} | Python {env['python']}",
            f"packages    pmmd {pk['pmmd']} | numpy {pk['numpy']} | scipy {pk['scipy']} "
            f"| matplotlib {pk['matplotlib']}",
            f"git         {git}"]
    head += [f"{k:<11} {v}" for k, v in (details or {}).items()]
    head.append(THIN)
    log = logging.getLogger("pmmd.run")
    for line in head:
        log.info(line, extra={"raw": True})
    event(log, logging.INFO, "run_start", json_only=True, command=command or name, log=str(path), start=iso(start), **{
        "user": env["user"], "host": env["host"], "platform": env["platform"], "python": env["python"],
        "packages": pk, "git": g, "details": details or {}})
    _prune(folder, keep)
    return path


def add_file(path: str | os.PathLike) -> logging.Handler:
    """Also write the human-readable log to ``path`` (e.g. a run.log next to the results)."""
    h = logging.FileHandler(path, encoding="utf-8")
    h.setFormatter(HumanFormatter()); h.addFilter(_RunFilter()); h.addFilter(_NoJsonOnly())
    logging.getLogger("pmmd").addHandler(h)
    _state.setdefault("extra_handlers", []).append(h)
    # repeat the header in the extra file
    try:
        with open(_state["path"], encoding="utf-8") as f:
            header = [ln for ln in f.read().splitlines() if not ln[:4].isdigit()]
        with open(path, "a", encoding="utf-8") as f:
            f.write("\n".join(header) + "\n")
    except (KeyError, OSError):
        pass
    return h


def set_output(folder: str | os.PathLike) -> None:
    _state["output"] = str(folder)


def add_artifact(*paths: str | os.PathLike) -> None:
    _state.setdefault("artifacts", []).extend(str(p) for p in paths)


def finish(status: str = "ok", exit_code: int = 0, quiet: bool = False) -> dict | None:
    """Write the summary, history entry and (if an output folder was set) run.json; close the files."""
    if not _state.get("handlers"):
        return None
    st, wall = _state["stats"], time.perf_counter() - _state["t0"]
    mem = peak_memory_mb()
    out = _state.get("output")
    arts = sorted({pathlib.Path(a).name for a in _state.get("artifacts", [])})
    if out and pathlib.Path(out).is_dir():
        arts = sorted({*arts, *(p.name for p in pathlib.Path(out).iterdir() if p.is_file())} | {"run.json"})
    mean = st.iters / st.points if st.points else 0.0
    summary = dict(status=status, exit_code=exit_code, wall_s=round(wall, 3), bias_points=st.points,
                   converged=st.points - st.failed, failed=st.failed, splits=st.splits, gummel_total=st.iters,
                   gummel_mean=round(mean, 2), gummel_max=st.iter_max, solve_time_s=round(st.solve_time, 3),
                   cont_err_max=float(f"{st.cont_err:.3g}"), warnings=st.warnings, errors=st.errors,
                   peak_rss_mb=round(mem, 1) if mem else None,
                   output=out, artifacts=arts)
    if not quiet:
        log = logging.getLogger("pmmd.run")
        event(log, logging.INFO if status == "ok" else logging.ERROR, "run_end", json_only=True, **summary)
        lines = [THIN,
                 f"SUMMARY     status={status}  exit_code={exit_code}  wall={wall:.1f}s",
                 f"solver      bias_points={st.points}  converged={st.points - st.failed}  failed={st.failed}  "
                 f"splits={st.splits}  gummel_total={st.iters}  gummel_mean={mean:.1f}  gummel_max={st.iter_max}  "
                 f"solve_time={st.solve_time:.1f}s  cont_err_max={st.cont_err:.2g}",
                 f"messages    warnings={summary['warnings']}  errors={summary['errors']}",
                 f"memory      peak_rss={mem:.0f} MB" if mem else "memory      n/a",
                 f"output      {out or '-'}",
                 f"artifacts   {' '.join(arts) if arts else '-'}",
                 RULE]
        for line in lines:
            log.info(line, extra={"raw": True})
        record = dict(ts=iso(), run_id=_state["run_id"], command=_state["command"], log=str(_state["path"]),
                      start=iso(_state["start"]), git=_state["env"]["git"], **summary)
        _history(record)
        if out and pathlib.Path(out).is_dir():
            manifest = dict(run_id=_state["run_id"], command=_state["command"], start=iso(_state["start"]),
                            end=iso(), environment=_state["env"], details=_state["details"],
                            summary=summary, log=str(_state["path"]),
                            log_jsonl=str(_state["path"].with_suffix(".jsonl")))
            (pathlib.Path(out) / "run.json").write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
    root = logging.getLogger("pmmd")
    for h in _state.get("handlers", []) + _state.get("extra_handlers", []):
        root.removeHandler(h)
        h.close()
    res = dict(summary, run_id=_state.get("run_id"), log=str(_state.get("path")))
    _state.clear()
    return res


def disable() -> None:
    """Close the run files without writing a summary."""
    finish(quiet=True)


def _history(record: dict) -> None:
    folder = _state["folder"]
    text = folder / "history.log"
    if text.exists() and text.stat().st_size > HISTORY_MAX_BYTES:
        text.replace(text.with_suffix(".log.1"))
    if not text.exists():
        text.write_text(f"{'time':<29} {'run':<8} {'status':<8} {'exit':>4} {'wall_s':>8} {'points':>6} "
                        f"{'failed':>6}  command  ->  output  [log]\n", encoding="utf-8")
    st = record["status"]
    with open(text, "a", encoding="utf-8") as f:
        f.write(f"{record['ts']:<29} {record['run_id']:<8} {(st if len(st) <= 8 else 'error'):<8} "
                f"{record['exit_code']:>4} {record['wall_s']:>8.1f} {record['bias_points']:>6} {record['failed']:>6}  "
                f"{record['command']}  ->  {record['output'] or '-'}  [{pathlib.Path(record['log']).name}]"
                + (f"  ({st})" if len(st) > 8 else "") + "\n")
    with open(folder / "history.jsonl", "a", encoding="utf-8") as f:
        f.write(json.dumps(record, default=str) + "\n")


def history(line: str, base: str | os.PathLike | None = None, subdir: str = "pmmd-sim") -> pathlib.Path:
    """Append a free-text line to logs/<subdir>/history.log (kept for compatibility)."""
    folder = log_dir(base) / subdir
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "history.log"
    with open(path, "a", encoding="utf-8") as f:
        f.write(f"{iso()}  {line}\n")
    return path
