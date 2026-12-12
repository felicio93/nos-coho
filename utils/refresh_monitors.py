#!/usr/bin/env python
"""Bring the run monitors (auto_hotstart.py) of a project's run folders up
to the current coho template.

setup_run renders auto_hotstart.py once per run folder and skips folders
that are already set up, so a fix to the monitor reaches only new projects.
This script re-renders the monitor of every run folder that has no
run.done yet: the code comes from the current template, and the settings
(the lines that hold the {{...}} placeholders in the template: RUNDIR,
NEXT_RUNDIR, job names, chaining flags, ...) are taken unchanged from the
folder's present auto_hotstart.py. The previous file is kept as
auto_hotstart.py.prev.

A monitor that is running keeps the code it started with (Python reads the
whole script at start); the refreshed code is used by the next month,
which the running monitor launches from that month's folder.

Usage:
    python utils/refresh_monitors.py <project dir, e.g. .../COHO/M12> [--dry-run]
"""

import argparse
import re
import sys
from pathlib import Path

TEMPLATE = (Path(__file__).resolve().parent.parent / "coho" / "models"
            / "schism" / "templates" / "auto_hotstart.py")


def render_from(template: str, old: str):
    """(new text, error). Each template line with a placeholder is replaced
    by the line of `old` that assigns the same name."""
    out = []
    for line in template.splitlines(keepends=True):
        if "{{" not in line:
            out.append(line)
            continue
        name = line.split("=", 1)[0].strip()
        m = re.search(rf"^{re.escape(name)}\s*=.*$\n?", old, re.MULTILINE)
        if not m:
            return None, f"no '{name} = ...' line in the present file"
        out.append(m.group(0) if m.group(0).endswith("\n") else
                   m.group(0) + "\n")
    text = "".join(out)
    if "{{" in text:
        return None, "placeholders left after rendering"
    return text, ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("project", help="project dir (M<ID>)")
    ap.add_argument("--dry-run", action="store_true",
                    help="only report what would change")
    a = ap.parse_args()

    template = TEMPLATE.read_text()
    proj = Path(a.project).resolve()
    rdirs = sorted(p.parent for p in proj.glob("R*/R*_*/auto_hotstart.py"))
    if not rdirs:
        print(f"No run folders with auto_hotstart.py under {proj}")
        sys.exit(1)

    errors = 0
    for rdir in rdirs:
        f = rdir / "auto_hotstart.py"
        if (rdir / "run.done").exists():
            print(f"  {rdir.name}: run.done, left as is")
            continue
        old = f.read_text()
        new, err = render_from(template, old)
        if err:
            print(f"  {rdir.name}: ERROR {err}; left as is")
            errors += 1
            continue
        if new == old:
            print(f"  {rdir.name}: up to date")
            continue
        if a.dry_run:
            print(f"  {rdir.name}: would be refreshed")
            continue
        f.with_name("auto_hotstart.py.prev").write_text(old)
        f.write_text(new)
        f.chmod(f.stat().st_mode | 0o100)
        print(f"  {rdir.name}: refreshed (previous: auto_hotstart.py.prev)")
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
