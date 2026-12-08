#!/usr/bin/env python3
"""Interactive `tview`: samx against samtools 1.25 (curses build), screen by screen, on helium.

    scripts/hx 'tests/interactive/tview/run.sh'

Each scenario starts both tools in their own tmux pane of the same size, each inside the
curses-enabled reference image (`Dockerfile` here, TERM=xterm), on tests/data/small/tview. After
every key the driver waits for the screen to settle and compares `tmux capture-pane -e` (every
cell's character, colour and attributes, as tmux holds them) and the cursor position. Differences
are printed as screen dumps; the exit code is the number of differing steps (0 = identical).

Only this script's own tmux server (socket under $TMPDIR) and containers (samx-tvpty-<pid>-*) are
touched.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "tests" / "data" / "small" / "tview"
IMAGE = os.environ.get("TVIEW_CURSES_IMAGE", "samx-tview-curses:1.25")
SAMX = Path(os.environ.get("SAMX_BIN", Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")) / "release" / "samx"))
SOCK = Path(os.environ.get("TMPDIR", "/tmp")) / f"samx-tvpty-{os.getpid()}.sock"
TAG = f"samx-tvpty-{os.getpid()}"

BAM = "/d/reads.bam"
FA = "/d/ref.fa"

# (name, width, height, tview args, steps). A step is (label, tmux send-keys args); a list of args
# whose first item is "-l" is sent literally.
KEYS_ALL = [
    ("help", ["?"]), ("close help", ["x"]),
    ("dot", ["."]), ("dot off", ["."]),
    ("ins off", ["i"]), ("ins on", ["i"]),
    ("names", ["r"]), ("names off", ["r"]),
    ("color mapq", ["m"]), ("color baseq", ["b"]), ("color cs", ["c"]), ("color csq", ["z"]),
    ("color nt", ["n"]), ("cs view", ["C"]), ("nt view", ["N"]),
    ("inverse", ["v"]), ("inverse off", ["v"]),
    ("skip", ["s"]), ("skip off", ["s"]),
    ("right", ["Right"]), ("l", ["l"]), ("left", ["Left"]), ("h", ["h"]),
    ("L", ["L"]), ("H", ["H"]), ("S-Right", ["S-Right"]), ("S-Left", ["S-Left"]),
    ("down k", ["k"]), ("Down", ["Down"]), ("K", ["K"]), ("Up", ["Up"]), ("j", ["j"]), ("J", ["J"]),
    ("space", ["Space"]), ("backspace", ["BSpace"]), ("ctrl-l", ["C-l"]), ("ctrl-h", ["C-h"]),
    ("goto", ["g"]), ("goto type", ["-l", "chr2:50"]), ("goto enter", ["Enter"]),
    ("goto /", ["/"]), ("goto bad", ["-l", "nope:1"]), ("goto bad enter", ["Enter"]),
    ("goto again", ["g"]), ("goto ch", ["-l", "ch"]), ("tab", ["Tab"]), ("tab again", ["Tab"]),
    ("goto bs", ["BSpace"]), ("goto 1", ["-l", "r1:3"]), ("goto 1 enter", ["Enter"]),
    ("goto alias", ["g"]), ("alias", ["-l", "one:300"]), ("alias enter", ["Enter"]),
    ("goto pos", ["g"]), ("pos only", ["-l", "150"]), ("pos enter", ["Enter"]),
    ("goto esc", ["g"]), ("goto esc type", ["-l", "chr2"]), ("goto esc key", ["Escape"]),
    ("unknown key", ["-l", "Q"]),
]
SCENARIOS = [
    ("fasta-100x40", 100, 40, ["-p", "chr1:280", BAM, FA], KEYS_ALL),
    ("nofasta-80x24", 80, 24, [BAM], [
        ("help (no window)", ["?"]), ("dot", ["."]), ("space", ["Space"]), ("right", ["Right"]),
        ("goto", ["g"]), ("type", ["-l", "chr1:295"]), ("enter", ["Enter"]), ("down", ["Down"]),
        ("names", ["r"]),
    ]),
    ("sample-120x50", 120, 50, ["-s", "sampA", "-p", "chr1:100", BAM, FA], [
        ("dot", ["."]), ("space", ["Space"]), ("K", ["K"]), ("J", ["J"]),
    ]),
    ("cram-90x30", 90, 30, ["-p", "chr1:290", "/d/reads.cram", FA], [
        ("dot", ["."]), ("names", ["r"]), ("right", ["Right"]),
    ]),
    ("resize", 80, 24, ["-p", "chr1:280", BAM, FA], [
        ("help clipped", ["?"]), ("close", ["x"]),
        ("dot", ["."]), ("resize 120x45", ["@resize", "120", "45"]), ("redraw", ["l"]),
        ("help", ["?"]), ("close help", ["x"]), ("goto", ["g"]), ("goto type", ["-l", "chr1:9"]),
        ("goto enter", ["Enter"]), ("resize 70x20", ["@resize", "70", "20"]),
        ("redraw", ["h"]), ("help small", ["?"]), ("close small", ["x"]), ("names", ["r"]),
        ("resize 120x45 again", ["@resize", "120", "45"]), ("help shrunk", ["?"]),
        ("resize in help", ["@resize", "100", "30"]), ("after help", ["l"]), ("space", ["Space"]),
    ]),
    # A window below the old screen's bottom moves by what the screen gained (ncurses
    # adjust_window): the goto box starts at row 10, so after 10 -> 40 rows it is at row 40.
    ("grow-from-tiny", 40, 10, ["-p", "chr1:280", BAM, FA], [
        ("resize 100x40", ["@resize", "100", "40"]), ("redraw", ["l"]), ("goto", ["g"]),
        ("type", ["-l", "chr2:50"]), ("enter", ["Enter"]), ("help", ["?"]), ("close", ["x"]),
    ]),
    # Windows past the screen edge: help and goto are clipped, keys still go to them.
    ("tiny-40x10", 40, 10, ["-p", "chr1:280", BAM, FA], [
        ("help", ["?"]), ("close", ["x"]), ("goto", ["g"]), ("type", ["-l", "chr2:50"]),
        ("enter", ["Enter"]), ("names", ["r"]), ("goto 2", ["/"]), ("tab", ["Tab"]),
        ("enter 2", ["Enter"]),
    ]),
]


def tmux(*a: str, check: bool = True) -> str:
    r = subprocess.run(["tmux", "-S", str(SOCK), *a], capture_output=True, text=True)
    if check and r.returncode != 0:
        raise RuntimeError(f"tmux {' '.join(a)}: {r.stderr.strip()}")
    return r.stdout


def screen(target: str) -> tuple[str, str]:
    cells = tmux("capture-pane", "-p", "-e", "-N", "-t", target)
    cur = tmux("display-message", "-p", "-t", target, "#{cursor_x},#{cursor_y},#{pane_dead}")
    return cells, cur.strip()


def cells(capture: str) -> list[list[tuple]]:
    """What each cell looks like: (char, fg, bg, bold, underline, reverse). How a program set the
    colour does not matter (`ESC[31m` and `ESC[38;5;1m` are the same red), nor does the
    foreground of a plain blank (ncurses clears with `el`, which leaves tmux's default there)."""
    fg = bg = None
    bold = ul = rev = False
    rows = []
    for line in capture.split("\n"):
        row = []
        i = 0
        while i < len(line):
            if line.startswith("\x1b[", i):
                j = line.index("m", i)
                ps = [int(x) if x else 0 for x in line[i + 2:j].split(";")]
                k = 0
                while k < len(ps):
                    p = ps[k]
                    if p == 0:
                        fg = bg = None
                        bold = ul = rev = False
                    elif p == 1:
                        bold = True
                    elif p == 22:
                        bold = False
                    elif p == 4:
                        ul = True
                    elif p == 24:
                        ul = False
                    elif p == 7:
                        rev = True
                    elif p == 27:
                        rev = False
                    elif 30 <= p <= 37:
                        fg = p - 30
                    elif 90 <= p <= 97:
                        fg = p - 82
                    elif p == 39:
                        fg = None
                    elif 40 <= p <= 47:
                        bg = p - 40
                    elif 100 <= p <= 107:
                        bg = p - 92
                    elif p == 49:
                        bg = None
                    elif p in (38, 48):
                        if ps[k + 1] == 5:
                            v = ps[k + 2]
                            k += 2
                        else:
                            v = tuple(ps[k + 2:k + 5])
                            k += 4
                        if p == 38:
                            fg = v
                        else:
                            bg = v
                    k += 1
                i = j + 1
                continue
            ch = line[i]
            plain = ch == " " and not ul and not rev
            row.append((ch, None if plain else fg, bg, bold, ul, rev))
            i += 1
        rows.append(row)
    return rows


def settle(targets: list[str], first: bool = False) -> dict[str, tuple[str, str]]:
    """Wait until every pane's screen has stopped changing (and, at start, shows something)."""
    deadline = time.time() + (20 if first else 8)
    time.sleep(0.4)
    last = {t: screen(t) for t in targets}
    stable = 0
    while time.time() < deadline:
        time.sleep(0.2)
        now = {t: screen(t) for t in targets}
        ready = all(now[t][0].strip() for t in targets) or not first
        stable = stable + 1 if now == last and ready else 0
        last = now
        if stable >= 3:
            break
    return last


def run_scenario(name: str, w: int, h: int, args: list[str], steps) -> int:
    tools = {"samtools": ["samtools", "tview"], "samx": ["/samx/samx", "tview"]}
    targets = []
    for tool, argv in tools.items():
        cname = f"{TAG}-{name}-{tool}"
        cmd = ["docker", "run", "--rm", "-it", "--network=none", "--name", cname, "-e", "TERM=xterm",
               "-v", f"{DATA}:/d:ro", "-v", f"{SAMX}:/samx/samx:ro", IMAGE, *argv, *args]
        sess = f"{name}-{tool}"
        tmux("new-session", "-d", "-s", sess, "-x", str(w), "-y", str(h), " ".join(cmd))
        tmux("set-option", "-t", sess, "remain-on-exit", "on")
        targets.append(sess)
    diffs = 0

    def compare(label: str) -> None:
        nonlocal diffs
        got = settle(targets, first=label == "start")
        a, b = got[targets[0]], got[targets[1]]
        ca, cb = cells(a[0]), cells(b[0])
        if ca == cb and a[1] == b[1]:
            print(f"  {name}: {label}: identical")
            return
        diffs += 1
        print(f"  {name}: {label}: DIFFERS (cursor,dead samtools {a[1]} samx {b[1]})")
        if os.environ.get("TVIEW_DUMP"):
            for who, c in (("samtools", ca), ("samx", cb)):
                print(f"    --- {who}")
                for r in c:
                    print("    |" + "".join(x[0] for x in r) + "|")
        shown = 0
        for i in range(max(len(ca), len(cb))):
            x = ca[i] if i < len(ca) else []
            y = cb[i] if i < len(cb) else []
            if x == y:
                continue
            cols = [j for j in range(max(len(x), len(y))) if (x[j:j + 1] or None) != (y[j:j + 1] or None)]
            print(f"    row {i}: {len(cols)} cell(s) differ, first at column {cols[0]}")
            print(f"      samtools {''.join(c[0] for c in x)!r}\n      samx     {''.join(c[0] for c in y)!r}")
            for j in cols[:3]:
                print(f"      col {j}: samtools {x[j] if j < len(x) else None} samx {y[j] if j < len(y) else None}")
            shown += 1
            if shown >= 6:
                print("    ...")
                break

    try:
        compare("start")
        for label, keys in steps:
            for t in targets:
                if keys[0] == "@resize":
                    tmux("resize-window", "-t", t, "-x", keys[1], "-y", keys[2])
                else:
                    tmux("send-keys", "-t", t, *keys)
            compare(label)
        for t in targets:
            tmux("send-keys", "-t", t, "q")
        # Both must have exited (pane dead) before the final screens are compared.
        deadline = time.time() + 15
        while time.time() < deadline and not all(screen(t)[1].endswith(",1") for t in targets):
            time.sleep(0.2)
        compare("quit")
    finally:
        for t in targets:
            tmux("kill-session", "-t", t, check=False)
        for tool in tools:
            subprocess.run(["docker", "rm", "-f", f"{TAG}-{name}-{tool}"], capture_output=True)
    return diffs


def main() -> int:
    only = sys.argv[1:]
    total = 0
    tmux("-f", "/dev/null", "start-server", ";", "set-option", "-g", "exit-empty", "off", check=False)
    try:
        for sc in SCENARIOS:
            if only and sc[0] not in only:
                continue
            print(f"{sc[0]} ({sc[1]}x{sc[2]}): tview {' '.join(sc[3])}")
            total += run_scenario(*sc)
    finally:
        tmux("kill-server", check=False)
        SOCK.unlink(missing_ok=True)
    print(f"tview interactive: {total} differing step(s)")
    return min(total, 125)


if __name__ == "__main__":
    sys.exit(main())
