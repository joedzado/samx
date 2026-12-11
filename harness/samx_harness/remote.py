"""Run the harness on another machine over SSH. Used on helium to drive the Windows VM.

    verify remote HOST [--] VERIFY-ARGS...   e.g. verify remote win run

Steps: stream the working tree (tracked + untracked-not-ignored files) as a tar over SSH, build samx
there, run `uv run verify …`, then copy back what that command produces (tests/expected/<sub> for gen,
metrics/results/<platform>.json for run). Hosts are configured in harness/remote_hosts.toml.
"""

from __future__ import annotations

import io
import subprocess
import tarfile
import tomllib

from .paths import ROOT

HOSTS_FILE = ROOT / "harness" / "remote_hosts.toml"


def _hosts() -> dict:
    return tomllib.loads(HOSTS_FILE.read_text())


def _tree_files() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT, capture_output=True, check=True,
    ).stdout
    return [f for f in out.decode().split("\0") if f and (ROOT / f).is_file()]


def _tar(files: list[str]) -> bytes:
    buf = io.BytesIO()
    # PAX stores non-ASCII names (tests/expected/view_review/u-unicode-out/出力) as tagged UTF-8; in a GNU
    # header they are raw bytes, which Windows tar decodes with the local code page and rejects.
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tf:
        for f in files:
            tf.add(ROOT / f, arcname=f, recursive=False)
    return buf.getvalue()


def _ssh(host: dict, command: str, stdin: bytes | None = None, capture: bool = False):
    target = host["ssh"] if isinstance(host["ssh"], list) else [host["ssh"]]
    argv = ["ssh", "-o", "BatchMode=yes", *target, command]
    return subprocess.run(argv, input=stdin, capture_output=capture, check=False)


def _wrap(host: dict, cmd: str) -> str:
    if host["shell"] == "posix":
        return f"{host.get('prelude', 'true')} && cd {host['dir']} && {cmd}"
    # The VM's OpenSSH default shell must be cmd.exe (sync_up and fetch use cmd syntax and binary
    # stdin/stdout); run the build and verify through PowerShell.
    ps = f"{host.get('prelude', '')}; Set-Location '{host['dir']}'; {cmd}; exit $LASTEXITCODE"
    return f'powershell -NoProfile -Command "{ps}"'


def sync_up(host: dict) -> None:
    data = _tar(_tree_files())
    if host["shell"] == "posix":
        cmd = f"mkdir -p {host['dir']} && tar -xf - -C {host['dir']}"
    else:
        cmd = (f'powershell -NoProfile -Command "New-Item -ItemType Directory -Force \'{host["dir"]}\' | Out-Null"'
               f" && tar -xf - -C \"{host['dir']}\"")
    r = _ssh(host, cmd, stdin=data)
    if r.returncode != 0:
        raise SystemExit(f"sync to {host['ssh']} failed")


def fetch(host: dict, rel_paths: list[str]) -> None:
    joined = " ".join(f'"{p}"' for p in rel_paths)
    cmd = (f"cd {host['dir']} && tar -cf - {joined} 2>/dev/null" if host["shell"] == "posix"
           else f'tar -cf - -C "{host["dir"]}" {joined}')
    r = _ssh(host, cmd, capture=True)
    if r.stdout:
        with tarfile.open(fileobj=io.BytesIO(r.stdout), mode="r") as tf:
            tf.extractall(ROOT, filter="data")


def main(name: str, verify_args: list[str]) -> int:
    hosts = _hosts()
    if name not in hosts:
        print(f"unknown host {name!r}; known: {', '.join(hosts)}")
        return 2
    host = hosts[name]
    sync_up(host)
    build = "cargo build --workspace --quiet"
    if verify_args and verify_args[0] in ("large-check", "win-extra"):
        build += " --release"
    verify = "uv run --quiet verify " + " ".join(verify_args)
    if verify_args and verify_args[0] == "run" and "--platform" not in verify_args:
        verify += f" --platform {host['platform']}"
    r = _ssh(host, _wrap(host, f"{build} && {verify}" if host["shell"] == "posix" else f"{build}; if ($?) {{ {verify} }}"))
    back: list[str] = []
    if verify_args and verify_args[0] == "gen":
        sub = verify_args[1]
        back.append(f"tests/expected/{sub}")
    if verify_args and verify_args[0] == "run":
        back.append(f"metrics/results/{host['platform']}.json")
    if verify_args and verify_args[0] in ("large-check", "win-extra"):
        kind = "large" if verify_args[0] == "large-check" else "extra"
        back.append(f"metrics/results/{host['platform']}-{kind}.json")
    if back:
        fetch(host, back)
    if verify_args and verify_args[0] == "run":
        from . import scoreboard

        scoreboard.write()
    return r.returncode
