"""Atomic stage publication, run locks, checked commands and provenance."""

from contextlib import contextmanager, ExitStack
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import shlex
import shutil
import signal
import subprocess
import tempfile
from time import monotonic

from .inputs import sha256


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def write_json(path, value):
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
        try:
            json.dump(value, handle, indent=2, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.replace(temp, path)
        finally:
            temp.unlink(missing_ok=True)


@contextmanager
def lock(path, blocking=False):
    with path.open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB))
        except BlockingIOError as error:
            raise ValueError(f"Another BoneMeal process holds {path}") from error
        yield


def file_identity(path):
    before = path.stat()
    digest = sha256(path)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (
        after.st_size, after.st_mtime_ns, after.st_ino
    ):
        raise ValueError(f"Input changed while reading: {path}")
    return {"size": after.st_size, "sha256": digest}


def output_hashes(directory):
    return {str(path.relative_to(directory)): file_identity(path)
            for path in sorted(directory.rglob("*"))
            if path.is_file() and path != directory / "stage.json"}


def executable(name, version_flag):
    path = shutil.which(name)
    if path is None:
        raise ValueError(f"Required executable not found: {name}")
    absolute = str(Path(path).absolute())
    try:
        result = subprocess.run([absolute, version_flag], text=True, errors="replace",
                                stdin=subprocess.DEVNULL, capture_output=True, timeout=30)
    except subprocess.TimeoutExpired as error:
        raise ValueError(f"Timed out while checking software version: {absolute}") from error
    # FastTree -help prints the version on stderr and can exit nonzero.
    lines = (result.stdout + result.stderr).strip().splitlines()
    if not lines or (result.returncode and version_flag != "-help"):
        raise ValueError(f"Cannot identify software version: {absolute} {version_flag}")
    return {"path": absolute, "version": lines[0], **file_identity(Path(absolute))}


class Run:
    def __init__(self, out, cpu):
        self.out = out
        self.cpu = cpu
        self.current = "setup"
        self.log = out / "commands.jsonl"
        self.logs = out / "logs"
        self.started = now()
        self.start_time = monotonic()

    def status(self, status, **detail):
        write_json(self.out / "status.json", {"status": status, "stage": self.current,
                   "started": self.started, "updated": now(),
                   "elapsed_seconds": round(monotonic() - self.start_time, 3), **detail})

    def event(self, **record):
        with self.log.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps({"time": now(), **record}, sort_keys=True) + "\n")

    def command(self, argv, *, cwd, stdin=None, stdout=None):
        argv = [str(arg) for arg in argv]
        display = shlex.join(argv)
        self.logs.mkdir(exist_ok=True)
        log_name = self.current.replace("/", "__") + ".log"
        log_path = self.logs / log_name
        env = dict(os.environ, OMP_NUM_THREADS=str(self.cpu), OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", LC_ALL="C")
        start = monotonic()
        command = {"stage": self.current, "argv": argv, "cwd": str(cwd),
                   "stdin": str(stdin) if stdin else None, "stdout": str(stdout) if stdout else None,
                   "log": str(log_path)}
        self.event(event="command_started", **command)
        with ExitStack() as stack:
            log = stack.enter_context(log_path.open("ab"))
            log.write(f"\n[{now()}] {display}\n".encode())
            log.flush()
            source = stack.enter_context(stdin.open("rb")) if stdin else subprocess.DEVNULL
            dest = stack.enter_context(stdout.open("wb")) if stdout else log
            process = subprocess.Popen(argv, cwd=cwd, stdin=source, stdout=dest, stderr=log,
                                       env=env, start_new_session=True)
            try:
                code = process.wait()
            except BaseException:
                if process.poll() is None:
                    try:
                        os.killpg(process.pid, signal.SIGTERM)
                        process.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid, signal.SIGKILL)
                        process.wait()
                    except ProcessLookupError:
                        process.wait()
                self.event(event="command_interrupted", returncode=process.returncode, **command)
                raise
        self.event(event="command_finished", returncode=code,
                   seconds=round(monotonic() - start, 3), **command)
        if code:
            raise ValueError(f"Command exited {code}: {display}. See {log_path}")

    def stage(self, name, action):
        self.current = name
        final = self.out / name
        if final.exists():
            manifest = final / "stage.json"
            if not manifest.is_file():
                raise ValueError(f"{name}: existing directory has no stage manifest: {final}")
            report = json.loads(manifest.read_text())
            if report["outputs"] != output_hashes(final):
                raise ValueError(f"{name}: recorded output was modified or lost in {final}")
            self.event(event="stage_reused", stage=name)
            return report["summary"]
        final.parent.mkdir(parents=True, exist_ok=True)
        for stale in final.parent.glob(f".{final.name}.partial-*"):
            if stale.is_dir() and not stale.is_symlink():
                shutil.rmtree(stale)
        print(f"Running {name}", flush=True)
        self.status("running")
        start = monotonic()
        with tempfile.TemporaryDirectory(prefix=f".{final.name}.partial-", dir=final.parent) as temp:
            path = Path(temp)
            summary = action(path)
            report = {"summary": summary, "completed": now(),
                      "seconds": round(monotonic() - start, 3), "outputs": output_hashes(path)}
            write_json(path / "stage.json", report)
            path.rename(final)
        self.event(event="stage_completed", stage=name, **report)
        return summary

