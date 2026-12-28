"""Background jobs (long passes over a spectrum cube) without blocking the window.

A job is a plain Python thread; its progress, result or error goes into a queue that a GUI-thread timer drains, so
every callback runs on the GUI thread. No Qt object crosses threads and no signal is emitted from a worker (PySide6
runs a slot connected to a plain function on the emitting thread; see the sami-desktop-gui skill, section 6).
h5py serialises reads with its own lock, so a job and the GUI can read the same file.
"""

from __future__ import annotations

import logging
import queue
import threading
from dataclasses import dataclass, field
from typing import Any, Callable

from PySide6.QtCore import QObject, QTimer, Signal

from ..core.maptools import Cancelled

log = logging.getLogger("edspresso.gui")


@dataclass
class Job:
    key: str
    title: str
    on_done: Callable[[Any], None]
    on_error: Callable[[str], None] | None = None
    on_progress: Callable[[float], None] | None = None
    cancel_event: threading.Event = field(default_factory=threading.Event)
    progress: float = 0.0
    thread: threading.Thread | None = None

    def cancelled(self) -> bool:
        return self.cancel_event.is_set()


class Jobs(QObject):
    """One runner per window. `submit` replaces a running job with the same key (the newer request wins)."""

    activity = Signal(str, float)  # text, progress 0..1 ('' when idle)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._q: queue.Queue = queue.Queue()
        self._jobs: dict[str, Job] = {}
        self._threads: list[threading.Thread] = []  # every started worker, replaced ones included (joined at close)
        self._timer = QTimer(self)
        self._timer.setInterval(40)
        self._timer.timeout.connect(self._drain)

    def submit(self, key: str, title: str, fn: Callable, on_done, on_error=None, on_progress=None) -> Job:
        """fn(progress, cancelled) -> result runs on a worker thread; callbacks run on the GUI thread."""
        old = self._jobs.get(key)
        if old is not None:
            old.cancel_event.set()
        job = Job(key, title, on_done, on_error, on_progress)
        self._jobs[key] = job

        def run():
            try:
                res = fn(lambda f: self._q.put(("progress", job, f)), job.cancelled)
            except Cancelled:
                self._q.put(("cancelled", job, None))
            except Exception as exc:  # noqa: BLE001  reported to the user on the GUI thread
                log.exception("background job %s failed", title)
                self._q.put(("error", job, f"{type(exc).__name__}: {exc}"))
            else:
                self._q.put(("done", job, res))

        job.thread = threading.Thread(target=run, name=f"edspresso-{key}", daemon=True)
        job.thread.start()
        self._threads = [t for t in self._threads if t.is_alive()] + [job.thread]
        if not self._timer.isActive():
            self._timer.start()
        self.activity.emit(title, 0.0)
        return job

    def run_now(self, fn: Callable):
        """Run fn(progress, cancelled) on the calling thread (small jobs, tests)."""
        return fn(lambda f: None, lambda: False)

    def cancel(self, key: str):
        """Stop a job: its worker is told to stop, and its callbacks will not run (its view may be gone)."""
        job = self._jobs.pop(key, None)
        if job is not None:
            job.cancel_event.set()

    def cancel_all(self, wait_s: float = 3.0):
        for job in list(self._jobs.values()):
            job.cancel_event.set()
        for t in self._threads:  # replaced jobs were cancelled when replaced; still wait for them
            t.join(wait_s)
        self._threads = [t for t in self._threads if t.is_alive()]  # one still running may be reading: `quiet`
        self._jobs.clear()
        self._timer.stop()

    def busy(self) -> bool:
        return bool(self._jobs)

    def wait(self, timeout_s: float = 60.0):
        """Block until every job has finished and its callbacks ran (tests and the self-test)."""
        import time
        end = time.monotonic() + timeout_s
        while self._jobs and time.monotonic() < end:
            for job in list(self._jobs.values()):
                if job.thread is not None:
                    job.thread.join(0.05)
            self._drain()
        self._drain()

    def quiet(self, timeout_s: float = 5.0) -> bool:
        """Wait as `wait` does, then for the workers of cancelled and replaced jobs (they may still be reading a
        file); False when a worker is still running after the timeout. Asked before a file's handle is replaced
        (rename, io/rename.py)."""
        import time
        end = time.monotonic() + timeout_s
        self.wait(timeout_s)
        for t in self._threads:
            t.join(max(0.0, end - time.monotonic()))
        return not self._jobs and not any(t.is_alive() for t in self._threads)

    def _drain(self):
        while True:
            try:
                kind, job, payload = self._q.get_nowait()
            except queue.Empty:
                break
            current = self._jobs.get(job.key) is job
            if kind == "progress":
                job.progress = float(payload)
                if current:
                    if job.on_progress is not None:
                        job.on_progress(job.progress)
                    self.activity.emit(job.title, job.progress)
                continue
            if current:
                del self._jobs[job.key]
                if kind == "done":
                    job.on_done(payload)
                elif kind == "error" and job.on_error is not None:
                    job.on_error(payload)
        if not self._jobs:
            self._timer.stop()
            self.activity.emit("", 1.0)
        else:
            j = next(iter(self._jobs.values()))
            self.activity.emit(j.title, j.progress)
