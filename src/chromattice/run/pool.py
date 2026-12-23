"""Run jobs on several processes, or in this one (for a debugger)."""

import os
import time
from concurrent.futures import (
    Executor, Future, ProcessPoolExecutor, as_completed,
)
from contextlib import contextmanager


class InProcess(Executor):
    """Runs each job at once, in this process: breakpoints work."""

    def submit(self, function, /, *args, **kwargs):
        future = Future()
        try:
            future.set_result(function(*args, **kwargs))
        except Exception as error:
            future.set_exception(error)
        return future


@contextmanager
def make_pool(workers):
    """workers processes in parallel, or this process alone if 1."""
    if workers == 1:
        yield InProcess()
        return
    # One core per process: without this, NumPy starts as many threads as
    # cores in each process, and they slow each other down
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ.setdefault(name, "1")
    with ProcessPoolExecutor(workers) as pool:
        try:
            yield pool
        except KeyboardInterrupt:
            # Ctrl+C: without this, the pool would finish all the jobs
            pool.terminate_workers()
            raise


def run_jobs(function, jobs, workers):
    """Run function(*args) for each {name: args}, print the progress.

    A failed job does not stop the others. Return the names of the failed.
    """
    failed = []
    start = time.perf_counter()
    with make_pool(workers) as pool:
        names = {pool.submit(function, *args): name
                 for name, args in jobs.items()}
        for done, job in enumerate(as_completed(names), 1):
            name, error = names[job], job.exception()
            minutes = (time.perf_counter() - start) / 60
            each = minutes * min(workers, len(jobs)) / done
            print(f"  {done}/{len(jobs)}  {name}: "
                  f"{repr(error) if error else 'done'}  "
                  f"({minutes:.1f} min, {each:.1f} min each)", flush=True)
            if error:
                failed.append(name)
    return failed
