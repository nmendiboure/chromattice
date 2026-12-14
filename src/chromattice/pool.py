"""Run jobs on several processes, or in this one (for a debugger)."""

import os
from concurrent.futures import Executor, Future, ProcessPoolExecutor


class InProcess(Executor):
    """Runs each job at once, in this process: breakpoints work."""

    def submit(self, function, /, *args, **kwargs):
        future = Future()
        try:
            future.set_result(function(*args, **kwargs))
        except Exception as error:
            future.set_exception(error)
        return future

    def terminate_workers(self):
        pass


def make_pool(workers):
    """workers processes in parallel, or this process alone if 1."""
    if workers == 1:
        return InProcess()
    # One core per process: without this, NumPy starts as many threads as
    # cores in each process, and they slow each other down
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ.setdefault(name, "1")
    return ProcessPoolExecutor(workers)
