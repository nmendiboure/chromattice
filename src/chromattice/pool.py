"""Run jobs on several processes, or in this one (for a debugger)."""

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
    return InProcess() if workers == 1 else ProcessPoolExecutor(workers)
