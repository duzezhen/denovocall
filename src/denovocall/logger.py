"""Write the run log to standard error, minimap2 style: [M::function::seconds*CPU] message.

A step is a block: a title line after a blank line, then indented lines below it:
"  - " for results, "  $ " for job commands and "  # " for progress.
"""
import os
import resource
import sys
import time

START = time.time()


def format_width(x, width):
    """Format X in WIDTH characters, with as many decimals as fit (65.703, 106.61, 2817.8)."""
    return f"{x:.{max(0, width - len(str(int(x))) - 1)}f}"


def measure():
    """Return the seconds since the start and the CPU seconds of this process and its children."""
    t = os.times()
    return time.time() - START, t.user + t.system + t.children_user + t.children_system


def emit(message, depth=2):
    """Print MESSAGE with the name of the function DEPTH frames up, the run time and the CPU ratio."""
    name = sys._getframe(depth).f_code.co_name[:10].ljust(10, ".")
    elapsed, cpu = measure()
    print(f"[M::{name}::{format_width(elapsed, 6)}*{format_width(cpu / max(elapsed, 1e-3), 4)}] {message}", file=sys.stderr, flush=True)


def log(message):
    emit(message)


def log_step(title):
    print(file=sys.stderr)
    emit(f"{title} ...")


def log_items(pairs):
    """Log (label, value) pairs with the labels and the values aligned."""
    pairs = [(f"{k}:", str(v)) for k, v in pairs]
    if not pairs:
        return
    width = max(len(k) for k, _ in pairs)
    vwidth = max(len(v) for _, v in pairs)
    for k, v in pairs:
        emit(f"  - {k:<{width}} {v:>{vwidth}}")


def log_item(text):
    emit(f"  - {text}")


def log_command(command):
    emit(f"  $ {command}")


def log_progress(text):
    emit(f"  # {text}")


def log_end():
    """Log the run time, CPU time and peak memory, then a blank line to separate runs."""
    elapsed, cpu = measure()
    rss = max(resource.getrusage(r).ru_maxrss for r in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    print(file=sys.stderr)
    emit(f"Real time: {elapsed:.3f} sec; CPU: {cpu:.3f} sec; Peak RSS: {rss / 2**20:.3f} GB")
    print(file=sys.stderr)


def format_time(seconds):
    m, s = divmod(round(seconds), 60)
    return f"{m // 60}h{m % 60:02d}m" if m >= 60 else f"{m}m{s:02d}s"
