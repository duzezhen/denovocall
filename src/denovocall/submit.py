"""Run independent shell jobs, at most -j at a time, here or through a batch scheduler.

cli.main() calls configure() once with -t, -j, --run and the child's name; every step then hands
its jobs to submit(), which runs them as configured.

A batch of N jobs is split into min(N, -j) groups; each group is one worker (one scheduler job)
that runs its jobs in turn. A scheduler therefore sees at most -j submissions per batch, however
many jobs it holds (some sites limit submissions per hour).
"""
from contextlib import suppress
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import time
import uuid

from .cache import active_cache
from .logger import format_time, log_command, log_item, log_progress

# set by configure()
CONFIG = dict(threads=1, parallel=1, run=("local", ""), sample="denovocall")
# random hex digits that end a batch name
BATCH_TAG = 6
# commands logged per batch; above twice as many jobs, progress goes in steps of 10%
SHOWN_COMMANDS = 10
# seconds between heartbeats of a waiting submit()
BEAT = 30
# a worker checks the heartbeat this often (s) and ends after this many checks without one
WATCH = 60, 5

# Submit a job script on stdin and wait for it to end: (submit, CPU request, job name, cancel).
SCHEDULERS = {
    "slurm": ("sbatch --wait --quiet --output={log}", "--cpus-per-task={threads}", "--job-name={name}",
              "scancel --me --name={name}"),
    "sge": ("qsub -sync y -V -j y -S /bin/bash -o {log}", "", "-N {name}", "qdel {name}"),
    "pbs": ("qsub -W block=true -V -j oe -S /bin/bash -o {log}", "", "-N {name}",
            "sh -c 'qselect -N {name} | xargs -r qdel'"),
    "lsf": ("bsub -K -oo {log}", "-n {threads} -R span[hosts=1]", "-J {name}", "bkill -J {name} 0"),
}


def parse_run(spec):
    """Return (system, scheduler options) from "local" or "SYSTEM[:OPTS]"; raise ValueError otherwise."""
    system, _, opts = spec.partition(":")
    if system not in ("local", *SCHEDULERS) or (system == "local" and opts):
        raise ValueError(f"--run must be local or SYSTEM[:OPTS] with SYSTEM one of {', '.join(SCHEDULERS)}")
    try:
        shlex.split(opts)  # unbalanced quotes fail here, not in a job
    except ValueError as e:
        raise ValueError(f"--run {spec}: {e}") from None
    return system, opts


def write_worker(path, group, stop, beat):
    """Write to PATH a bash script running each (label, command, OUT) of GROUP in turn.

    A command writes OUT.tmp, renamed to OUT on success; its messages go to OUT.log, kept on
    failure. A failure creates STOP, so that no worker starts a further job. Finished jobs are
    skipped, so a script started again (e.g. requeued by the scheduler) resumes.

    submit() rewrites BEAT while it waits. A watchdog ends the worker and its commands when BEAT stays
    unchanged for WATCH[0] * WATCH[1] seconds: the run that started it was killed (e.g. by scancel,
    which may SIGKILL denovocall before it can cancel its jobs). It compares contents, not times, so
    clocks may differ between nodes. A run suspended that long (Ctrl-Z, scontrol suspend) loses its
    workers too; a rerun resumes.
    """
    q = shlex.quote
    every, checks = WATCH
    watchdog = (f"trap 'kill $! 2>/dev/null; exit' TERM; last= n=0; while sleep {every} & wait $!; do b=$(cat {q(str(beat))} 2>/dev/null) || b=; "
                f"if [ \"$b\" = \"$last\" ]; then n=$((n+1)); [ $n -ge {checks} ] && kill -TERM 0; "
                f"else n=0; last=$b; fi; done")
    lines = ["#!/bin/bash", f"cd {q(os.getcwd())} || exit 1",
             f"( {watchdog} ) & watchdog=$!", "trap 'kill $watchdog 2>/dev/null' EXIT"]
    for _, cmd, out in group:
        tmp, log = f"{out}.tmp", f"{out}.log"
        lines += [f"[ -e {q(str(stop))} ] && exit 0",
                  f"if [ -e {q(str(out))} ]; then :; "
                  f"elif bash -euo pipefail -c {q(cmd)} > {q(log)} 2>&1 && mv -- {q(tmp)} {q(str(out))}; "
                  f"then rm -f -- {q(log)}; else rc=$?; touch {q(str(stop))}; exit $rc; fi"]
    path.write_text("\n".join(lines) + "\n")


def start_worker(script, log, system, opts, threads, name):
    """Start the worker SCRIPT here or as one scheduler job; its own messages go to LOG. The scheduler gets a
    one-line script that runs SCRIPT, as schedulers limit the size of a job script."""
    log.unlink(missing_ok=True)
    cache = active_cache.get()
    command = [*(cache.worker_command if cache else ("bash",)), str(script.resolve())]
    if system == "local":
        with log.open("w") as f:
            return subprocess.Popen(command, stdout=f, stderr=f, start_new_session=True)
    base, cpus, job_name, _ = SCHEDULERS[system]
    argv = shlex.split(base.format(log=shlex.quote(str(log))))
    argv += shlex.split(cpus.format(threads=threads)) + shlex.split(opts.replace("{threads}", str(threads)))
    argv += shlex.split(job_name.format(name=name))  # last, so OPTS cannot rename it
    p = subprocess.Popen(argv, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True, start_new_session=True)
    p.stdin.write(f"#!/bin/bash\nexec {shlex.join(command)}\n")
    p.stdin.close()
    return p


def configure(threads, parallel, run, sample):
    """Set the CPUs per job (-t), the jobs at once (-j), local or SYSTEM[:OPTS] (--run, raising ValueError if
    malformed) and the sample naming the batches."""
    CONFIG.update(threads=threads, parallel=parallel, run=parse_run(run), sample=sample)


def find_batch_files(folder, step):
    """Return the worker scripts, logs, stop and heartbeat files that submit() left in FOLDER for batches of STEP."""
    name = re.compile(rf".+-{step}-[0-9a-f]{{{BATCH_TAG}}}(\.\d+\.(sh|log)|\.stop|\.beat)")
    return [f for f in folder.iterdir() if name.fullmatch(f.name)]


def threads():
    """CPUs per job, for the commands handed to submit()."""
    return CONFIG["threads"]


def submit(jobs, step):
    """Run each (label, command, OUT) whose OUT is missing, in at most -j workers; raise if any fails.

    The batch is named SAMPLE-STEP-XXXXXX (SAMPLE with characters other than letters, digits, _
    and - replaced by _; XXXXXX random, so that concurrent runs rarely share a name): the scheduler
    jobs carry the name, and a cancel matches it.

    Each job may use -t CPUs. Finished jobs survive a failure or an interruption, so a rerun
    resumes. Ctrl-C or SIGTERM stops the workers and cancels their scheduler jobs; if this process
    is killed outright, the workers end themselves once its heartbeat stops (see write_worker).
    """
    todo = [(label, cmd, Path(out).absolute()) for label, cmd, out in jobs if not Path(out).exists()]
    if not todo:
        if jobs:
            log_item(f"Jobs reused from a previous run ({step}): {len(jobs)}")
        return
    threads, parallel, sample, (system, opts) = CONFIG["threads"], CONFIG["parallel"], CONFIG["sample"], CONFIG["run"]
    tag = re.sub(r"[^A-Za-z0-9_-]", "_", sample)[:32]
    name = f"{tag if tag[:1].isalpha() else 'S' + tag}-{step}-{uuid.uuid4().hex[:BATCH_TAG]}"
    groups = [todo[k::parallel] for k in range(min(parallel, len(todo)))]
    sizes = sorted({len(g) for g in groups})
    log_item(f"Jobs: {len(todo)}"
             + (f" in {len(groups)} group{'s' * (len(groups) > 1)} of {'-'.join(map(str, sizes))} run at once"
                if sizes[-1] > 1 else f", {len(groups)} at a time")
             + ("" if system == "local" else f", via {system} as {name}"))
    for _, cmd, _ in todo[:SHOWN_COMMANDS]:
        log_command(cmd)
    if len(todo) > SHOWN_COMMANDS:
        log_item(f"... and {len(todo) - SHOWN_COMMANDS} more jobs of the same kind")
    stop = todo[0][2].parent / f"{name}.stop"
    beat = stop.with_suffix(".beat")
    scripts = [stop.with_name(f"{name}.{k+1}.sh") for k in range(len(groups))]
    logs = [s.with_suffix(".log") for s in scripts]
    cache = active_cache.get()
    if cache:
        cache.check_writes([stop, beat, *scripts, *logs, *(Path(f"{out}{suffix}") for _, _, out in todo
                                                     for suffix in ("", ".tmp", ".log"))])
    beat.write_text(f"{time.time()}\n")
    for script, group in zip(scripts, groups):
        write_worker(script, group, stop, beat)
    for _, _, out in todo:
        Path(f"{out}.log").unlink(missing_ok=True)  # so that a failure never points to an old log
    workers, done = [], set()
    old = signal.getsignal(signal.SIGINT), signal.signal(signal.SIGTERM, signal.default_int_handler)  # SIGTERM = Ctrl-C
    try:
        for script, log in zip(scripts, logs):
            workers.append(start_worker(script, log, system, opts, threads, name))
        last = [time.time()] * len(groups)  # when each group last finished a job
        beaten = time.time()
        while True:
            if time.time() - beaten >= BEAT:
                beaten = time.time()
                with suppress(OSError):
                    beat.write_text(f"{beaten}\n")
            running = [p.poll() is None for p in workers]
            for k, group in enumerate(groups):
                for label, _, out in group:
                    if out not in done and out.exists():
                        done.add(out)
                        n, now = len(done), time.time()
                        if len(todo) <= SHOWN_COMMANDS * 2:
                            log_progress(f"{n}/{len(todo)} done: {label} ({format_time(now - last[k])})")
                        elif n * 10 // len(todo) > (n - 1) * 10 // len(todo):
                            log_progress(f"{n * 100 // len(todo):3d}% ({n}/{len(todo)}) done")
                        last[k] = now
            if not any(running):
                break
            if any(p.returncode for p in workers):
                stop.touch()  # a worker killed by the scheduler, or rejected, stops the others too
            time.sleep(1)
    except BaseException:
        signal.signal(signal.SIGINT, signal.SIG_IGN)  # a second Ctrl-C must not skip the cancel below
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        stop.touch()
        for p in workers:
            with suppress(ProcessLookupError):
                os.killpg(p.pid, signal.SIGTERM)
        for p in workers:
            p.wait()
        if system != "local":  # every submit command has ended, so no job can appear after this
            subprocess.run(shlex.split(SCHEDULERS[system][3].format(name=name)), stderr=subprocess.DEVNULL)
        raise
    finally:
        signal.signal(signal.SIGINT, old[0])
        signal.signal(signal.SIGTERM, old[1])
        stop.unlink(missing_ok=True)
        beat.unlink(missing_ok=True)
        for script, log in zip(scripts, logs):
            script.unlink(missing_ok=True)
            if log.exists() and not log.stat().st_size:
                log.unlink()
    for k, p in enumerate(workers):
        left = [(label, out) for label, _, out in groups[k] if not out.exists()]
        if p.returncode == 0 and not left:
            logs[k].unlink(missing_ok=True)
        elif p.returncode:
            label, out = left[0] if left else (groups[k][-1][0], groups[k][-1][2])
            notes = [str(f) for f in (Path(f"{out}.log"), logs[k]) if f.exists() and f.stat().st_size]
            see = " and ".join(notes) or "the scheduler message above"
            log_item(f"Failed: {label} (exit {p.returncode}); see {see}")
    missing = len(todo) - len(done)
    if missing:
        log_item(f"Jobs not done: {missing}; fix the failure above, then rerun the same command")
        raise RuntimeError(f"{missing} of {len(todo)} jobs not done")
