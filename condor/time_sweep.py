"""Time a Condor sweep from submission to its last job finishing.

    python3 condor/time_sweep.py <sweep> <cluster_id> [--poll SECONDS]

Polls condor/logs/<sweep>/condor.log. Times come from Condor's own event
timestamps, so this can be stopped and rerun at any point, even after the sweep
has finished. Writes the summary to data/<sweep>/timing.txt.

Exits 0 if every job succeeded, 1 if any failed or was removed, and 2 if the
only jobs left are held (those need fixing by hand, then rerun this script).
"""
import argparse
from datetime import datetime
import os
import re
import statistics
import sys
import time

PROJ_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

EVENT = re.compile(r'^(\d{3}) \((\d+)\.(\d+)\.\d+\) (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)')
SUBMIT, EXECUTE, EVICTED, TERMINATED, ABORTED, HELD, RELEASED = (
    '000', '001', '004', '005', '009', '012', '013')


def read_jobs(log_path: str, cluster: int) -> dict:
    """Return {process: {state, submit, start, end}} for one cluster."""
    jobs = {}
    terminated = None  # job whose return value is on an upcoming line
    with open(log_path) as f:
        for line in f:
            match = EVENT.match(line)
            if not match:
                if terminated is not None and 'termination' in line:
                    ok = 'Normal termination (return value 0)' in line
                    terminated['state'] = 'done' if ok else 'failed'
                    terminated = None
                continue
            terminated = None
            code, job_cluster, process, stamp = match.groups()
            if int(job_cluster) != cluster:
                continue
            when = datetime.strptime(stamp, '%Y-%m-%d %H:%M:%S')
            job = jobs.setdefault(int(process), {'state': 'idle'})
            if code == SUBMIT:
                job['submit'] = when
            elif code == EXECUTE:
                job.update(state='running', start=when)
            elif code == EVICTED:
                job['state'] = 'idle'
            elif code == HELD:
                job['state'] = 'held'
            elif code == RELEASED:
                job['state'] = 'idle'
            elif code == ABORTED:
                job.update(state='removed', end=when)
            elif code == TERMINATED:
                job.update(state='terminating', end=when)
                terminated = job
    return jobs


def count_states(jobs: dict) -> dict:
    counts = {}
    for job in jobs.values():
        counts[job['state']] = counts.get(job['state'], 0) + 1
    return counts


def summarize(jobs: dict, cluster: int, results: int) -> str:
    """Timing over the jobs that have ended."""
    ended = [j for j in jobs.values() if 'end' in j]
    lines = [f"cluster {cluster}: {len(jobs)} jobs, {count_states(jobs)}",
             f"result files: {results}"]
    if ended:
        first_submit = min(j['submit'] for j in jobs.values())
        last_end = max(j['end'] for j in ended)
        lines += [f"submitted:    {first_submit}",
                  f"last job end: {last_end}",
                  f"total time:   {last_end - first_submit}"]
    run_times = [(j['end'] - j['start']).total_seconds() for j in ended if 'start' in j]
    if run_times:
        lines.append(f"per job (final attempt): median {statistics.median(run_times):.0f} s, "
                     f"min {min(run_times):.0f} s, max {max(run_times):.0f} s")
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('sweep')
    parser.add_argument('cluster', type=int)
    parser.add_argument('--poll', type=float, default=15)
    args = parser.parse_args()

    log_path = os.path.join(PROJ_DIR, 'condor', 'logs', args.sweep, 'condor.log')
    run_dir = os.path.join(PROJ_DIR, 'data', args.sweep)
    with open(os.path.join(run_dir, 'job_list.txt')) as f:
        expected = sum(1 for line in f if line.strip())

    previous = None
    while True:
        jobs = read_jobs(log_path, args.cluster)
        counts = count_states(jobs)
        if counts != previous:
            print(f"{datetime.now():%H:%M:%S} {counts}", flush=True)
            previous = counts
        finished = sum(counts.get(s, 0) for s in ('done', 'failed', 'removed'))
        held = counts.get('held', 0)
        if len(jobs) >= expected and finished + held == len(jobs):
            break
        time.sleep(args.poll)

    results = sum(name.endswith('.pkl') for name in os.listdir(os.path.join(run_dir, 'runs')))
    summary = summarize(jobs, args.cluster, results)
    print(summary)
    with open(os.path.join(run_dir, 'timing.txt'), 'w') as f:
        f.write(summary + '\n')

    if held:
        sys.exit(2)
    sys.exit(0 if counts.get('done', 0) == expected else 1)


if __name__ == '__main__':
    main()
