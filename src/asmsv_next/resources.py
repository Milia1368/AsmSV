"""Linux process-tree memory sampling and reaped-child CPU/IO accounting."""
import os
from pathlib import Path
import resource
import threading
import time


def usage_snapshot():
    own = resource.getrusage(resource.RUSAGE_SELF)
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return dict(user_seconds=own.ru_utime+child.ru_utime,
                system_seconds=own.ru_stime+child.ru_stime,
                storage_read_bytes=512*(own.ru_inblock+child.ru_inblock),
                storage_write_bytes=512*(own.ru_oublock+child.ru_oublock),
                main_lifetime_peak_rss_kib=own.ru_maxrss,
                reaped_child_lifetime_peak_rss_kib=child.ru_maxrss)


def usage_delta(before, after, elapsed):
    result = {key: max(0, after[key]-before[key]) for key in
              ('user_seconds', 'system_seconds', 'storage_read_bytes', 'storage_write_bytes')}
    result['cpu_seconds'] = result['user_seconds']+result['system_seconds']
    result['mean_cpu_cores'] = result['cpu_seconds']/elapsed if elapsed else None
    return result


def tree_memory(pid):
    """RSS summed over live descendants; shared pages can be counted repeatedly."""
    pending = [pid]
    seen = set()
    rss = 0
    processes = 0
    page_size = os.sysconf('SC_PAGE_SIZE')
    while pending:
        current = pending.pop()
        if current in seen:
            continue
        seen.add(current)
        try:
            fields = Path(f'/proc/{current}/statm').read_text().split()
            rss += int(fields[1])*page_size
            processes += 1
            pending.extend(int(x) for x in Path(f'/proc/{current}/task/{current}/children').read_text().split())
        except (OSError, ValueError, IndexError):
            continue  # Processes may exit between /proc reads.
    return rss, processes


class ResourceMonitor:
    def __init__(self, manifest, interval=1.0):
        self.manifest = manifest
        self.interval = interval
        self.before = usage_snapshot()
        self.started = time.monotonic()
        self.stages = {}
        self.stopped = threading.Event()
        self.thread = threading.Thread(target=self._watch, daemon=True)
        self.sample()
        self.thread.start()

    def sample(self):
        rss, processes = tree_memory(os.getpid())
        name = self.manifest.get('stage', 'setup')
        entry = self.stages.setdefault(name, dict(samples=0, peak_tree_rss_bytes=0, peak_live_processes=0))
        entry['samples'] += 1
        entry['peak_tree_rss_bytes'] = max(entry['peak_tree_rss_bytes'], rss)
        entry['peak_live_processes'] = max(entry['peak_live_processes'], processes)

    def _watch(self):
        while not self.stopped.wait(self.interval):
            self.sample()

    def finish(self):
        self.stopped.set()
        self.thread.join()
        self.sample()
        after = usage_snapshot()
        return dict(schema='asmsv-resources-v1', sample_interval_seconds=self.interval,
                    total=usage_delta(self.before, after, time.monotonic()-self.started),
                    main_lifetime_peak_rss_kib=after['main_lifetime_peak_rss_kib'],
                    reaped_child_lifetime_peak_rss_kib=after['reaped_child_lifetime_peak_rss_kib'],
                    sampled_stages=self.stages,
                    peak_tree_rss_bytes=max((s['peak_tree_rss_bytes'] for s in self.stages.values()), default=0),
                    notes=['CPU includes this controller and terminated/reaped children, including sort and caller workers.',
                           'Storage IO is Linux rusage block IO; cached reads need not cause storage IO.',
                           'Tree RSS is sampled, sums shared pages repeatedly, and can miss short peaks; it is not PSS.',
                           'Worker task wall times can overlap and must not be added to controller wall times.'])
