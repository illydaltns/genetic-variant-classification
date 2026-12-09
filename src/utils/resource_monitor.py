"""Periodic resource sampling and atomic, strict JSON checkpoints."""
import json
import math
import os
import platform
import shutil
import sys
import tempfile
import threading
import time
from importlib.metadata import version
from pathlib import Path

import psutil


def json_value(value):
    if isinstance(value, dict):
        return {str(k): json_value(v) for k,v in value.items()}
    if isinstance(value, (tuple,list)):
        return [json_value(v) for v in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if type(value).__module__.split('.')[0]=='numpy':
        return json_value(value.tolist())
    if isinstance(value, Path):
        return str(value)
    return value


def atomic_json(path, payload):
    path=Path(path)
    encoded=json.dumps(json_value(payload),ensure_ascii=False,allow_nan=False,indent=2)
    temp=None
    try:
        with tempfile.NamedTemporaryFile(mode='w',encoding='utf-8',dir=path.parent,
                                         prefix=path.name+'.',suffix='.tmp',delete=False) as stream:
            temp=Path(stream.name)
            stream.write(encoded)
            stream.flush()
            os.fsync(stream.fileno())
        temp.replace(path)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


class ResourceMonitor:
    def __init__(self, checkpoint=None):
        self.checkpoint=checkpoint

    def __enter__(self):
        self.start=time.perf_counter()
        self.stop=threading.Event()
        self.process=psutil.Process()
        self.initial=psutil.virtual_memory()
        self.peak_rss=0
        self.min_available=self.initial.available
        self.checkpoint_error=None
        self.thread=threading.Thread(target=self.sample,daemon=True)
        self.thread.start()
        return self

    def snapshot(self):
        return dict(runtime_seconds=round(time.perf_counter()-self.start,2),
                    peak_sampled_rss_bytes=self.peak_rss,min_available_ram_bytes=self.min_available,
                    initial_available_ram_bytes=self.initial.available,physical_ram_bytes=self.initial.total)

    def save(self, status):
        if self.checkpoint is not None:
            try:
                atomic_json(self.checkpoint,dict(self.snapshot(),status=status,
                        memory_method='1 s sampled concurrent parent + recursive children RSS'))
            except OSError as exc:
                self.checkpoint_error=type(exc).__name__

    def sample(self):
        last=0
        while True:
            rss=0
            for child in [self.process,*self.process.children(recursive=True)]:
                try:
                    rss+=child.memory_info().rss
                except (psutil.NoSuchProcess,psutil.AccessDenied):
                    pass
            self.peak_rss=max(self.peak_rss,rss)
            self.min_available=min(self.min_available,psutil.virtual_memory().available)
            if time.monotonic()-last>=10:
                self.save('running')
                last=time.monotonic()
            if self.stop.wait(1):
                break

    def __exit__(self, exc_type, *_):
        self.stop.set()
        self.thread.join()
        self.save('failed' if exc_type else 'complete')

    def results(self, root):
        return dict(self.snapshot(),free_disk_bytes=shutil.disk_usage(root).free,
                    logical_cpu_count=psutil.cpu_count(),cpu=platform.processor() or platform.machine(),
                    os=platform.platform(),python=sys.version,checkpoint_error=self.checkpoint_error,
                    packages={name:version(name) for name in
                              'pandas numpy matplotlib seaborn pyarrow duckdb psutil jupyter ipykernel'.split()})

