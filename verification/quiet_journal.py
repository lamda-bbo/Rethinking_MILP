"""Uncompressed incumbent records. Only the solver process writes during optimization."""
from array import array
import json
import math
import os
from pathlib import Path
from struct import Struct
import sys
import time

# marker, event type (0 callback, 1 final), dimension, time since read began, reported cost
HEADER = Struct('<4sB3xIdd')


def save(path, obj):
    tmp = path.with_suffix(path.suffix + '.part')
    tmp.write_text(json.dumps(obj, allow_nan=False, separators=(',', ':')))
    tmp.replace(path)


class Journal:
    def __init__(self, folder, n, start, limit):
        if sys.byteorder != 'little' or array('d').itemsize != 8:
            raise ValueError('little-endian binary64 required')
        self.n = n
        self.start = start
        self.limit = limit
        self.best = math.inf
        self.count = 0
        self.calls = 0
        self.callback_seconds = 0.0
        self.errors = []
        self.file = (Path(folder)/'improvements.bin').open('xb', buffering=0)

    def capture(self, at, cost, get_values, final=False):
        """No vector retrieval on an unchanged objective. The caller serializes callback invocations."""
        elapsed = at - self.start
        if not math.isfinite(cost) or cost >= self.best or (elapsed > self.limit and not final):
            return
        values = get_values()
        if hasattr(values, 'dtype'):
            buf = memoryview(values.astype('<f8', copy=False)).cast('B')
        else:
            buf = memoryview(array('d', values)).cast('B')
        if buf.nbytes != self.n * 8:
            raise RuntimeError('bad candidate length')
        header = HEADER.pack(b'MOI1', int(final), self.n, elapsed, cost)
        if os.writev(self.file.fileno(), (header, buf)) != len(header) + buf.nbytes:
            raise IOError('short write')
        self.best = cost
        self.count += 1

    def end(self, names, returned, status, bound, **extra):
        self.file.close()
        if self.errors:
            raise RuntimeError('candidate observer failed') from self.errors[0]
        if len(names) != self.n or len(set(names)) != len(names):
            raise ValueError('invalid column order')
        save(Path(self.file.name).parent/'columns.json', names)
        return dict(terminal=status, elapsed=returned-self.start,
                    callbacks=self.calls, callback_s=self.callback_seconds, improvements=self.count,
                    bound=bound if bound is not None and math.isfinite(bound) and abs(bound)<1e19 else None,
                    **extra)


def entries(path, n, allow_incomplete=False):
    """Yield only fully written records. Detect a partially written tail if the native worker was stopped."""
    last, previous = math.inf, -1.0
    with Path(path).open('rb') as stream:
        while True:
            pos = stream.tell()
            header = stream.read(HEADER.size)
            if not header or (allow_incomplete and len(header) < HEADER.size):
                return
            magic, final, length, t, cost = HEADER.unpack(header)
            if (magic != b'MOI1' or final not in (0,1) or length != n or
                    not math.isfinite(cost) or not cost < last or not math.isfinite(t) or t < 0 or t < previous):
                raise ValueError('corrupt or non-monotone journal')
            raw = stream.read(n*8)
            if len(raw) != n*8:
                if allow_incomplete:
                    return
                raise ValueError('truncated candidate')
            last, previous = cost, t
            yield pos, final, t, cost, raw


if __name__ == '__main__':
    folder, idx = Path(sys.argv[1]), int(sys.argv[2])
    cols = json.loads((folder/'columns.json').read_bytes())
    with (folder/'verdicts.jsonl').open() as inp:
        meta = next(json.loads(line) for i,line in enumerate(inp) if i==idx)
    with (folder/'improvements.bin').open('rb') as inp:
        inp.seek(meta['offset']+HEADER.size)
        raw = inp.read(len(cols)*8)
    import hashlib
    if hashlib.sha256(raw).hexdigest()!=meta['sha256']:
        raise ValueError('vector hash')
    v = array('d')
    v.frombytes(raw)
    if sys.byteorder != 'little':
        v.byteswap()
    print(json.dumps({k:x for k,x in zip(cols,v,strict=True) if x},allow_nan=False))
