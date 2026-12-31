"""Security-constrained unit commitment solver for the hourly MPS format."""
import json
import os
import sys
import time

import numpy as np

from problem import Instance, Network, initial, log
from units import Units
from paths import Paths
from master import Master
from optimize import Search


class Output:
    """Maintain a checked incumbent in the original MPS coordinates."""

    def __init__(self, instance, network, path):
        self.P = instance
        self.net = network
        self.path = path
        self.cost = np.inf
        self.best = None

    def submit(self, candidate):
        if candidate is None:
            return False
        P = self.P
        x = candidate.copy()
        integer = P.integer != 0
        x[integer] = np.rint(x[integer])
        np.clip(x, P.lb, P.ub, out=x)

        # Always reconstruct flows and price all overloads, including
        # contingencies that never entered the optimization model.
        self.net.evaluate(x)
        if not np.isfinite(x).all():
            return False
        cost = P.c @ x
        activity = P.M @ x
        error = max(np.max(activity-P.upper), np.max(P.lower-activity),
                    np.max(x-P.ub), np.max(P.lb-x),
                    np.max(np.abs(x[integer]-np.rint(x[integer]))))
        log(f"candidate {cost:.4f}, max residual {error:.3g}, "
            f"shed {x[P.d].sum():.5f}, overload {x[P.o].sum():.5f}")
        if not (error < 7e-7 and cost < self.cost):
            return False

        tmp = self.path + '.tmp'
        values = {P.names[j]: float(x[j]) for j in np.flatnonzero(x)}
        with open(tmp, 'w') as stream:
            json.dump(values, stream, allow_nan=False, separators=(',', ':'))
        if os.path.getsize(tmp) >= 32 * 1024 * 1024:
            os.unlink(tmp)
            return False
        os.replace(tmp, self.path)
        self.cost = cost
        self.best = x
        log('saved', len(values), 'nonzero')
        return True


def main():
    deadline = float(os.environ.get('MEB_CASE_DEADLINE', time.monotonic()+1200))
    instance = Instance(sys.argv[1])
    network = Network(instance)
    output = Output(instance, network, sys.argv[2])
    output.submit(initial(instance, network))

    units = Units(instance)
    paths = Paths(instance, units)
    master = Master(instance, units, paths, network)
    Search(master, output, deadline).run()


if __name__ == '__main__':
    main()
