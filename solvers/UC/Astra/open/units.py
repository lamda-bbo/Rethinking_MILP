"""Decode the hourly generator blocks, including their initial conditions."""
import numpy as np
from problem import log


class Units:
    def __init__(self, P):
        # Locate commitment transitions by the negative start coefficient
        # in a row containing a status. This distinguishes them from the
        # equalities linking a start to the startup categories.
        R = P.j['R']
        M = P.M[R, :P.nuc]
        def flat(A):
            return A.sum(axis=1).A.ravel()

        starts = flat(M[:, P.y.ravel()] < 0)
        ucoef = flat(M[:, P.u.ravel()])
        transition = (starts > 0) & (flat(M[:, P.u.ravel()] != 0) > 0)
        s = np.flatnonzero(transition).reshape(P.u.shape)
        self.on = P.lower[R[s[:, 0]]]

        # Each transition is followed by min up, min down, the production
        # equality, the available capacity limit and (except at the end)
        # the shutdown limit. Work with generation above minimum.
        self.ut = np.diff(M.indptr)[s[:, -1]+1] - 1
        self.dt = np.diff(M.indptr)[s[:, -1]+2] - 1
        self.pmin = -ucoef[s+3]
        self.pmax = -ucoef[s+4]
        self.w = self.pmax - self.pmin
        self.su = self.w - flat(M[:, P.y.ravel()])[s+4]
        self.sd = self.w.copy()
        self.sd[:, :-1] -= flat(M[:, P.z.ravel()])[s[:, :-1]+5]

        ramp = s[:, 1:] + 6
        ramp[:, -1] -= 1
        self.ru = P.upper[R[ramp]]
        self.rd = P.upper[R[ramp+1]]
        self.ru0 = np.where(self.on, P.upper[R[s[:, 0]+6]], np.inf)
        self.rd0 = np.where(self.on, P.upper[R[s[:, 0]+7]], np.inf)
        self.ub = P.ub.copy()

        # A shutdown constraint that would put generation below minimum
        # precludes a shutdown at that time.
        self.ub[P.z[:, 1:][self.sd[:, :-1] < -1e-7]] = 0
        off = (self.pmax.max(axis=1) < 1e-8) & (self.on == 0)
        self.ub[P.y[off]] = 0
        self.ub[P.z[off]] = 0
        self.lock = (self.ub[P.z[:, 1:]].max(axis=1) == 0) & (
            (self.on == 0) | (self.ub[P.z[:, 0]] == 0))

        def aux_indices(key):
            cols = P.i.get(key, [])
            if not len(cols):
                return np.full((*P.u.shape, 1), -1)
            g, t, j = np.asarray([P.names[n][1:].split('_') for n in cols], int).T
            ids = np.full((*P.u.shape, j.max()+1), -1)
            ids[g, t, j] = cols
            return ids
        self.kind = aux_indices('k')
        raw = aux_indices('x')
        price = np.where(raw >= 0, P.c[raw], np.inf)
        order = price.argsort(axis=2, kind='stable')
        self.xind = np.take_along_axis(raw, order, axis=2)
        log('units', self.lock.sum(), 'cannot shut down,', off.sum(), 'zero capacity')
