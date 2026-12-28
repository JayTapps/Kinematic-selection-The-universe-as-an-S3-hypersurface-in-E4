"""The supernova half of P12: DESI DR2 BAO + CMB with each of four supernova samples.

Needs the public data (about 55 MB, not in this bundle):
    git clone --depth 1 https://github.com/CobayaSampler/sn_data
    python3 -I p12_supernovae.py /path/to/sn_data
Without the path it says so and stops. Its output for the paper is SUPERNOVA_LOG.txt.

For each sample, and for the CMB as measured (s = 0) and with the single offset removed (s = 2.6): the gain over flat LCDM of
free (w0, wa), of (w0, wa) with w >= -1 throughout, of a canonical scalar with an exponential potential, and of free curvature; and the
closed side's Delta chi^2 = 4 edge. Union3 is the 22-bin release, Pantheon+ is cut at z > 0.01, DESY5 is the release DESI DR2 used,
Dovekie is DES's recalibration of it. The absolute magnitude is marginalised.
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p12_checks import fit, fit_nophantom, shifted, sig, scalar_table, MU  # noqa: E402


class SN:
    def __init__(self, z, zh, mu, ic):
        self.z, self.zh, self.mu, self.ic = z, zh, mu, ic
        self.o, self.S = ic.sum(1), ic.sum()

    def chi2(self, d):
        r = 5 * np.log10((1 + self.zh) * d.DM(self.z)) - self.mu
        return float(r @ (self.ic @ r) - (self.o @ r)**2 / self.S)


def cov(path, n, skip=0):
    c = np.loadtxt(path, skiprows=skip).ravel()
    return (c[1:] if len(c) == n * n + 1 else c).reshape(n, n)


def load(D):
    out = {}
    t = np.genfromtxt(f'{D}/Union3/lcparam_full.txt')
    out['Union3'] = SN(t[:, 1], t[:, 2], t[:, 4], np.linalg.inv(cov(f'{D}/Union3/mag_covmat.txt', len(t))))
    L = [x.split() for x in open(f'{D}/PantheonPlus/Pantheon+SH0ES.dat')]
    z, zh, m = (np.array([float(r[L[0].index(k)]) for r in L[1:]]) for k in ('zHD', 'zHEL', 'm_b_corr'))
    k = z > .01
    out['Pantheon+'] = SN(z[k], zh[k], m[k], np.linalg.inv(cov(f'{D}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov', len(z), 1)[np.ix_(k, k)]))
    t = np.genfromtxt(f'{D}/DESY5/DES-SN5YR_HD.csv', delimiter=',', skip_header=1)
    out['DES-SN5YR'] = SN(t[:, 3], t[:, 4], t[:, 5], np.linalg.inv(cov(f'{D}/DESY5/covsys_000.txt', len(t)) + np.diag(t[:, 6]**2)))
    t = np.genfromtxt(f'{D}/DES-Dovekie/DES-Dovekie_HD.csv', delimiter=',', skip_header=1)
    f = np.load(f'{D}/DES-Dovekie/covtot_inv_000.npz', allow_pickle=False)
    v = max((f[q] for q in f.files), key=np.size)
    M = np.zeros((len(t), len(t)))
    M[np.triu_indices(len(t))] = v
    out['DES-Dovekie'] = SN(t[:, 2], t[:, 3], t[:, 4], M + M.T - np.diag(np.diag(M)))
    return out


def main():
    if len(sys.argv) < 2:
        print("SKIPPED: give the path of the public supernova data (see the docstring); the paper's run is SUPERNOVA_LOG.txt")
        return 0
    for name, s in load(sys.argv[1]).items():
        for sh in (0, 2.6):
            m = shifted(sh)
            a = fit(sn=s, mu=m)
            w = min((fit(('w0', 'wa'), x, sn=s, mu=m) for x in ((-.8, -.6), (-.7, -.9))), key=lambda t: t[1])
            n = fit_nophantom(s, m)
            q = min((fit(('lam',), (x,), sn=s, mu=m) for x in (.6, .8)), key=lambda t: t[1])
            o = fit(('Ok',), (.001,), sn=s, mu=m)
            Om = (a[0]['obc'] + .06 / 93.14) / a[0]['h']**2
            e = brentq(lambda x: fit(fixed=dict(Ok=x), sn=s, mu=m)[1] - fit(fixed=dict(Ok=-1e-9), sn=s, mu=m)[1] - 4, -.006, -1e-5, xtol=1e-5)
            print(f"{name:12s} N={len(s.z):4d} s={sh}: LCDM chi2 {a[1]:.1f}; w0wa ({w[0]['w0']:.3f}, {w[0]['wa']:.2f}) gain {a[1]-w[1]:.2f} "
                  f"({sig(a[1]-w[1],2):.2f} sigma); w>=-1 gain {a[1]-n[0]:.2f}, w0 = {n[1]:.3f}; scalar lambda = {q[0]['lam']:.2f} gain {a[1]-q[1]:.2f}, "
                  f"w0 = {scalar_table(round(q[0]['lam'],3), round(Om,3))[2]:.3f}; Omega_k = {o[0]['Ok']:.5f} gain {a[1]-o[1]:.2f}; closed edge {e:.5f}", flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
