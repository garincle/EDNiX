"""fig4_residual_phylo.py -- is the Fig. 4d phylogenetic gradient carried by the shared (common) profile or
by the species-specific residuals?  Read-only; same objects as Fig. 4d (selection_validation.run_vectors).

For all runs / selected runs / 200 random draws of as many runs per dataset (seed as Fig. 4d), species
mean of the dataset group profiles, 7 species, exact permutation of the species labels (7! = 5040):
  M_raw      Spearman Mantel, 1 - r of the raw profiles vs MRCA age            (= Fig. 4d, check)
  M_res      same on the residuals, common profile = median of ALL species       (= Fig. 4 tables)
  M_resLOSO  same, residual of each species against the common profile of the OTHER species
             (removes the artefact of subtracting a component the species itself helped estimate)
  M_align    Mantel on |a_i - a_j|, a = r of the species profile with its LOSO common profile:
             is the gradient in HOW MUCH each species follows the shared pattern?
  K_raw, K_resLOSO   multivariate Blomberg K (K_mult, Adams 2014 Syst Biol 63:685), Brownian
             covariance of the time tree; P = tip permutation (exact)
    python fig4_residual_phylo.py [OUTPUT_ROOT ...]      (default: reference 80 % and _inv50)
Output: printed + ~/ednix_release_v4/fig4_residual_phylo.txt
"""
import itertools
import os
import sys

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

N_DRAWS, SEED = 200, 0
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


def _z(v):
    v = np.asarray(v, float)
    return (v - np.nanmean(v)) / np.nanstd(v)


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


def species_means(groups, sp_of_ds, sps):
    return np.vstack([np.nanmean([groups[d] for d in groups if sp_of_ds[d] == s], axis=0) for s in sps])


def common(groups, sp_of_ds, species):
    return _z(np.nanmedian([np.nanmedian([groups[d] for d in groups if sp_of_ds[d] == s], axis=0)
                            for s in species], axis=0))


def resid(g, C):
    ok = np.isfinite(g) & np.isfinite(C)
    return g - np.cov(g[ok], C[ok])[0, 1] / np.var(C[ok], ddof=1) * C


def measures(groups, sp_of_ds, sps):
    """Species x values matrices: raw, residual (global common), residual (LOSO common), alignment."""
    Cg = common(groups, sp_of_ds, sps)
    res = {d: resid(g, Cg) for d, g in groups.items()}
    loso, align = {}, {}
    for s in sps:
        Cs = common(groups, sp_of_ds, [t for t in sps if t != s])
        for d in groups:
            if sp_of_ds[d] == s:
                loso[d] = resid(groups[d], Cs)
        align[s] = _corr(species_means({d: g for d, g in groups.items() if sp_of_ds[d] == s},
                                       sp_of_ds, [s])[0], Cs)
    return dict(raw=species_means(groups, sp_of_ds, sps), res=species_means(res, sp_of_ds, sps),
                resLOSO=species_means(loso, sp_of_ds, sps), align=np.array([align[s] for s in sps]))


def dist_corr(Y):
    n = len(Y)
    D = np.zeros((n, n))
    for i, j in itertools.combinations(range(n), 2):
        D[i, j] = D[j, i] = 1.0 - _corr(Y[i], Y[j])
    return D


class Tests:
    """Exact permutation machinery for a fixed species set."""

    def __init__(self, Dp, Cphy):
        self.n = len(Dp)
        self.iu = np.triu_indices(self.n, 1)
        self.rp = stats.rankdata(Dp[self.iu])
        self.perms = [list(p) for p in itertools.permutations(range(self.n))]
        self.C = Cphy
        self.Ci = np.linalg.inv(Cphy)
        one = np.ones(self.n)
        self.k_exp = (np.trace(Cphy) - self.n / (one @ self.Ci @ one)) / (self.n - 1)

    def mantel(self, D, with_p=True):
        def rho(p):
            return float(np.corrcoef(stats.rankdata(D[np.ix_(p, p)][self.iu]), self.rp)[0, 1])
        obs = rho(list(range(self.n)))
        if not with_p:
            return obs, None
        null = np.array([rho(p) for p in self.perms])
        return obs, float(np.mean(null >= obs - 1e-12))

    def kmult(self, Y, with_p=True):
        """K_mult (Adams 2014): (MSE0 / MSE) / expected ratio under Brownian motion."""
        Y = np.where(np.isfinite(Y), Y, 0.0)
        one = np.ones(self.n)

        def k(Yp):
            a = (one @ self.Ci @ Yp) / (one @ self.Ci @ one)
            E = Yp - np.outer(one, a)
            return (np.trace(E.T @ E) / np.trace(E.T @ self.Ci @ E)) / self.k_exp
        obs = k(Y)
        if not with_p:
            return obs, None
        null = np.array([k(Y[p]) for p in self.perms])
        return obs, float(np.mean(null >= obs - 1e-12))

    def all(self, M, with_p=True):
        a = M['align']
        Da = np.abs(a[:, None] - a[None, :])
        return dict(M_raw=self.mantel(dist_corr(M['raw']), with_p),
                    M_res=self.mantel(dist_corr(M['res']), with_p),
                    M_resLOSO=self.mantel(dist_corr(M['resLOSO']), with_p),
                    M_align=self.mantel(Da, with_p),
                    K_raw=self.kmult(M['raw'], with_p),
                    K_resLOSO=self.kmult(M['resLOSO'], with_p))


def analyse(vecs, ds, selected, sp_of_ds, labels, Dp, Cphy, sps, title):
    from Paper.analysis import fig4_species_structure as ss
    T = Tests(Dp, Cphy)
    sets = np.unique(ds)
    idx_all = {d: np.flatnonzero(ds == d) for d in sets}
    idx_sel = {d: np.flatnonzero((ds == d) & selected) for d in sets}
    res = {'all runs': T.all(measures(ss.group_profiles(vecs, ds, idx_all), sp_of_ds, sps)),
           'selected': T.all(measures(ss.group_profiles(vecs, ds, idx_sel), sp_of_ds, sps))}
    rng = np.random.default_rng(SEED + 2)
    draws = [T.all(measures(ss.group_profiles(vecs, ds, {
        d: rng.choice(idx_all[d], len(idx_sel[d]), replace=False) for d in sets}), sp_of_ds, sps),
        with_p=False) for _ in range(N_DRAWS)]
    say(f'\n=== {title}\n  species: {", ".join(sps)}; {vecs.shape[1]} values; '
        f'{int(selected.sum())} selected / {len(selected)} runs')
    say(f'  {"measure":<11}{"all runs (P)":>18}{"selected (P)":>18}{"random med [95th]":>22}{"sel vs rand P":>15}')
    for k in res['selected']:
        rr = np.array([d_[k][0] for d_ in draws])
        s, a = res['selected'][k], res['all runs'][k]
        pv = (1 + np.sum(rr >= s[0] - 1e-12)) / (N_DRAWS + 1)
        say(f'  {k:<11}{a[0]:>+9.3f} ({a[1]:.3f}){s[0]:>+11.3f} ({s[1]:.3f})'
            f'{np.median(rr):>+12.3f} [{np.percentile(rr, 95):+.3f}]{pv:>13.3f}')
    a = measures(ss.group_profiles(vecs, ds, idx_sel), sp_of_ds, sps)['align']
    say('  alignment with the LOSO common profile (selected): '
        + ', '.join(f'{s} {v:.2f}' for s, v in zip(sps, a)))


def main(roots):
    from Paper.analysis import paper_stats as pst
    from Paper.analysis.fmri_fingerprints import phylo
    from Paper.analysis.fmri_fingerprints import selection_validation as sv
    for root in roots:
        if not os.path.isdir(os.path.join(root, '07_state')):
            say(f'\n=== {root}: no 07_state, skipped')
            continue
        c = pst.Inputs(fmri_root=root).fmri()
        vecs, ds, selected, sp_of_ds, labels = sv.run_vectors(c)
        sps = phylo.order_species(sorted(set(sp_of_ds)))
        Dp, Cphy = phylo.phylo_matrices(sps)
        analyse(vecs, ds, selected, sp_of_ds, labels, Dp, Cphy, sps, os.path.basename(root))
    out = os.path.expanduser('~/ednix_release_v4/fig4_residual_phylo.txt')
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print(f'\n[saved] {out}')


if __name__ == '__main__':
    base = '/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20'
    main(sys.argv[1:] or [base, base + '_inv50'])
