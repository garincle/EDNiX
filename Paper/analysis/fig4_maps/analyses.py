"""Analyses of the new Figure 4 and its supplements, on one finished selection.

    ctx = Context(c)                    # run table, run maps, scores, bins
    ph  = phylogeny(ctx, n_draws)       # Fig. 4a + Supp: all runs / selected / random
    pr  = profiles(ctx, ph, pool)       # Fig. 4b, 4c: dataset profiles of the 3D maps
    nb  = noise_bins(ctx, ph, n_perm)   # Supp: K and identifiability per noise bin
    am  = amplitude(ctx, n_draws)       # harmonisation: seed-map regional means
    mx  = matrices(ctx, n_draws)        # harmonisation + phylogeny: correlation matrices

Every P value is either exact over the 7! species permutations (P_species) or a
size control: (1 + #null >= observed) / (n + 1) against random draws of as many runs
per dataset as selected (selected) or against random partitions of each dataset into
bins of the same sizes (noise bins). Seeds are fixed, the analysis is deterministic.
"""
import itertools
import os
import time

import numpy as np
import pandas as pd

from Paper.analysis.fig4_maps import data as fd
from Paper.analysis.fig4_maps import stats as fs

SEED = 0
PATTERN = ("K_raw", "K_resLOSO", "M_raw", "M_res", "M_resLOSO", "M_align")
AMPLITUDE = ("K_raw", "K_resSub", "K_resReg", "K_amp", "M_euc", "M_eucRes", "M_corr")


class Log:
    def __init__(self):
        self.lines = []

    def __call__(self, s=""):
        print(s, flush=True)
        self.lines.append(str(s))

    def text(self):
        return "\n".join(self.lines) + "\n"


class Context:
    """Everything the analyses share, built once from paper_stats.Inputs(...).fmri()."""

    def __init__(self, c, n_bins=5, log=None):
        from Paper.analysis.fmri_fingerprints import phylo
        from Statistics.Group_fMRI.run_selection import surfaces as srf
        self.c, self.log, self.B = c, log or Log(), int(n_bins)
        self.rt = rt = fd.RunTable(c)
        self.labels, self.sp_of_ds, self.sets = rt.labels, rt.sp_of_ds, rt.sets
        self.sps = phylo.order_species(sorted(set(rt.sp_of_ds)))
        self.Dp, self.Cphy = phylo.phylo_matrices(self.sps)
        self.T = fs.Tests(self.Dp, self.Cphy)
        self.maps = srf.map_paths_by_dataset(c["all_units_index"], c["map_index_final"])
        self.score, n_mask = fd.scores(c, rt)
        L = self.log
        L(f"  species ({len(self.sps)}): {', '.join(self.sps)}; {rt.vecs.shape[1]} profile values; "
          f"{int(rt.selected.sum())} selected / {len(rt.selected)} runs; noise score = r with the "
          f"round-{c.get('final_round', '?')} criterion on {n_mask}/{len(c['common'])} values")
        self.dm, self.mapkey, self.idx_all, self.idx_sel, self.ranked = {}, {}, {}, {}, {}
        t0 = time.time()
        for d in self.sets:
            lab = self.labels[d]
            if "all" not in self.maps.get(lab, {}):
                raise RuntimeError(f"{lab}: no all-runs group map in the selection state")
            dm = self.dm[d] = fd.DatasetMaps(c, lab, self.maps[lab]["all"])
            rows = rt.rows(d)
            m2v, miss, extra, amb = fd.pair_runs({i: rt.keys[i] for i in rows}, dm.paths)
            self.mapkey.update(m2v)
            have = np.array([i in m2v for i in rows])
            self.idx_all[d] = rows[have]
            self.idx_sel[d] = rows[have & rt.selected[rows]]
            n_sel = int(rt.selected[rows].sum())
            L(f"  {lab}: {len(dm.paths)} run maps, {len(rows)} run vectors, {len(m2v)} paired "
              f"({len(miss)} without map, {len(amb)} ambiguous, {len(extra)} maps without vector), "
              f"{len(self.idx_sel[d])}/{n_sel} selected paired; {len(dm.vox)} voxels "
              f"({dm.mask_src})")
            if len(self.idx_sel[d]) < n_sel or len(self.idx_sel[d]) < 2:
                raise RuntimeError(
                    f"{lab}: {n_sel - len(self.idx_sel[d])} of {n_sel} selected run(s) have no run "
                    f"map in {os.path.dirname(self.maps[lab]['all'])}/input_runs/. Keys -- run "
                    f"vectors: {[rt.keys[i] for i in miss[:3]]}; maps: {(extra or list(dm.paths))[:3]}")
            ok = self.idx_all[d][np.isfinite(self.score[self.idx_all[d]])]
            if len(ok) < 2 * self.B:
                raise RuntimeError(f"{lab}: {len(ok)} scored runs, fewer than 2 per bin (B = {self.B})")
            self.ranked[d] = ok[np.argsort(-self.score[ok], kind="stable")]   # closest first
        self.bins = {d: np.array_split(self.ranked[d], self.B) for d in self.sets}
        self.sizes = {d: [len(x) for x in self.bins[d]] for d in self.sets}
        L(f"  run maps indexed in {time.time() - t0:.0f} s")

    # profiles of groups of runs ------------------------------------------------------
    def keys_of(self, d, rows):
        return list(self.dm[d].paths) if rows is None else [self.mapkey[i] for i in rows]

    def prof3d(self, rows_by_ds):
        """{d: z-scored P80/P20 profile of the mean map of the rows}; rows None = every
        run map of input_runs/ (= the all-runs figure map)."""
        return {d: fs.z(self.dm[d].profile(self.keys_of(d, r))) for d, r in rows_by_ds.items()}

    def profvec(self, rows_by_ds):
        """Same runs, profile = z(mean of the per-run vectors) (former Fig. 4d)."""
        return {d: fs.z(np.nanmean(self.rt.vecs[r], axis=0)) for d, r in rows_by_ds.items()}

    def draw(self, rng):
        return {d: rng.choice(self.idx_all[d], len(self.idx_sel[d]), replace=False)
                for d in self.sets}

    def partition(self, rng):
        return {d: np.split(rng.permutation(self.ranked[d]), np.cumsum(self.sizes[d])[:-1])
                for d in self.sets}


def _stored(c, group, lab):
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    v = c["group_map_profiles"].get(group, {}).get(lab)
    if v is None:
        return None
    return fa._ordered_common_values(v[1] if isinstance(v, tuple) else v, c["common"],
                                     c["cfg"]["VALUE_COL"])


def _row(analysis, group, measure, value, p_species=np.nan, null=None, side="high"):
    r = dict(analysis=analysis, group=group, measure=measure, value=value, p_species=p_species)
    if null is not None and len(null):
        v = np.asarray(null, float)
        r.update(null_median=float(np.median(v)), null_p5=float(np.percentile(v, 5)),
                 null_p95=float(np.percentile(v, 95)),
                 p_size=fs.p_high(v, value) if side == "high" else fs.p_low(v, value),
                 p_size_side=side)
    return r


def _diagnose_stored(ctx, d, group, rows, a, b, ok):
    """Why the stored figure map of `group` differs from the mean of its runs: compare
    the runs in its input_runs/ with the runs of the selection, and name the values that
    differ. Only the stored map (surface figures) is concerned; the analyses rebuild
    every profile from the run maps."""
    L, lab = ctx.log, ctx.labels[d]
    path = ctx.maps.get(lab, {}).get(group)
    if path is None:
        L(f"      {lab} {group}: no stored map path")
        return
    try:
        stored = set(fd.input_runs(path))
    except FileNotFoundError as e:
        L(f"      {lab} {group}: {e}")
        return
    want = set(ctx.keys_of(d, rows))
    L(f"      {lab} {group}: {path} (modified {time.ctime(os.path.getmtime(path))})")
    L(f"      input_runs/ {len(stored)} runs, selection {len(want)} runs, common "
      f"{len(stored & want)}; only in map: {sorted(stored - want)[:5]}; only in selection: "
      f"{sorted(want - stored)[:5]}")
    names = np.array(ctx.c["common"], dtype=object)[ok]
    worst = np.argsort(-np.abs(a[ok] - b[ok]))[:3]
    L("      largest differences: " + ", ".join(
        f"{names[i]} {a[ok][i]:+.3f} vs {b[ok][i]:+.3f}" for i in worst))


# ── Fig. 4a: phylogenetic signal of the 3D maps ─────────────────────────────────────────
def phylogeny(ctx, n_draws=100):
    L, T, sp, sps = ctx.log, ctx.T, ctx.sp_of_ds, ctx.sps
    L("\n== phylogenetic signal of the 3D group maps (P80/P20, all runs / selected / random)")
    L("  check: profile rebuilt from the run maps vs stored profile of the figure map")
    for d in ctx.sets:
        lab = ctx.labels[d]
        for g, rows in (("all", None), ("kept_final", ctx.idx_sel[d])):
            a, b = ctx.dm[d].profile(ctx.keys_of(d, rows)), _stored(ctx.c, g, lab)
            if b is None:
                L(f"    {lab:<20}{g:<11} no stored profile")
                continue
            ok = np.isfinite(a) & np.isfinite(b)
            diff = np.abs(a[ok] - b[ok])
            L(f"    {lab:<20}{g:<11} r = {fs.corr(a, b):.4f}, max |diff| = {np.max(diff):.2e}")
            if np.max(diff) > 1e-3:
                _diagnose_stored(ctx, d, g, rows, a, b, ok)
    P_all = ctx.prof3d({d: None for d in ctx.sets})
    Cg, Cs = fs.commons(P_all, sp, sps)
    P_sel = ctx.prof3d(ctx.idx_sel)
    obs = {"all runs": T.pattern(fs.species_profiles(P_all, sp, sps, Cg, Cs), keep_null=True),
           "selected": T.pattern(fs.species_profiles(P_sel, sp, sps, Cg, Cs))}
    vec = {"all runs": T.pattern(fs.species_profiles(ctx.profvec(ctx.idx_all), sp, sps, Cg, Cs)),
           "selected": T.pattern(fs.species_profiles(ctx.profvec(ctx.idx_sel), sp, sps, Cg, Cs))}
    rng = np.random.default_rng(SEED + 2)
    draws, draws_vec, draw_profiles, t0 = [], [], [], time.time()
    for i in range(n_draws):
        pick = ctx.draw(rng)
        P = ctx.prof3d(pick)
        draw_profiles.append(P)
        draws.append(T.pattern(fs.species_profiles(P, sp, sps, Cg, Cs), with_p=False))
        draws_vec.append(T.pattern(fs.species_profiles(ctx.profvec(pick), sp, sps, Cg, Cs),
                                   with_p=False))
        if (i + 1) % 20 == 0:
            print(f"    draw {i + 1}/{n_draws} ({(time.time() - t0) / (i + 1):.1f} s each)", flush=True)
    rows = []
    L(f"\n  {'measure':<11}{'all runs (P)':>18}{'selected (P)':>18}{'random med [5-95]':>24}"
      f"{'sel vs rand P':>15}")
    for k in PATTERN:
        a, s = obs["all runs"][k], obs["selected"][k]
        rr = np.array([x[k][0] for x in draws])
        L(f"  {k:<11}{a[0]:>+9.3f} ({a[1]:.4f}){s[0]:>+11.3f} ({s[1]:.4f}){np.median(rr):>+10.3f} "
          f"[{np.percentile(rr, 5):+.3f}, {np.percentile(rr, 95):+.3f}]{fs.p_high(rr, s[0]):>11.3f}")
        rows.append(_row("3D maps", "all runs", k, a[0], a[1]))
        rows.append(_row("3D maps", "selected", k, s[0], s[1], rr))
        rv = np.array([x[k][0] for x in draws_vec])
        rows.append(_row("run-vector mean", "all runs", k, vec["all runs"][k][0], vec["all runs"][k][1]))
        rows.append(_row("run-vector mean", "selected", k, vec["selected"][k][0],
                         vec["selected"][k][1], rv))
    L("  (run-vector mean = the former Fig. 4d aggregate, same runs; in the table only)")
    return dict(P_all=P_all, P_sel=P_sel, Cg=Cg, Cs=Cs, obs=obs, draws=draws,
                draw_profiles=draw_profiles, table=pd.DataFrame(rows))


# ── Fig. 4b / 4c: dataset profiles and similarity ───────────────────────────────────────
def profiles(ctx, ph, pool="all"):
    """Dataset vectors for Fig. 4b (common + per-dataset radars) and 4c (similarity):
    z-scored P80/P20 profile of the all-runs (pool='all', default, as 4a) or selected
    (pool='selected') 3D map of every dataset, keyed by dataset label."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = ph["P_all"] if pool == "all" else ph["P_sel"]
    vecs = {ctx.labels[d]: P[d] for d in ctx.sets}
    sol = ctx.c["species_of_label"]
    dist = ff.dataset_distances(vecs, sol, ctx.c["divergence"], ctx.c["cfg"]["REFERENCE_SPECIES"])
    order = ff.order_labels(vecs, sol, ctx.c["divergence"])
    D = ff.distance_matrix(vecs, order)
    res = {ctx.labels[d]: fs.resid(P[d], ph["Cs"][ctx.sp_of_ds[d]]) for d in ctx.sets}
    D_res = ff.distance_matrix(res, order)
    Dsp = fs.dist_corr(fs.species_means(P, ctx.sp_of_ds, ctx.sps))
    Dsp_res = fs.dist_corr(fs.species_profiles(P, ctx.sp_of_ds, ctx.sps, ph["Cg"], ph["Cs"])["resLOSO"])
    ctx.log(f"\n== Fig. 4b/c dataset profiles from the {pool}-runs 3D maps")
    for r in dist.itertuples():
        ctx.log(f"  {r.label:<20}r with LOSO consensus {r.r_consensus:+.3f}")
    return dict(pool=pool, vecs=vecs, dist=dist, D=D, D_res=D_res, Dsp=Dsp, Dsp_res=Dsp_res)


# ── Supp: noise bins ────────────────────────────────────────────────────────────────────
def noise_bins(ctx, ph, n_perm=100):
    """K / Mantel and species identifiability of the mean maps of B bins of runs ranked
    by their r with the selection criterion (bin 1 = closest, holds the selected runs).
    Null: random partitions of every dataset into B bins of the same sizes (bin labels
    permuted within dataset): per-bin size control and the trend over bins."""
    L, T, sp, sps, B = ctx.log, ctx.T, ctx.sp_of_ds, ctx.sps, ctx.B
    Cg, Cs = ph["Cg"], ph["Cs"]
    L(f"\n== noise bins (B = {B}, {n_perm} random partitions; residuals vs the general "
      f"LOSO common profile of the all-runs maps)")
    for b in range(B):
        L(f"  bin {b + 1}: " + ", ".join(
            f"{ctx.labels[d]} {np.median(ctx.score[ctx.bins[d][b]]):+.2f} "
            f"({int(ctx.rt.selected[ctx.bins[d][b]].sum())} sel)" for d in ctx.sets))
    P_bins = [ctx.prof3d({d: ctx.bins[d][b] for d in ctx.sets}) for b in range(B)]
    obs = [T.pattern(fs.species_profiles(P, sp, sps, Cg, Cs)) for P in P_bins]
    ident = {"all": fs.identifiability(ph["P_all"], sp, sps, Cs),
             "selected": fs.identifiability(ph["P_sel"], sp, sps, Cs)}
    for b in range(B):
        ident[f"bin{b + 1}"] = fs.identifiability(P_bins[b], sp, sps, Cs)
    rng = np.random.default_rng(SEED + 5)
    null, null_ident, t0 = [], [], time.time()
    for p in range(n_perm):
        part = ctx.partition(rng)
        row = []
        for b in range(B):
            P = ctx.prof3d({d: part[d][b] for d in ctx.sets})
            row.append(T.pattern(fs.species_profiles(P, sp, sps, Cg, Cs), with_p=False))
            null_ident.append(fs.identifiability(P, sp, sps, Cs))
        null.append(row)
        if (p + 1) % 10 == 0:
            print(f"    partition {p + 1}/{n_perm} ({(time.time() - t0) / (p + 1):.0f} s each)",
                  flush=True)
    null_sel_ident = [fs.identifiability(P, sp, sps, Cs) for P in ph["draw_profiles"]]
    rows = []
    for k in PATTERN:
        ko = np.array([o[k][0] for o in obs])
        kn = np.array([[x[k][0] for x in part] for part in null])
        pool = kn.ravel()
        L(f"\n  {k} by bin: " + "  ".join(f"{b + 1}: {ko[b]:+.3f} (P {obs[b][k][1]:.3f}, size "
                                         f"{fs.p_high(pool, ko[b]):.2f})" for b in range(B)))
        for b in range(B):
            rows.append(_row("noise bins", f"bin{b + 1}", k, ko[b], obs[b][k][1], pool))
        rho, slope = fs.trend(ko)
        tn = np.array([fs.trend(r) for r in kn])
        for name, s, col in (("trend rho", rho, 0), ("trend slope", slope, 1)):
            p2 = float((1 + np.sum(np.abs(tn[:, col]) >= abs(s) - 1e-12)) / (n_perm + 1))
            L(f"  {name:<12}{s:+.3f}  P two-sided {p2:.3f}  P decrease {fs.p_low(tn[:, col], s):.3f}")
            rows.append(dict(analysis="noise bins", group=name, measure=k, value=s,
                             p_two_sided=p2, p_decrease=fs.p_low(tn[:, col], s)))
    for g, o in ident.items():
        nl = null_sel_ident if g == "selected" else null_ident if g.startswith("bin") else None
        for k in fs.IDENT_SCALARS:
            rows.append(_row("identifiability", g, k, o[k], np.nan,
                             None if nl is None else [z_[k] for z_ in nl]))
    L("\n  species identifiability (raw / residual): gap = r same species - r between species")
    for g, o in ident.items():
        L(f"  {g:<10}gap {o['gap_raw']:+.3f} / {o['gap_res']:+.3f}   sibling hits "
          f"{o['sibling_raw']}/{o['n_sibling']} / {o['sibling_res']}/{o['n_sibling']}")
    return dict(P_bins=P_bins, obs=obs, null=null, ident=ident, null_ident=null_ident,
                null_sel_ident=null_sel_ident, table=pd.DataFrame(rows))


# ── harmonisation: amplitude of the seed maps ───────────────────────────────────────────
def _groups_linear(ctx, X, all_rows):
    """Groups of the linear analyses: X {row: vector}; all_rows {d: matrix of every run}."""
    def G(idx):
        return {d: np.nanmean([X[i] for i in idx[d]], axis=0) for d in idx}
    groups = {"all": {d: np.nanmean(all_rows[d], axis=0) for d in ctx.sets}}
    return G, groups


def _amplitude_like(ctx, name, X, all_rows, idx_all, idx_sel, ranked, n_draws, seed):
    L, T, sp, sps, B = ctx.log, ctx.T, ctx.sp_of_ds, ctx.sps, ctx.B
    G, groups = _groups_linear(ctx, X, all_rows)
    bins = {d: np.array_split(ranked[d], B) for d in ctx.sets}
    sizes = {d: [len(x) for x in bins[d]] for d in ctx.sets}
    groups["selected"] = G(idx_sel)
    for b in range(B):
        groups[f"bin{b + 1}"] = G({d: bins[d][b] for d in ctx.sets})
    _, Cs = fs.commons(groups["all"], sp, sps, zscore=False)
    obs = {g: T.amplitude(Gg, sp, sps, Cs) for g, Gg in groups.items()}
    ratio = {g: fs.amp_ratio(Gg, sp) for g, Gg in groups.items()}
    rng = np.random.default_rng(seed)
    null_sel, null_bin, rat_sel, rat_bin, amp_rand = [], [], [], [], []
    for _ in range(n_draws):
        Gr = G({d: rng.choice(idx_all[d], len(idx_sel[d]), replace=False) for d in ctx.sets})
        null_sel.append(T.amplitude(Gr, sp, sps, Cs, with_p=False))
        rat_sel.append(fs.amp_ratio(Gr, sp))
        amp_rand.append({d: fs.rms(Gr[d]) for d in ctx.sets})
        part = {d: np.split(rng.permutation(ranked[d]), np.cumsum(sizes[d])[:-1]) for d in ctx.sets}
        Gb = G({d: part[d][rng.integers(B)] for d in ctx.sets})
        null_bin.append(T.amplitude(Gb, sp, sps, Cs, with_p=False))
        rat_bin.append(fs.amp_ratio(Gb, sp))
    rows = []
    for g in groups:
        nl = null_sel if g == "selected" else null_bin if g.startswith("bin") else None
        for k in AMPLITUDE:
            rows.append(_row(name, g, k, obs[g][k][0], obs[g][k][1],
                             None if nl is None else [z_[k][0] for z_ in nl]))
        rn = rat_sel if g == "selected" else rat_bin if g.startswith("bin") else None
        rows.append(_row(name, g, "amp_ratio_within_between", ratio[g], np.nan, rn, side="low"))
    amp = pd.DataFrame({g: {ctx.labels[d]: fs.rms(Gg[d]) for d in ctx.sets}
                        for g, Gg in groups.items()})
    rnd = np.array([[a[d] for d in ctx.sets] for a in amp_rand])
    amp["random_median"] = np.median(rnd, axis=0)
    amp["random_p5"] = np.percentile(rnd, 5, axis=0)
    amp["random_p95"] = np.percentile(rnd, 95, axis=0)
    amp["selected_over_random"] = amp["selected"] / amp["random_median"]
    amp.insert(0, "species", [sp[d] for d in ctx.sets])
    tab = pd.DataFrame(rows)
    L(f"\n  {'group':<10}" + "".join(f"{k:>17}" for k in AMPLITUDE) + f"{'amp ratio':>11}")
    for g in groups:
        L(f"  {g:<10}" + "".join(f"{obs[g][k][0]:>+9.3f} ({obs[g][k][1]:.3f})" for k in AMPLITUDE)
          + f"{ratio[g]:>11.2f}")
    L("  amplitude ratio within / between species (size null, P_low: lower = more species-like "
      "than random runs)")
    for g, rn in (("selected", rat_sel),) + tuple((f"bin{b + 1}", rat_bin) for b in range(B)):
        v = np.asarray(rn)
        L(f"    {g:<10}{ratio[g]:.2f}  null {np.median(v):.2f} [{np.percentile(v, 5):.2f}, "
          f"{np.percentile(v, 95):.2f}]  P_low {fs.p_low(v, ratio[g]):.3f}   (all runs {ratio['all']:.2f})")
    return dict(groups=groups, obs=obs, ratio=ratio, rat_sel=np.asarray(rat_sel),
                rat_bin=np.asarray(rat_bin), amp=amp, table=tab)


def amplitude(ctx, n_draws=1000):
    """Harmonisation on the seed maps: mean Fisher z of every homologous region of
    c['common'] (bilateral, group-mask voxels, NOT normalised); a group = mean of the
    run regional means (linear: = regional means of the group mean map)."""
    regions = fd.regions_of_common(ctx.c["common"])
    ctx.log(f"\n== amplitude of the seed maps ({len(regions)} homologous regions, mean Fisher z, "
            f"not normalised; {n_draws} null draws)")
    X, all_rows = {}, {}
    for d in ctx.sets:
        rm = ctx.dm[d].region_means(regions)
        all_rows[d] = np.vstack(list(rm.values()))
        for i in ctx.idx_all[d]:
            X[i] = rm[ctx.mapkey[i]]
    out = _amplitude_like(ctx, "amplitude seed maps", X, all_rows, ctx.idx_all, ctx.idx_sel,
                          ctx.ranked, n_draws, SEED + 13)
    out["regions"] = regions
    ctx.log("\n  amplitude (RMS of the regional mean z) per dataset")
    ctx.log(out["amp"].to_string(float_format=lambda x: f"{x:.3f}"))
    return out


def matrices(ctx, n_draws=1000):
    """Same as amplitude() on the region x region correlation matrices of the runs
    (nodes = the homologous regions, edges present in every dataset), runs paired with
    the seed runs so that 'selected' and the bins are those of the seed analysis."""
    L, rt = ctx.log, ctx.rt
    regions = fd.regions_of_common(ctx.c["common"])
    cb_of = {b["label"]: b for b in ctx.c["bids_configs"]}
    L(f"\n== correlation matrices ({len(regions)} homologous nodes, {n_draws} null draws)")
    raw, idx_all, idx_sel, ranked = {}, {}, {}, {}
    for d in ctx.sets:
        lab = ctx.labels[d]
        runs = fd.matrix_runs(ctx.c, cb_of[lab], regions, log=L)
        rows = rt.rows(d)
        m2v, miss, extra, _ = fd.pair_runs({i: rt.keys[i] for i in rows}, runs)
        for i, k in m2v.items():
            raw[i] = runs[k]
        idx_all[d] = np.array(sorted(m2v), int)
        idx_sel[d] = idx_all[d][rt.selected[idx_all[d]]]
        L(f"  {lab}: {len(runs)} run matrices, {len(m2v)}/{len(rows)} seed runs paired, "
          f"{len(idx_sel[d])}/{int(rt.selected[rows].sum())} selected paired")
        if len(idx_sel[d]) < 2:
            raise RuntimeError(f"{lab}: fewer than 2 selected runs have a matrix; keys e.g. seed "
                               f"{[rt.keys[i] for i in rows[:3]]}, matrix {list(runs)[:3]}")
        ok = idx_all[d][np.isfinite(ctx.score[idx_all[d]])]
        ranked[d] = ok[np.argsort(-ctx.score[ok], kind="stable")]
    edges = sorted(set.intersection(*[set(e for i in idx_all[d] for e in raw[i]) for d in ctx.sets]))
    X = {i: np.array([raw[i].get(e, np.nan) for e in edges]) for i in raw}
    full = np.all([np.isfinite(np.nanmean([X[i] for i in idx_all[d]], axis=0)) for d in ctx.sets],
                  axis=0)
    edges = [e for e, k in zip(edges, full) if k]
    X = {i: v[full] for i, v in X.items()}
    n_intra, n_hom = sum("|intra" in e for e in edges), sum("|homotopic" in e for e in edges)
    L(f"  {len(edges)} edges in every dataset ({n_intra} intra, {len(edges) - n_intra - n_hom} "
      f"inter, {n_hom} homotopic)")
    all_rows = {d: np.vstack([X[i] for i in idx_all[d]]) for d in ctx.sets}
    out = _amplitude_like(ctx, "correlation matrices", X, all_rows, idx_all, idx_sel, ranked,
                          n_draws, SEED + 17)
    out["edges"] = edges
    L("\n  amplitude (RMS of the edge Fisher z) per dataset")
    L(out["amp"].to_string(float_format=lambda x: f"{x:.3f}"))
    return out


# ── Fig. 4 b-e (2026-11-29): species fingerprints across datasets ───────────────────────
EPS_MYA = (1.0, 5.0, 10.0)


def dataset_leaf_k(ctx, ph, n_perm=9999, eps=EPS_MYA):
    """K_mult with the DATASETS as tips (polytomy of branches eps Mya per species):
    unlike the species-mean K, it is lowered by the disagreement of the datasets of a
    species, so a selection that makes them agree raises it. Raw z profiles and residuals
    vs the LOSO common profile; all runs / selected (P: dataset permutations, the residuals
    being recomputed for each permutation, see stats.sibling_test) and selected
    vs the random draws of phylogeny() (same runs per dataset; size control)."""
    L, sp = ctx.log, ctx.sp_of_ds
    ds_ = list(ctx.sets)
    sp_list = [sp[d] for d in ds_]
    C0 = {e: fs.dataset_cov(sp_list, ctx.sps, ctx.Cphy, e) for e in eps}

    def Y(P, kind):
        if kind == "raw":
            return np.vstack([P[d] for d in ds_])
        return np.vstack([fs.resid(P[d], ph["Cs"][sp[d]]) for d in ds_])

    def Yp(P, kind):
        """Rows of one tip permutation: dataset perm[i] on tip i (species sp_list[i]); its LOSO residual is
        recomputed with the species of the tip, as in sibling_test."""
        if kind == "raw":
            return Y(P, kind)

        def make(perm):
            lab = {ds_[j]: sp_list[i] for i, j in enumerate(perm)}
            R = fs.loso_residuals(P, ph["P_all"], lab, ctx.sps)
            return np.vstack([R[ds_[j]] for j in perm])
        return make

    rng = np.random.default_rng(SEED + 31)
    rows = []
    L(f"\n== K_mult with the datasets as tips ({len(ds_)} tips, polytomy per species, "
      f"branch eps Mya; {n_perm} tip permutations; size control = {len(ph['draws'])} random draws)")
    L(f"  {'profiles':<10}{'eps':>5}{'all runs (P)':>18}{'selected (P)':>18}"
      f"{'random med [5-95]':>24}{'sel vs rand P':>15}")
    out = {}
    for kind in ("raw", "resLOSO"):
        for e in eps:
            C = C0[e]
            ka, pa, _ = fs.kmult_perm(Yp(ph["P_all"], kind), C, n_perm, rng)
            ks, ps_, _ = fs.kmult_perm(Yp(ph["P_sel"], kind), C, n_perm, rng)
            kr = np.array([fs.kmult_cov(Y(P, kind), C) for P in ph["draw_profiles"]])
            p_size = fs.p_high(kr, ks) if len(kr) else np.nan
            out[(kind, e)] = dict(all=(ka, pa), selected=(ks, ps_), random=kr, p_size=p_size)
            med = (f"{np.median(kr):>+10.3f} [{np.percentile(kr, 5):+.3f}, "
                   f"{np.percentile(kr, 95):+.3f}]") if len(kr) else f"{'-':>24}"
            L(f"  {kind:<10}{e:>5g}{ka:>+9.3f} ({pa:.4f}){ks:>+11.3f} ({ps_:.4f}){med}"
              f"{p_size:>11.3f}")
            rows.append(_row("K dataset tips", "all runs", f"K_{kind}_eps{e:g}", ka, pa))
            rows.append(_row("K dataset tips", "selected", f"K_{kind}_eps{e:g}", ks, ps_,
                             kr if len(kr) else None))
    return dict(res=out, eps=tuple(eps), table=pd.DataFrame(rows))


def site_similarity(ctx, ph):
    """Fig. 4f/g: mean r between dataset profiles of the SAME species (other site) and between datasets of
    DIFFERENT species, for the all-runs, selected and random-run 3D-map profiles (ph['draw_profiles']: the same
    random draws as the phylogeny), raw profiles (f) and residuals after regression on the LOSO consensus of the
    dataset's species (g; fs.resid, as siblings()). Gap = same - between, the statistic of the sibling test."""
    sp_ds, Cs = ctx.sp_of_ds, ph["Cs"]

    def one(P, keep=None):
        out = {}
        for kind in ("raw", "res"):
            prof = P if kind == "raw" else {d: fs.resid(P[d], Cs[sp_ds[d]]) for d in P}
            same, betw, same_sp = [], [], []
            for a, b in itertools.combinations(sorted(prof), 2):
                (same if sp_ds[a] == sp_ds[b] else betw).append(fs.corr(prof[a], prof[b]))
                if sp_ds[a] == sp_ds[b]:
                    same_sp.append(sp_ds[a])
            out[kind] = (float(np.nanmean(same)), float(np.nanmean(betw)))
            if keep is not None:
                keep[kind] = (np.array(same), np.array(betw))
                keep[f"{kind}_species"] = same_sp          # species of each same-species pair (Fig. 4e colours)
        return out

    pairs = {"all runs": {}, "selected": {}}           # Fig. 4g dots: r of every dataset pair
    res = {"all runs": one(ph["P_all"], pairs["all runs"]), "selected": one(ph["P_sel"], pairs["selected"]),
           "pairs": pairs}
    draws = [one(P) for P in ph["draw_profiles"]]
    rows = []
    ctx.log(f"\n== site similarity (Fig. 4f/g): mean r same species / between species, {len(draws)} random draws")
    for kind in ("raw", "res"):
        rs = np.array([x[kind][0] for x in draws])
        rb = np.array([x[kind][1] for x in draws])
        gaps = rs - rb
        res[("random", kind)] = dict(same=rs, between=rb, gap=gaps)
        for g in ("all runs", "selected"):
            s_, b_ = res[g][kind]
            p = fs.p_high(gaps, s_ - b_) if g == "selected" else np.nan
            # erosion test (Clément 2026-12-04): does the selection, which pulls every dataset towards the
            # consensus of the other species, erase the species contrast? one-sided low P vs random runs of the
            # same size: small = selected gap below what random runs keep.
            p_ero = (1 + int(np.sum(gaps <= s_ - b_))) / (len(gaps) + 1) if g == "selected" else np.nan
            rows.append(dict(analysis="site similarity", group=g, measure=kind, r_same=s_, r_between=b_,
                             gap=s_ - b_, random_gap_median=float(np.median(gaps)),
                             random_gap_p5=float(np.percentile(gaps, 5)),
                             random_gap_p95=float(np.percentile(gaps, 95)), p_vs_random=p,
                             p_erosion_vs_random=p_ero))
            ctx.log(f"  {kind:<4}{g:<9} same {s_:+.3f}  between {b_:+.3f}  gap {s_ - b_:+.3f}"
                    + (f"  (random gap {np.median(gaps):+.3f} [{np.percentile(gaps, 5):+.3f}, "
                       f"{np.percentile(gaps, 95):+.3f}], P {p:.3f}, erosion P_low {p_ero:.3f})"
                       if g == "selected" else ""))
    res["table"] = pd.DataFrame(rows)
    return res


def siblings(ctx, ph, n_perm=9999):
    """Reproducibility across sites: sibling hits (datasets whose most similar other
    dataset is of their own species) and the gap r same species - r between species,
    of the all-runs and selected dataset profiles (raw and LOSO residual); null =
    species labels shuffled over the datasets (counts per species kept). For the residuals
    the LOSO common profiles are rebuilt and the residuals recomputed with the shuffled labels
    of every permutation (2026-12-22): the residuals of the true labels carry the subtraction of
    the same reference from the datasets of one species, which alone gives a positive gap."""
    L, sp_ds = ctx.log, ctx.sp_of_ds
    rng = np.random.default_rng(SEED + 41)
    rows, out = [], {}
    L(f"\n== reproducibility across sites: sibling test of the 3D-map dataset profiles "
      f"(null: species labels shuffled over datasets, {n_perm} permutations; residuals "
      f"recomputed with the shuffled labels)")
    for pool, P in (("all runs", ph["P_all"]), ("selected", ph["P_sel"])):
        for kind in ("raw", "res"):
            s = fs.sibling_test(P, sp_ds, n_perm, rng, resid_ref=None if kind == "raw" else ph["P_all"])
            out[(pool, kind)] = s
            L(f"  {pool:<9} {kind:<4} sibling hits {s['hits']}/{s['n_sibling']} (null median "
              f"{s['null_hits_median']:.0f}, P {s['p_hits']:.4f}); gap same - between "
              f"{s['gap']:+.3f} (null median {s['null_gap_median']:+.3f}, P {s['p_gap']:.4f})")
            rows.append(dict(analysis="sibling", group=pool, measure=f"hits_{kind}",
                             value=s["hits"], n=s["n_sibling"], p_perm=s["p_hits"]))
            rows.append(dict(analysis="sibling", group=pool, measure=f"gap_{kind}",
                             value=s["gap"], null_median=s["null_gap_median"], p_perm=s["p_gap"]))
    return dict(sibling=out, table=pd.DataFrame(rows))


# ── Fig. 4d left (2026-11-29): held-out split-half test of the run selection ────────────
def _loso_targets(vecs, ds, sp_of_ds, sets):
    """Per dataset: z(median over the OTHER species of the species medians of the
    dataset means of all runs) -- the LOSO target of the selection, on the given values."""
    means = {e: np.nanmean(vecs[ds == e], axis=0) for e in sets}
    spm = {s: np.nanmedian([means[e] for e in sets if sp_of_ds[e] == s], axis=0)
           for s in sorted(set(sp_of_ds[list(sets)]))}
    return {d: fs.z(np.nanmedian([spm[s] for s in spm if s != sp_of_ds[d]], axis=0))
            for d in sets}


def _heldout_measures(R, vb, rows, target):
    """Two measures of one group of runs, on the test values only:
    rel  = median run-to-run r inside the dataset (agreement of its runs; NOT the
           quantity the selection maximises);
    conv = r between the group profile z(mean of the runs) and the LOSO target."""
    sub = R[np.ix_(rows, rows)][np.triu_indices(len(rows), 1)]
    sub = sub[np.isfinite(sub)]
    rel = float(np.median(sub)) if len(sub) else np.nan
    conv = fs.corr(fs.z(np.nanmean(vb[rows], axis=0)), target)
    return rel, conv


def heldout_split(ctx, n_splits=50, n_draws=200):
    """Non-circular test of the run selection (simplified to one LOSO round).
    For each of n_splits random splits of the HOMOLOGOUS REGIONS into two halves
    (P80 and P20 of a region always stay together, so no region feeds both halves):
      - half A: every run is scored by its r with the LOSO target computed on A, and the
        n best runs of each dataset are kept (n = number of runs of the paper selection);
      - half B (never seen by the choice): rel and conv (see _heldout_measures) of the
        kept runs, and of n_draws random draws of n runs per dataset.
    Averaged over splits. Per dataset: selected vs the mean of the random draws
    (n improved, paired one-sided Wilcoxon over datasets). Over datasets: mean of the
    per-dataset values, selected vs the n_draws random draws (one-sided size control).
    Run vectors = the per-run P80/P20 vectors the selection uses (not the 3D maps)."""
    from scipy import stats as st
    from Paper.analysis.fig4_maps import data as fd_
    L, rt, sp = ctx.log, ctx.rt, ctx.sp_of_ds
    regs = fd_.regions_of_common(ctx.c["common"])
    reg_of_val = np.array([regs.index(str(x).rpartition("|")[0].lower().strip()
                                      or str(x).lower().strip()) for x in ctx.c["common"]])
    if len(reg_of_val) != rt.vecs.shape[1]:
        raise RuntimeError(f"{rt.vecs.shape[1]} run values but {len(reg_of_val)} common values")
    sets = list(ctx.sets)
    rows = {d: rt.rows(d) for d in sets}
    n_keep = {d: int(rt.selected[rows[d]].sum()) for d in sets}
    for d in sets:
        if n_keep[d] < 2 or n_keep[d] >= len(rows[d]):
            raise RuntimeError(f"{ctx.labels[d]}: {n_keep[d]} selected of {len(rows[d])} runs")
    rng = np.random.default_rng(SEED + 53)
    nreg = len(regs)
    sel = np.zeros((n_splits, len(sets), 2))
    rnd = np.zeros((n_splits, n_draws, len(sets), 2))
    allr = np.zeros((n_splits, len(sets), 2))
    t0 = time.time()
    for s in range(n_splits):
        perm = rng.permutation(nreg)
        ra = set(perm[: nreg // 2].tolist())
        a = np.flatnonzero([r in ra for r in reg_of_val])
        b = np.flatnonzero([r not in ra for r in reg_of_val])
        va, vb = rt.vecs[:, a], rt.vecs[:, b]
        ta = _loso_targets(va, rt.ds, sp, sets)
        tb = _loso_targets(vb, rt.ds, sp, sets)
        R = pd.DataFrame(vb.T).corr(min_periods=3).to_numpy()
        for j, d in enumerate(sets):
            idx = rows[d]
            sc = np.array([fs.corr(va[i], ta[d]) for i in idx])
            sc[~np.isfinite(sc)] = -np.inf
            keep = idx[np.argsort(-sc, kind="stable")[: n_keep[d]]]
            sel[s, j] = _heldout_measures(R, vb, keep, tb[d])
            allr[s, j] = _heldout_measures(R, vb, idx, tb[d])
            for k in range(n_draws):
                rnd[s, k, j] = _heldout_measures(R, vb, rng.choice(idx, n_keep[d], replace=False),
                                                 tb[d])
    sel_m, rnd_m, all_m = sel.mean(0), rnd.mean(0), allr.mean(0)    # (ds,2), (draws,ds,2)
    rnd_ds = rnd_m.mean(0)                                          # (ds,2) mean of draws
    out, rows_t = dict(n_splits=n_splits, n_draws=n_draws, n_regions=nreg,
                       n_keep={ctx.labels[d]: n_keep[d] for d in sets}), []
    L(f"\n== held-out split-half test of the selection ({n_splits} splits of the {nreg} regions, "
      f"P80+P20 together; one LOSO round on half A, measured on half B; {n_draws} random draws "
      f"of as many runs per dataset; {time.time() - t0:.0f} s)")
    for m, name in enumerate(("rel", "conv")):
        diff = sel_m[:, m] - rnd_ds[:, m]
        w = st.wilcoxon(diff, alternative="greater") if np.any(diff != 0) else None
        null = rnd_m[:, :, m].mean(1)
        obs = float(sel_m[:, m].mean())
        res = dict(selected=sel_m[:, m], random=rnd_ds[:, m], all=all_m[:, m],
                   n_improved=int((diff > 0).sum()), p_wilcoxon=float(w.pvalue) if w else np.nan,
                   mean_selected=obs, mean_random=float(np.median(null)), null=null,
                   p_size=fs.p_high(null, obs))
        out[name] = res
        L(f"  {name}: selected {obs:+.3f} vs random {res['mean_random']:+.3f} (mean over datasets; "
          f"P {res['p_size']:.4f}); {res['n_improved']}/{len(sets)} datasets improved "
          f"(Wilcoxon P {res['p_wilcoxon']:.4f})")
        rows_t.append(_row("heldout split-half", "selected", f"{name}_mean_over_datasets", obs,
                           null=null))
    L(f"  {'dataset':<22}{'n kept/runs':>12}{'rel all':>9}{'rand':>7}{'sel':>7}"
      f"{'conv all':>10}{'rand':>7}{'sel':>7}")
    per = []
    for j, d in enumerate(sets):
        lab = ctx.labels[d]
        L(f"  {lab:<22}{n_keep[d]:>5}/{len(rows[d]):<6}{all_m[j, 0]:>+9.3f}{rnd_ds[j, 0]:>+7.3f}"
          f"{sel_m[j, 0]:>+7.3f}{all_m[j, 1]:>+10.3f}{rnd_ds[j, 1]:>+7.3f}{sel_m[j, 1]:>+7.3f}")
        per.append(dict(dataset=lab, species=sp[d], n_selected=n_keep[d], n_runs=len(rows[d]),
                        rel_all=all_m[j, 0], rel_random=rnd_ds[j, 0], rel_selected=sel_m[j, 0],
                        conv_all=all_m[j, 1], conv_random=rnd_ds[j, 1],
                        conv_selected=sel_m[j, 1]))
    out["per_dataset"] = pd.DataFrame(per)
    out["table"] = pd.DataFrame(rows_t)
    # per dataset: the n_draws random draws (each averaged over the splits), columns rel, conv -- violins of Fig. 4e
    out["random_draws"] = {ctx.labels[d]: rnd_m[:, j, :].copy() for j, d in enumerate(sets)}
    return out


# ── Supp. Fig. 15 (Clément 2026-12-11): values used / not used by the selection ─────────
HALF_MEASURES = ("K_raw", "K_resLOSO", "r_same_raw", "r_between_raw", "gap_raw", "r_same_res",
                 "r_between_res", "gap_res", "sibling_raw", "sibling_res", "r_common")


def selection_value_split(c):
    """Profile values (P80/P20 of every common region, analysis space) used by the selection score
    (A: the INVARIANCE_VALUE most invariant across species) and not used (B). The invariance is the
    selection's own (consensus.compute_region_invariance: 1 - MAD across the SPECIES medians of the all-runs
    profiles, rescaled over the values), carried over by name to the analysis space (selection.py). Values
    without an invariance score (not in the selection space) belong to neither half.
    Returns (A, B, invariance): index arrays into c['common'] and the invariance of every value."""
    n = len(c["common"])
    inv = np.asarray(c.get("invariance") if c.get("invariance") is not None else np.full(n, np.nan), float)
    mask = c.get("region_mask")
    if mask is None or len(mask) != n or len(inv) != n:
        raise RuntimeError(f"no selection mask aligned to the {n} common values (region_mask / invariance)")
    mask = np.asarray(mask, bool)
    cand = np.isfinite(inv)
    A, B = np.flatnonzero(mask & cand), np.flatnonzero(~mask & cand)
    if len(A) < 3 or len(B) < 3:
        raise RuntimeError(f"{len(A)} selected / {len(B)} non-selected values: at least 3 of each are needed "
                           f"(INVARIANCE_VALUE = 1 selects every value)")
    return A, B, inv


def _half(ctx, P, H, commons=None, with_p=False):
    """Measures of the dataset profiles P {d: z profile} restricted to the values H (re-z-scored over H, so that
    both halves weigh the same): K_mult of the species means (raw, LOSO residual; exact P over the 7! species
    permutations when with_p), r same species / between species and their gap (raw, residual), sibling hits,
    r_common = mean r of every dataset with the LOSO common profile of its species (how much of the half is
    shared). commons = (Cg, Cs) on H; None = computed from P (the all-runs maps)."""
    sp, sps, T = ctx.sp_of_ds, ctx.sps, ctx.T
    Q = {d: fs.z(np.asarray(P[d], float)[H]) for d in P}
    Cg, Cs = commons if commons is not None else fs.commons(Q, sp, sps)
    M = fs.species_profiles(Q, sp, sps, Cg, Cs)
    kw = dict(with_p=with_p, keep_null=with_p)
    kr, kl = T.kmult(M["raw"], **kw), T.kmult(M["resLOSO"], **kw)
    idt = fs.identifiability(Q, sp, sps, Cs)
    m = {k: float(idt[k]) for k in fs.IDENT_SCALARS}
    m.update(K_raw=float(kr[0]), K_resLOSO=float(kl[0]),
             r_common=float(np.nanmean([fs.corr(Q[d], Cs[sp[d]]) for d in Q])))
    extra = dict(Q=Q, Cg=Cg, Cs=Cs, M=M, n_sibling=idt["n_sibling"])
    if with_p:
        extra.update(K_raw=kr, K_resLOSO=kl)
    return m, extra


def _p2(null, obs):
    """Two-sided P of obs in null: 2 x the smaller tail, (1 + #) / (n + 1), capped at 1."""
    return float(min(1.0, 2 * min(fs.p_high(null, obs), fs.p_low(null, obs))))


def value_halves(ctx, ph, n_random=1000):
    """Supp. Fig. 15: is the species identity carried by the values the selection does NOT use?
    A = values used by the selection score, B = the others (selection_value_split). For each half, on the
    all-runs 3D-map profiles (as Fig. 4; selected runs in the tables only, with the commons of the all runs):
    species fingerprints and common profile, dataset x dataset similarity (raw, LOSO residual), K_mult with its
    exact P, same / between species gap, sibling hits.
    Null: n_random random partitions of the same candidate values into |A| / |B| values (P80 and P20 of a
    region drawn independently, as the invariance mask): P of A and of B against halves of their own size, and
    of A - B against the random differences (two-sided). By construction A holds the values on which the
    species agree most (the mask is computed across species), so A < B on species measures is expected; the
    test is whether B carries more than a random half, not whether A carries less."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    L, c, sp = ctx.log, ctx.c, ctx.sp_of_ds
    start = len(L.lines)
    A, B, inv = selection_value_split(c)
    cand = np.r_[A, B]
    common = np.asarray(c["common"], dtype=object)
    cfg = c.get("cfg", {})
    L(f"\n== Supp. 15: values used (A) / not used (B) by the selection ({cfg.get('INVARIANCE_MODE', '?')} = "
      f"{cfg.get('INVARIANCE_VALUE', '?')}): |A| = {len(A)}, |B| = {len(B)} of {len(common)} values "
      f"({len(common) - len(cand)} without invariance); mean invariance A {np.nanmean(inv[A]):.2f}, "
      f"B {np.nanmean(inv[B]):.2f}; {n_random} random partitions")
    halves, rows = {}, []
    for tag, H in (("A", A), ("B", B)):
        m, ex = _half(ctx, ph["P_all"], H, with_p=True)
        ms, _ = _half(ctx, ph["P_sel"], H, commons=(ex["Cg"], ex["Cs"]))
        labelled = {ctx.labels[d]: ex["Q"][d] for d in ctx.sets}
        order = ff.order_labels(labelled, c["species_of_label"], c["divergence"])
        res = {ctx.labels[d]: fs.resid(ex["Q"][d], ex["Cs"][sp[d]]) for d in ctx.sets}
        halves[tag] = dict(idx=H, all=m, selected=ms, ex=ex, D=ff.distance_matrix(labelled, order),
                           D_res=ff.distance_matrix(res, order), names=list(common[H]))
    rng = np.random.default_rng(SEED + 61)
    nA = len(A)
    null = {"A": [], "B": []}
    t0 = time.time()
    for i in range(n_random):
        p = rng.permutation(cand)
        null["A"].append(_half(ctx, ph["P_all"], np.sort(p[:nA]))[0])
        null["B"].append(_half(ctx, ph["P_all"], np.sort(p[nA:]))[0])
    null = {t: {k: np.array([x[k] for x in v]) for k in HALF_MEASURES} for t, v in null.items()}
    L(f"  {n_random} random partitions in {time.time() - t0:.0f} s")
    L(f"  {'measure':<15}{'A (P)':>18}{'B (P)':>18}{'random |A| [5-95]':>24}{'P A':>8}{'P B':>8}"
      f"{'A - B':>9}{'P A-B':>8}")
    for k in HALF_MEASURES:
        a, b = halves["A"]["all"][k], halves["B"]["all"][k]
        na, nb = null["A"][k], null["B"][k]
        nd = na - nb
        pa, pb, pd_ = _p2(na, a), _p2(nb, b), _p2(nd, a - b)
        psA = halves["A"]["ex"][k][1] if k in ("K_raw", "K_resLOSO") else np.nan
        psB = halves["B"]["ex"][k][1] if k in ("K_raw", "K_resLOSO") else np.nan
        L(f"  {k:<15}{a:>+9.3f}" + (f" ({psA:.4f})" if psA == psA else " " * 9) + f"{b:>+9.3f}"
          + (f" ({psB:.4f})" if psB == psB else " " * 9)
          + f"{np.median(na):>+10.3f} [{np.percentile(na, 5):+.3f}, {np.percentile(na, 95):+.3f}]"
          f"{pa:>8.3f}{pb:>8.3f}{a - b:>+9.3f}{pd_:>8.3f}")
        for tag, v, ps_, nn, p in (("A", a, psA, na, pa), ("B", b, psB, nb, pb)):
            rows.append(dict(half=tag, pool="all runs", measure=k, value=v, p_species=ps_,
                             random_median=float(np.median(nn)), random_p5=float(np.percentile(nn, 5)),
                             random_p95=float(np.percentile(nn, 95)), p_vs_random_half=p))
            rows.append(dict(half=tag, pool="selected", measure=k,
                             value=halves[tag]["selected"][k]))
        rows.append(dict(half="A - B", pool="all runs", measure=k, value=a - b,
                         random_median=float(np.median(nd)), random_p5=float(np.percentile(nd, 5)),
                         random_p95=float(np.percentile(nd, 95)), p_vs_random_half=pd_))
    vals = pd.DataFrame(dict(value=common, invariance=inv,
                             half=np.where(np.isin(np.arange(len(common)), A), "A used by the selection",
                                           np.where(np.isin(np.arange(len(common)), B), "B not used",
                                                    "no invariance score"))))
    fp = []
    for tag in ("A", "B"):
        ex = halves[tag]["ex"]
        for j, name in enumerate(halves[tag]["names"]):
            fp.append(dict(half=tag, value=name, common=ex["Cg"][j],
                           **{s: ex["M"]["raw"][i, j] for i, s in enumerate(ctx.sps)}))
    return dict(A=halves["A"], B=halves["B"], null=null, inv=inv, n_random=n_random,
                table=pd.DataFrame(rows), values=vals, fingerprints=pd.DataFrame(fp),
                lines=[ln.lstrip("\n") for ln in L.lines[start:]])
