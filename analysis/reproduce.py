"""Read published aggregate outcomes. Writes derived tables to a separate directory."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.io import loadmat
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
R = np.arange(1, 5) / 200
P = np.arange(11) / 5
A = np.arange(1, 11) / 10
RULES = ["Borda", "MeanRank", "MedianRank", "RRF", "RankProduct", "Plurality", "MeanNormalizedCE"]


def read(path):
    return pd.read_csv(DATA / path)


def write(x, name):
    pd.DataFrame(x).to_csv(OUT / name, index=False, float_format="%.12g")


def integrated(x):
    # Last two axes are p and alpha. Include alpha=0 in both integrations.
    return trapezoid(trapezoid(x, dx=0.1, axis=-1), dx=0.2, axis=-1)


def rule_table(values):
    # network, radius, exponent, budget, rule
    effect = 100 * values[:, :, :, 1:].mean(axis=(0, 1, 2, 3))
    area = integrated(values.transpose(0, 1, 4, 2, 3)).mean(axis=(0, 1))
    return pd.DataFrame(dict(rule=RULES, effect_pct=effect, auc=area,
                             difference_vs_borda_pp=effect-effect[0]))


def outcomes():
    grid = read("supplement/grid.csv")
    pairs = read("effects.csv")
    assert len(grid) == 10164 and len(pairs) == 3960
    assert not grid.duplicated(["network", "R", "p", "alpha"]).any()
    assert not pairs.duplicated(["network", "R", "p", "alpha"]).any()
    train = np.zeros((4, 11, 10, 4095))
    assert LABELS[-1] == "+".join(LABELS[:12]) and RULES[0] == "Borda"
    subset_borda = []
    test = {}
    rules, differences, summary, auc = [], [], [], []
    for row in read("networks.csv").itertuples():
        n, group, count = row.network, row.group, row.L0
        raw = loadmat(DATA / "effects" / (n + ".mat"))["phi"]
        assert raw.shape == (4, 11, 11, 4095) and raw.dtype == np.uint16
        assert not raw[:, :, 0].any() and raw.max() <= count
        assert (raw[:, :, 1:] >= raw[:, :, :-1]).all()
        single, aggregate = raw[..., :12].max(-1), raw[..., 12:].max(-1)
        pos = raw[:, :, 1:]
        if group != "test":
            g = grid[grid.network == n].sort_values(["R", "p", "alpha"])
            assert len(g) == 484 and (g.L0 == count).all()
            np.testing.assert_array_equal(g.borda12, aggregate.ravel())
            np.testing.assert_array_equal(g.single12, single.ravel())
            ids = [LABELS.index(k) for k in g.columns[8:]]
            np.testing.assert_array_equal(g.iloc[:, 8:], raw[..., ids].reshape(484, -1))
            greedy = g.greedy.to_numpy().reshape(4, 11, 11)
            b5 = raw[..., ids[12:]].max(-1)
            areas = integrated(np.concatenate([raw[..., :5], greedy[..., None],
                                              b5[..., None]], axis=-1).transpose(0, 3, 1, 2) / count)
            for i in range(4):
                auc.append([n, R[i], *areas[i]])
        if group != "synthetic":
            q = pairs[pairs.network == n].sort_values(["R", "p", "alpha"])
            assert len(q) == 440 and (q.n == count).all()
            np.testing.assert_array_equal(q.iloc[:, 8:], pos[..., :78].reshape(440, 78))
            np.testing.assert_array_equal(q.aggregate_max, aggregate[:, :, 1:].ravel())
            np.testing.assert_array_equal(q.single_max, single[:, :, 1:].ravel())
        if group == "train":
            train += pos / count / 6
            subset_borda.append(raw[..., -1] / count)
            z = loadmat(DATA / "rules" / (n + ".mat"))["rules"]
            assert z.shape == (4, 11, 11, 7) and z.max() <= count
            rules.append(z / count)
            for i, j, k in np.argwhere(z[..., 0] != raw[..., -1]):
                differences.append([n, R[i], P[j], k / 10, z[i,j,k,0], raw[i,j,k,-1]])
        elif group == "test":
            test[n] = (pos, count)
        s = single[:, :, 1:].mean() / count
        b = aggregate[:, :, 1:].mean() / count
        report = dict(network=n, group=group, single=s, borda=b,
                      participation=pos[..., 11].mean()/count, gain_pp=100*(b-s))
        if group != "test":
            report.update(greedy=greedy[:, :, 1:].mean()/count,
                          win_vs_greedy=(aggregate[:, :, 1:] > greedy[:, :, 1:]).mean())
        summary.append(report)
    np.testing.assert_allclose(np.array(auc, dtype=object)[:, 1:].astype(float),
                               read("supplement/auc.csv").iloc[:, 1:], atol=1e-11, rtol=0)
    table = pd.DataFrame(summary)
    write(table, "network_means.csv")
    means = table.groupby("group").mean(numeric_only=True)
    means["relative_gain_pct"] = 100*(means.borda/means.single - 1)
    print(means.round(6).to_string())
    assert len(test) == 3 and len(rules) == 6
    z = np.stack(rules)
    # Preserve the independent run for comparison. Use all 12 sources from
    # the subset sweep for Borda in both Table 2 and Figure 9(d).
    archive = rule_table(z)
    write(archive, "aggregation_rules_archive.csv")
    z[..., 0] = np.stack(subset_borda)
    tab = rule_table(z)
    np.testing.assert_array_equal(archive.effect_pct.argsort(), tab.effect_pct.argsort())
    np.testing.assert_allclose(tab.effect_pct[0], 100 * train[..., -1].mean(), atol=1e-11, rtol=0)
    print("Table 2 (all-source Borda from the subset sweep):")
    print(tab.round(5).to_string(index=False))
    write(tab, "aggregation_rules.csv")
    # Select on the mean over networks and positive budgets in each block.
    by_rp = train[..., 12:].mean(axis=2)
    selection = np.array([tab.effect_pct[0], 100 * by_rp.mean(axis=(0, 1)).max(),
                          100 * by_rp.max(axis=-1).mean()])
    write(dict(selection=["all_sources", "fixed_subset", "radius_exponent"],
               effect_pct=selection, relative_gain_pct=100 * (selection / selection[0] - 1)),
          "borda_selection.csv")
    diff = pd.DataFrame(differences, columns=["network", "R", "p", "alpha", "rules_run", "subset_run"])
    print("All-source Borda differences between the two runs:")
    print(diff.to_string(index=False))
    write(diff, "borda_run_differences.csv")
    return train, test


def transfer(train, test):
    # Fit on the six infrastructures only. Each R,p block covers all ten budgets.
    mu = train.mean(axis=2)
    fixed = read("transfer/frozen_policies.csv")
    by_cell = {}
    # Check every archived policy against the training cube, even the coarser plans.
    for f in fixed.itertuples():
        i = slice(round(f.RMin * 200) - 1, round(f.RMax * 200))
        j = slice(round(f.PMin * 5), round(f.PMax * 5) + 1)
        k = slice(round(f.AlphaMin * 10) - 1, round(f.AlphaMax * 10))
        block = train[i,j,k]
        assert np.prod(block.shape[:-1]) == f.NGridPoints
        ref = [LABELS.index(f.Single), LABELS.index(f.Combo)]
        np.testing.assert_allclose(block[..., ref].mean((0,1,2)), [f.TrainSingle,f.TrainCombo],
                                   rtol=0, atol=1e-12)
        for a in range(i.start,i.stop):
            for b in range(j.start,j.stop):
                for c in range(k.start,k.stop):
                    key = (f.Plan,a,b,c)
                    assert key not in by_cell
                    by_cell[key] = ref
    names = {"Paris":"infra_paris_streets", "Seoul":"infra_seoul_streets", "Minnesota":"infra_minnesota"}
    paired = read("transfer/paired.csv")
    assert len(paired) == 6600 and not paired.duplicated(["plan","network","R","p","alpha"]).any()
    for row in paired.itertuples():
        a,b,c = round(row.R * 200)-1, round(row.p * 5), round(row.alpha * 10)-1
        raw, n = test[names[row.network]]
        ref = by_cell[row.plan,a,b,c]
        assert [LABELS[x] for x in ref] == [row.single,row.combo]
        assert row.n == n and raw[a,b,c,ref].tolist() == [row.single_count,row.borda_count]
    fixed = fixed[fixed.Plan == "Radius_P"].sort_values(["RMin","PMin"])
    assert len(fixed) == 44
    blocks = []
    for f in fixed.itertuples():
        i, j = round(f.RMin*200)-1, round(f.PMin*5)
        score = mu[i, j]
        a, b = LABELS.index(f.Single), LABELS.index(f.Combo)
        assert a < 12 <= b
        np.testing.assert_allclose([score[a], score[b]], [f.TrainSingle, f.TrainCombo], atol=1e-12, rtol=0)
        np.testing.assert_allclose([score[a], score[b]], [max(score[:12]), max(score[12:])], atol=1e-12, rtol=0)
        values = np.mean([z[i,j][:,[a,b]] / n for z,n in test.values()], axis=0)
        for k, (s, v) in enumerate(values):
            blocks.append([R[i], P[j], A[k], 100*s, 100*v, 100*(v-s), 100*(v/s-1)])
    cols = ["R", "p", "alpha", "single_pct", "borda_pct", "gain_pp", "relative_pct"]
    frame = pd.DataFrame(blocks, columns=cols)
    np.testing.assert_allclose(frame, read("transfer/all_440.csv").sort_values(cols[:3])[cols], atol=1e-7, rtol=0)
    write(frame, "fixed_transfer.csv")
    for name, f in [("all",frame), ("p=0.4",frame[frame.p == .4])]:
        print("Fixed", name, "relative gain %", 100*(f.borda_pct.mean()/f.single_pct.mean()-1),
              "positive cells", (f.gain_pp>1e-10).sum(), "of",len(f))


def complementarity(train, test):
    idx = np.array(list(combinations(range(12), 2)))
    def gap_and_gain(means):
        x,y = means[idx].T
        return 100*abs(x-y), 100*(means[12:78]-np.maximum(x,y))
    m = train.mean((0,1,2))
    gap, g = gap_and_gain(m)
    _, gt = gap_and_gain(np.mean([z[..., :78].mean((0,1,2))/n for z,n in test.values()],0))
    cardinalities = np.array([k.count("+")+1 for k in LABELS])
    curve = []
    for k in range(1,13):
        ids = np.flatnonzero(cardinalities == k)
        best = ids[m[ids].argmax()]
        curve.append([k, LABELS[best], m[best]*100, m[ids].mean()*100, m[ids].min()*100])
    tab = pd.DataFrame(curve, columns=["k","best","maximum_pct","mean_pct","minimum_pct"])
    print(tab.round(5).to_string(index=False))
    write(tab, "cardinality.csv")
    print("Positive pairs in train, test, both:", sum(g>0), sum(gt>0), sum((g>0)&(gt>0)))
    print("Pearson, Spearman", np.corrcoef(g,gt)[0,1], spearmanr(g,gt)[0])
    agreement = read("rank_agreement.csv")
    assert len(agreement) == 264 and not agreement.duplicated(["network","R","p"]).any()
    cols = [k.replace("+","_") for k in LABELS[12:78]]
    tau = agreement[cols].mean().to_numpy()
    x = np.column_stack([np.ones(66),gap,1-tau])
    fitted = x @ np.linalg.lstsq(x,g,rcond=None)[0]
    print("Recomputed Kendall range", tau.min(), tau.max(), "r with disagreement", np.corrcoef(g,1-tau)[0,1])
    print("OLS train R²", 1-np.sum((fitted-g)**2)/np.sum((g-g.mean())**2),
          "test r using train features",np.corrcoef(fitted,gt)[0,1])
    write(dict(pair=LABELS[12:78], gap_pp=gap, tau_b=tau, train_pp=g,
               test_pp=gt, predicted_pp=fitted), "pairs.csv")
    displayed = read("supplement/s1_display.csv")
    assert displayed.pair.tolist() == LABELS[12:78]
    paper_tau = displayed.tau_b.to_numpy()
    print("Figure S1 Kendall range:", displayed.pair.iloc[paper_tau.argmin()], paper_tau.min(),
          "to", displayed.pair.iloc[paper_tau.argmax()], paper_tau.max())
    paper_x = np.column_stack([np.ones(66),gap,1-paper_tau])
    paper_fit = paper_x @ np.linalg.lstsq(paper_x,g,rcond=None)[0]
    print("Using S1 labels: training r with disagreement, R², test r",
          np.corrcoef(1-paper_tau,g)[0,1], np.corrcoef(paper_fit,g)[0,1]**2,
          np.corrcoef(paper_fit,gt)[0,1])
    write(dict(pair=LABELS[12:78], S1_tau_b=paper_tau, recomputed_tau_b=tau,
               difference=tau-paper_tau), "tau_comparison.csv")
    points = read("effects.csv")
    points["single"] = points.single_max / points.n
    points["borda"] = points.aggregate_max / points.n
    h = points.groupby(["set","p"])[["single","borda"]].mean().reset_index()
    h["eta_pct"] = 100*(h.borda-h.single)/(1-h.single)
    h["gain_pp"] = 100*(h.borda-h.single)
    write(h, "headroom.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=ROOT/"derived")
    OUT = parser.parse_args().output
    OUT.mkdir(parents=True, exist_ok=True)
    LABELS = read("strategy_labels.csv").Strategy.tolist()
    assert LABELS == ["+".join(c) for k in range(1,13) for c in combinations(LABELS[:12], k)]
    training, held_out = outcomes()
    transfer(training, held_out)
    complementarity(training, held_out)
