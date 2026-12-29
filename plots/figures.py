"""Panel layout for the three main and six supporting numerical figures."""

import math
from collections import Counter
from statistics import median
from xml.sax.saxutils import escape

import design as g
from design import (
    W,
    INK,
    TEXT,
    AXIS,
    LEG,
    TICK,
    AX,
    LIGHT,
    GRID,
    DIV,
    mid,
    line,
    text,
    letter,
    DBS,
    KS,
    COL,
    RED,
    TEAL,
    BLUE,
    WHITE,
    TIE,
    fm,
    getbox,
    TITLE,
    right,
    dot,
    start,
    end,
    rect,
)
from metrics import ABLATION_LABELS as NAME, ABLATION_K, pair_counts


DB_NAMES = tuple(DBS)
CAP = ((50, 50, 70), (40, 40, 70))


def group_chart(z, x, t, w, h, colors):
    def y(n):
        return t + h - h * n / 60

    stride = w / len(z)
    pitch = min(10.4, stride * 0.268)
    labels = []
    for i, (name, *cnt) in enumerate(z):
        assert sum(cnt) == 58
        xx = x + (i + 0.5) * stride
        for j, n in enumerate(cnt):
            u = xx + (j - 1) * pitch
            labels.append((u, n, colors[j]))
    for v in range(0, 61, 20):
        yy = y(v)
        start = x
        for u, n, col in labels:
            if v and abs(y(n) - 4.2 - yy) < 3.05:
                half = g.fm.stringWidth(str(n), "A", g.TICK) / 2 + 0.62
                if u - half > start:
                    g.line(start, yy, u - half, yy, g.GRID, 0.36)
                start = u + half
        g.line(start, yy, x + w, yy, g.GRID if v else g.AX, 0.36 if v else 0.5)
        g.right(x - 4, yy, v, g.TICK, "A", g.LIGHT)
    for i, (name, *cnt) in enumerate(z):
        for u, n, col in labels[i * 3 : i * 3 + 3]:
            if n:
                g.rect(u - 0.435 * pitch, y(n), 0.87 * pitch, y(0) - y(n), col)
            g.mid(u, y(n) - 4.2, n, g.TICK, "A", g.TEXT)
        g.mid(x + (i + 0.5) * stride, y(0) + 8, name, g.TICK, "A", g.TEXT)


def recall(d):
    g.start("recall2", 348, "Recall and pairwise comparisons in CTD and DisGeNET")
    letter(3, 9, "a")
    g.figurekey(8.6)
    for i, (db, name) in enumerate(DBS.items()):
        top = 17 + 89 * i
        h = 75
        dd = {(k, m): list(d[db, k, m].values()) for k in KS for m in g.METHODS}
        g.boxes(
            dd, 32, top, W - 36, h, g.METHODS, [COL[m] for m in g.METHODS], 0.9, [0, 20, 40, 60, 80]
        )
        mid(6.8, top + h / 2, name + " recall (%)", AXIS, "B", TEXT, 90)
    mid(W / 2 + 11, 200.5, "Number of top-ranked genes", AXIS, "B")
    line(4, 209, W - 4, 209, DIV, 0.54)
    letter(3, 218, "b")
    g.descrow(
        W / 2 + 7,
        218,
        ["SIGHT higher", "Tie", "RWRH higher", "ToppGene higher"],
        [RED, g.TIE, COL["RWRH"], COL["ToppGene"]],
        16,
    )
    for i, (db, name) in enumerate(DBS.items()):
        x = 32 + i * 241
        mid(x + 112.5, 229, name, AXIS, "B", INK)
        for j, m in enumerate(["RWRH", "ToppGene"]):
            top = 238 + 49 * j
            h = 35
            z = []
            for k in KS:
                a = d[db, k, "SIGHT"]
                b = d[db, k, m]
                assert set(a) == set(b)
                n = pair_counts(((a[t], b[t]) for t in a))
                z.append((k, *n))
            group_chart(z, x, top, 225, h, [RED, g.TIE, COL[m]])
            if not i and (not j):
                mid(6.8, 280, "Phenotypes", AXIS, "B", TEXT, 90)
    mid(W / 2 + 11, 341.2, "Number of top-ranked genes", AXIS, "B")
    g.end()


def wide_scatter(obs, x, top, j, d, k, show_ticks):
    rows = obs[j, d, k]
    cap = CAP[d][ABLATION_K.index(k)]
    s = 29.0
    pad = 1.0
    radius = 0.745

    def to_pixel(val):
        return pad + (s - 2 * pad) * val / cap

    g.svg.append(f"""<g id="panel-{"abcdef"[j]}-{DB_NAMES[d]}-{k}">""")
    line(x, top, x, top + s, AX, 0.41)
    line(x, top + s, x + s, top + s, AX, 0.41)
    line(x, top + s, x + s, top, "#8C9CAA", 0.5, (1.6, 1.35))
    for v in (0, cap // 2, cap):
        u = to_pixel(v)
        line(x - 1.2, top + s - u, x, top + s - u, AX, 0.35)
        if v != cap // 2:
            right(x - 1.8, top + s - u, v, 5.95, "A", LIGHT)
        line(x + u, top + s, x + u, top + s + 1.3, AX, 0.36)
        if show_ticks:
            mid(x + u, top + s + 5.56, v, 5.95, "A", LIGHT)
    pts = []
    for t, n, u, v in rows:
        a, b = (100 * u / n, 100 * v / n)
        assert 0 <= min(a, b) <= max(a, b) <= cap
        xx, yy = (to_pixel(a), s - to_pixel(b))
        pts.append((xx, yy))
        g.svg.append(
            f'<g class="point" data-trait="{escape(t)}" data-x="{a:.9f}" data-y="{b:.9f}"><title>{escape(t)}: SIGHT {a:.2f}%, {NAME[j]} {b:.2f}%</title>'
        )
        dot(x + xx, top + yy, radius, "#294A71", WHITE, 0.14)
        g.svg.append("</g>")

    # Count labels sit on their side of the diagonal, clear of all points.
    def count(num, upper):
        fs = 6.4
        width = fm.stringWidth(str(num), "B", fs) / 2
        x0, y0 = (5.34, 4.71) if upper else (s - 5.08, s - 5.74)

        def gap(u, v):
            return min(
                (
                    math.hypot(max(0, abs(p - u) - width), max(0, abs(q - v) - fs * 0.37))
                    for p, q in pts
                )
            )

        opts = [
            (x0 + i * 0.3, y0 + dy_step * 0.3) for i in range(-23, 24) for dy_step in range(-26, 27)
        ]
        opts = sorted(
            (
                (u, v)
                for u, v in opts
                if u >= width + 1.02
                and u <= s - width - 0.12
                and (3.6 <= v <= s - 3.66)
                and ((s - u - v if upper else u + v - s) > width + fs * 0.37 + 1.75)
            ),
            key=lambda a: math.hypot(a[0] - x0, a[1] - y0),
        )
        good = next(((u, v) for u, v in opts if gap(u, v) > radius + 0.76), None)
        if good is None:
            good = max(opts, key=lambda p: gap(*p))
            assert gap(*good) > radius + 0.38, (j, d, k, upper, num, good, gap(*good))
        u, v = good
        mid(x + u, top + v, num, fs, "B", INK)

    c, b, a = pair_counts(((x, y) for t, n, x, y in rows))
    count(a, True)
    count(c, False)
    mid(
        x + s / 2,
        top + s + (14.4 if show_ticks else 6.55),
        f"{b} tie" + ("" if b == 1 else "s"),
        6.28,
        "A",
        LIGHT,
    )
    g.svg.append("</g>")


def ablations(obs):
    g.start("ppi2_all_cutoffs", 236.5, "SIGHT ablations at three gene selection cutoffs")
    s = 29.0
    cols = (21.6, 142.5, 271.9, 392.8)
    for z, x in enumerate(cols):
        db = DB_NAMES[z % 2]
        mid(x + 53.69, 7.2, db, TITLE, "B", INK)
        line(x - 6, 14.15, x + 110.05, 14.15, DIV, 0.55)
        for ci, k in enumerate(ABLATION_K):
            mid(x + 39.35 * ci + s / 2, 22, "Top " + str(k), 6.8, "B", TEXT)
    for j in range(6):
        r, c = divmod(j, 2)
        y = 35.6 + 62.7 * r
        left = cols[c * 2] - 8.4
        end = cols[c * 2 + 1] + 109.3
        letter(left, y, "abcdef"[j])
        text(left + 12, y, NAME[j], 8.3, "B", INK)
        tx = left + 12 + fm.stringWidth(NAME[j], "B", 8.3) + 5.5
        line(tx, y, end, y, GRID, 0.45)
        for d in range(2):
            for ci, k in enumerate(ABLATION_K):
                wide_scatter(obs, cols[2 * c + d] + 39.35 * ci, y + 10.3, j, d, k, r == 2)
    mid(3.9, 124, "Comparator recall (%)", LEG, "B", TEXT, 90)
    mid(W / 2 + 7, 229.6, "SIGHT recall (%)", AXIS, "B", INK)
    g.end()


def eczema(groups):
    assert len(groups) == 20 and sum(map(len, groups.values())) == 4000
    W = g.W = 86 * 72 / 25.4
    g.start("20002_1452", 325, "Reference genes recovered for self-reported eczema/dermatitis")
    dash = {"ppi1": (3.5, 2.0), "ppi2": (1.5, 1.5), "GWAB": (3.7, 1.4), "REGENT": (4, 1.7, 1, 1.7)}

    def key(x, y, m):
        g.line(x, y, x + 15, y, g.COL[m], 1.6 if m == "SIGHT" else 1.15, dash.get(m, ()))
        g.text(
            x + 19,
            y,
            g.DNAME.get(m, m),
            g.LEG,
            "B" if m == "SIGHT" else "A",
            g.INK if m == "SIGHT" else g.TEXT,
        )

    for n, methods in enumerate(
        [
            ["MAGMA", "GWAB", "REGENT", "HerGePred"],
            ["HumanNet", "ToppGene", "RWRH"],
            ["SIGHT", "ppi1", "ppi2"],
        ]
    ):
        for m, xx in zip(methods, [9, 65, 116, 175] if n == 0 else [9, 89, 169]):
            key(xx, 8.2 + 11.5 * n, m)
    left = 30
    w = W - left - 8
    h = 114
    for j, (db, dbtitle) in enumerate(g.DBS.items()):
        top = 45 + 135 * j
        mx = 50 if not j else 100
        g.mid(6, top + h / 2, dbtitle + " genes recovered", g.AXIS, "B", g.TEXT, 90)
        for i in range(6):
            yy = top + h * (1 - i / 5)
            g.line(left, yy, left + w, yy, g.GRID if i else g.AX, 0.42 if i else 0.52)
            g.right(left - 4, yy, int(mx * i / 5), g.TICK, "A", g.LIGHT)
        for i in range(5):
            xx = left + w * i / 4
            g.line(xx, top, xx, top + h, g.GRID if i else g.AX, 0.35 if i else 0.52)
            g.mid(xx, top + h + 8, i * 50, g.TICK, "A", g.LIGHT)
        for m in [
            "GWAB",
            "REGENT",
            "MAGMA",
            "HerGePred",
            "HumanNet",
            "ToppGene",
            "RWRH",
            "ppi1",
            "ppi2",
            "SIGHT",
        ]:
            pts = sorted(groups[db, m])
            assert [k for k, n in pts] == list(range(1, 201)) and max((n for k, n in pts)) <= mx
            g.poly(
                [(left + w * k / 200, top + h - h * v / mx) for k, v in pts],
                g.COL[m],
                1.35 if m == "SIGHT" else 0.91,
                dash=dash.get(m, ()),
            )
    g.mid(left + w / 2, 316, "Number of top-ranked genes", g.AXIS, "B")
    g.end()
    g.W = 178 * 72 / 25.4


def sensitivity(records):
    configs = [
        (
            "hyperth",
            "MAGMA P threshold",
            ["p0.001", "default", "p0.00001"],
            ["0.001", "0.0001", "0.00001"],
            [BLUE, RED, TEAL],
        ),
        (
            "hyperpara",
            "Initial genes (k)",
            ["seeds25", "default", "seeds100", "seeds200"],
            ["25", "50", "100", "200"],
            [BLUE, RED, TEAL, "#9368AE"],
        ),
    ]
    for fig, label, levels, options, colors in configs:
        g.start(fig, 267, "Sensitivity of gene prioritization to " + label)
        levels_text = options or levels
        label_width = g.fm.stringWidth(label, "B", LEG)
        lw = sum((g.fm.stringWidth(s, "A", LEG) + 10 for s in levels_text)) + 15 * (
            len(levels_text) - 1
        )
        start = (W + 13 - lw - label_width - 10) / 2
        text(start, 8.3, label, LEG, "B")
        g.descrow(start + label_width + 10 + lw / 2, 8.3, levels_text, colors, 15)
        for irow, (db, name) in enumerate(DBS.items()):
            off = 124 * irow
            letter(3, 8.6 + off, "ab"[irow])
            text(16, 8.4 + off, name, AXIS, "B", INK)
            for j, metric in enumerate(("precision", "recall")):
                x = 32 + 251 * j
                h = 91
                t = 19 + off
                dd = {(k, level): records[db, metric, k, level] for k in KS for level in levels}
                cap = [[0.8, 1], [1, 0.8]][irow][j]
                ticks = list(range(0, round(cap * 100) + 1, 20))
                g.boxes(dd, x, t, 217, h, levels, colors, cap, ticks)
                mid(x - 25.4, t + h / 2, metric.capitalize() + " (%)", AXIS, "B", TEXT, 90)
        mid(W / 2 + 9, 258, "Number of top-ranked genes", AXIS, "B")
        g.end()


def distribution_plot(obs, agg, labels):
    start("aggregation3", 555, "Aggregate precision and ten individual runs in CTD and DisGeNET")
    ids = sorted(labels, key=lambda t: labels[t], reverse=True)
    labels.update(
        {
            "20002_1265": "Migraine (self-reported)",
            "G43": "Migraine (G43)",
            "20002_1075": "Myocardial infarction",
        }
    )
    x0 = 112
    step = 8.3
    y0 = 46
    ww = 80.5
    xx = [x0, x0 + 96, x0 + 198, x0 + 294]
    endy = y0 + 57.5 * step
    fill = "#E1EAF0"
    dot(21, 8, 1.5, BLUE)
    text(27, 8, "Individual run", LEG)
    rect(92, 5, 13, 6, fill, AX, 0.45)
    line(98.5, 5, 98.5, 11, INK, 0.7)
    text(110, 8, "Interquartile range and median", LEG)
    line(227, 4.7, 227, 11.3, RED, 1.5)
    text(233, 8, "Aggregate precision", LEG)
    for j, (sign, col) in enumerate([("+", RED), ("=", LIGHT), ("−", BLUE)]):
        mid(322 + j * 8, 8, sign, AXIS, "B", col)
    text(345, 8, "Above, at or below the median", LEG)
    line(2, 16, W - 3, 16, DIV, 0.5)
    text(3, 36, "Phenotype", AXIS, "B", INK)
    for j, title in enumerate(["CTD", "DisGeNET"]):
        x = xx[2 * j]
        x2 = xx[2 * j + 1] + ww
        mid((x + x2) / 2, 22, title, TITLE, "B", INK)
        line(x - 1, 28, x2 + 8, 28, DIV, 0.5)
    for i, t in enumerate(ids):
        y = y0 + i * step
        if i % 2 == 0:
            rect(1, y - step * 0.5, W - 2, step, "#F2F6F9")
        label = labels[t]
        assert fm.stringWidth(label, "A", TICK) < x0 - 5, label
        text(3, y, label, TICK, "A", TEXT)
    for j, x in enumerate(xx):
        db = DB_NAMES[j // 2]
        K = [50, 100][j % 2]
        mid(x + ww / 2, 36, "Top " + str(K), AXIS, "B")
        xmax = 36 if j < 2 else 90

        def px(hits):
            return x + ww * 100 * hits / (K * xmax)

        for n in [0, 10, 20, 30] if j < 2 else [0, 30, 60, 90]:
            u = x + ww * n / xmax
            line(u, 42, u, endy, DIV, 0.35)
            mid(u, endy + 7.7, n, TICK, "A", LIGHT)
        for i, t in enumerate(ids):
            y = y0 + i * step
            key = (db, K, t)
            vals = list(obs[key].values())
            pooled = agg[key]
            assert 100 * max([pooled] + vals) <= K * xmax
            lo, a, m, b, hi, _ = getbox(vals)
            line(px(lo), y, px(hi), y, AX, 0.43)
            if a < b:
                rect(px(a), y - 2.35, px(b) - px(a), 4.7, fill, AX, 0.35)
            line(px(m), y - 2.45, px(m), y + 2.45, INK, 0.7)
            for v, n in Counter(vals).items():
                for r in range(n):
                    dy = (r - (n - 1) * 0.5) * min(1.2, 5.1 / max(n - 1, 1))
                    dot(px(v), y + dy, 0.65, BLUE)
            line(px(pooled), y - 2.95, px(pooled), y + 2.95, RED, 1.05)
            s, col = {1: ("+", RED), 0: ("=", LIGHT), -1: ("−", BLUE)}[(pooled > m) - (pooled < m)]
            mid(x + ww + 6, y, s, LEG, "B", col)
        line(x, endy, x + ww, endy, AX, 0.55)
        keys = [(db, K, t) for t in ids]
        print(db, K, pair_counts(((agg[k], median(obs[k].values())) for k in keys)))
    mid((xx[0] + xx[-1] + ww) / 2, 545, "Precision (%)", AXIS, "B")
    end()


def per_run(stats):
    colors = [RED, TIE, BLUE]
    for k in ABLATION_K:
        g.start(
            "randomseed_rep_" + str(k),
            177,
            "Precision among the top " + str(k) + " genes in CTD and DisGeNET",
        )
        g.descrow(W / 2 + 13, 8, ["Aggregate higher", "Tie", "Individual run higher"], colors, 19)
        for j, (db, name) in enumerate(DBS.items()):
            y = 19 + j * 80
            g.letter(3, y - 10.8, "ab"[j])
            g.text(16, y - 11, name, AXIS, "B", INK)
            bars = [(i, *stats[db, k, i]) for i in range(1, 11)]
            assert max((max(b[1:]) for b in bars)) <= 45
            g.groups(bars, 31, y, W - 36, 52, colors, 10, True, 50)
            mid(6.5, y + 26, "Phenotypes", AXIS, "B", TEXT, 90)
        mid(W / 2 + 13, 170, "Individual run", AXIS, "B", TEXT)
        g.end()
