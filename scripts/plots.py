"""Charts for Louvain experiments (used by scripts/analyze.py).

plot_version(table.csv, out_dir, label)       time_vs_edges.png, time_by_graph.png, modularity_by_graph.png
plot_compare(seq.csv, par.csv, out_dir)       speedup_by_graph.png, modularity_delta.png
plot_scaling(scaling.csv, out_dir)            scaling.png
Set MACHINE and PAR_MIN_VERTICES before calling (analyze.py takes them from the CSV header).
"""
import csv
import math
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter, FixedLocator

BAD = {'graph23', 'graph24'}       # out-of-range vertex ids -> random edges on every read
PAR_MIN_VERTICES = 10000            # Louvain::PARALLEL_MIN_VERTICES
MACHINE = ''                        # e.g. 'gcc 13.1.0, Release, Intel Xeon ..., 64 logical cores'

# reference palette (light): categorical slot 1, diverging red pole, de-emphasis gray, chrome & ink
ACCENT = '#2a78d6'
NEGATIVE = '#e34948'
DEEMPH = '#898781'
SURFACE = '#fcfcfb'
INK = '#0b0b0b'
INK2 = '#52514e'
MUTED = '#898781'
GRID = '#e1e0d9'
AXIS = '#c3c2b7'

plt.rcParams.update({
    'font.family': ['Segoe UI', 'DejaVu Sans'],
    'font.size': 10,
    'mathtext.fontset': 'dejavusans',
    'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE, 'savefig.facecolor': SURFACE,
    'axes.edgecolor': AXIS, 'axes.linewidth': 1.0, 'axes.labelcolor': INK2,
    'xtick.labelcolor': INK2, 'ytick.labelcolor': INK2,
    'xtick.major.size': 0, 'ytick.major.size': 0, 'xtick.minor.size': 0, 'ytick.minor.size': 0,
    'axes.spines.top': False, 'axes.spines.right': False,
    'legend.frameon': False, 'legend.labelcolor': INK2,
})


def read(path):
    rows = list(csv.DictReader(open(path, encoding='utf-8'), delimiter=';'))
    for r in rows:
        for k, v in r.items():
            if k in ('graph', 'communities_all_runs'):
                continue
            r[k] = float(v)
        for k in ('num', 'n', 'm', 'communities', 'levels', 'threads'):
            if k in r:
                r[k] = int(r[k])
    return rows


def header(fig, title, subtitle, handles=None, ncol=None):
    """Title, subtitle (may be multi-line) and an optional legend row; returns the top for tight_layout."""
    H = fig.get_figheight()
    y = 0.985
    fig.text(0.012, y, title, fontsize=13, fontweight='semibold', color=INK, va='top')
    y -= 0.32 / H
    fig.text(0.012, y, subtitle, fontsize=9, color=INK2, va='top', linespacing=1.45)
    y -= (0.2 * (subtitle.count('\n') + 1) + 0.08) / H
    if handles:
        fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.006, y), ncol=ncol or len(handles),
                   fontsize=8.5, handlelength=1.4, columnspacing=1.6, borderaxespad=0, frameon=False)
        y -= 0.30 / H
    return y - 0.04 / H


def runs_text(runs):
    """'1 запуск' or 'медиана N запусков' for subtitles and legends."""
    return '1 запуск' if runs == 1 else f'медиана {runs} запусков'


def threads_gen(n):
    """6 -> '6 потоков', 2 -> '2 потока', 1 -> '1 поток'."""
    if n % 10 == 1 and n % 100 != 11:
        return f'{n} поток'
    if 2 <= n % 10 <= 4 and not 12 <= n % 100 <= 14:
        return f'{n} потока'
    return f'{n} потоков'


def threads_loc(n):
    """6 -> 'на 6 потоках', 1 -> 'на 1 потоке'."""
    return f'на {n} потоке' if n % 10 == 1 and n % 100 != 11 else f'на {n} потоках'


def machine_line():
    """Machine description on its own subtitle line: cluster CPU names do not fit after other text."""
    return f'\n{MACHINE}' if MACHINE else ''


def nice(v):
    """Rounded size for labels: 498 тыс., 6.8 млн."""
    if v >= 1e6:
        return f'{v / 1e6:.1f} млн'
    if v >= 1e3:
        return f'{v / 1e3:.0f} тыс.'
    return f'{v:g}'


def compact(v, _=None):
    if v >= 1e6:
        return f'{v / 1e6:g} млн'
    if v >= 1e3:
        return f'{v / 1e3:g} тыс.'
    return f'{v:g}'


def seconds_fmt(v, _=None):
    if v >= 1:
        return f'{v:g} с'
    if v >= 1e-3:
        return f'{v * 1e3:g} мс'
    return f'{v * 1e6:g} мкс'


def place_labels(fig, ax, items, avoid_pts):
    """items: list of (text, x, y). Greedy placement: first candidate offset that hits no label/point."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    taken = []
    for (x, y) in avoid_pts:
        px, py = ax.transData.transform((x, y))
        taken.append((px - 6, py - 6, px + 6, py + 6))
    cands = [(8, 0, 'left', 'center'), (-8, 0, 'right', 'center'), (0, 9, 'center', 'bottom'),
             (0, -9, 'center', 'top'), (7, 7, 'left', 'bottom'), (7, -7, 'left', 'top'),
             (-7, 7, 'right', 'bottom'), (-7, -7, 'right', 'top'), (14, 0, 'left', 'center'),
             (-14, 0, 'right', 'center'), (0, 16, 'center', 'bottom'), (0, -16, 'center', 'top')]
    for text, x, y in items:
        best = None
        for dx, dy, ha, va in cands:
            a = ax.annotate(text, (x, y), xytext=(dx, dy), textcoords='offset points', ha=ha, va=va,
                            fontsize=8.5, color=INK2)
            bb = a.get_window_extent(renderer)
            box = (bb.x0, bb.y0, bb.x1, bb.y1)
            hit = any(not (box[2] < t[0] or box[0] > t[2] or box[3] < t[1] or box[1] > t[3]) for t in taken)
            if not hit:
                best = a
                taken.append(box)
                break
            a.remove()
        if best is None:   # nothing free: keep the first candidate
            dx, dy, ha, va = cands[0]
            ax.annotate(text, (x, y), xytext=(dx, dy), textcoords='offset points', ha=ha, va=va,
                        fontsize=8.5, color=INK2)


def merge_close(ax, pts, px_tol=9):
    """pts: list of (num, x, y). Points closer than px_tol pixels get one label 'a, b'."""
    groups = []
    for num, x, y in sorted(pts, key=lambda p: p[0]):
        px, py = ax.transData.transform((x, y))
        for gr in groups:
            if math.hypot(gr['px'] - px, gr['py'] - py) < px_tol:
                gr['nums'].append(num)
                break
        else:
            groups.append(dict(nums=[num], x=x, y=y, px=px, py=py))
    return [(', '.join(map(str, gr['nums'])), gr['x'], gr['y']) for gr in groups]


# ====================================================================== one version
def plot_version(csv_path, out, label):
    runs = int(read(csv_path)[0]['runs'])
    sub_time = label + f'; {runs_text(runs)}; время без чтения файла и инициализации'
    sub_q = label + f'; {runs_text(runs)}'
    rows = read(csv_path)
    good = [r for r in rows if r['graph'] not in BAD]
    bad = [r for r in rows if r['graph'] in BAD]

    # ---------------------------------------------------- time vs edges (log-log)
    fig, ax = plt.subplots(figsize=(9, 5.6), dpi=200)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.grid(True, which='major', color=GRID, linewidth=0.8, linestyle='-')
    ax.set_axisbelow(True)
    fit = [r for r in good if r['m'] >= 100_000 and r['seconds_median'] > 0]
    if len(fit) >= 3 and len({r['m'] for r in fit}) > 1:
        xs = [math.log10(r['m']) for r in fit]
        ys = [math.log10(r['seconds_median']) for r in fit]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        a = my - b * mx
        ss_tot = sum((y - my) ** 2 for y in ys)
        r2 = 1 - sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys)) / ss_tot if ss_tot > 0 else 1.0
        lo, hi = min(r['m'] for r in fit) / 1.6, max(r['m'] for r in fit) * 1.6
        ax.plot([lo, hi], [10 ** (a + b * math.log10(lo)), 10 ** (a + b * math.log10(hi))],
                color=MUTED, linewidth=1.0, zorder=1)
        ax.text(0.985, 0.40, f'серая линия — аппроксимация по {len(fit)} графам с m ≥ 100 тыс.\n'
                f'(без graph23, graph24):  $t \\propto m^{{{b:.2f}}}$,  $R^2 = {r2:.2f}$',
                transform=ax.transAxes, ha='right', va='top', fontsize=8.5, color=INK2)
    ax.scatter([r['m'] for r in good], [r['seconds_median'] for r in good], s=64, color=ACCENT,
               edgecolors=SURFACE, linewidths=2, zorder=3, label=f'граф ({runs_text(runs)})')
    ax.scatter([r['m'] for r in bad], [r['seconds_median'] for r in bad], s=60, marker='D', color=DEEMPH,
               edgecolors=SURFACE, linewidths=2, zorder=3,
               label='graph23, graph24: часть рёбер при чтении заменяется случайными')
    ax.xaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_formatter(FuncFormatter(compact))
    ax.yaxis.set_major_formatter(FuncFormatter(seconds_fmt))
    ax.set_xlabel('число рёбер m (логарифмическая шкала)')
    ax.set_ylabel('время алгоритма (логарифмическая шкала)')
    ax.legend(loc='upper left', fontsize=8.5, handletextpad=0.4, borderaxespad=0.3)
    top = header(fig, 'Время работы в зависимости от числа рёбер', sub_time)
    fig.tight_layout(rect=(0, 0, 1, top))
    tiny = [r for r in rows if r['m'] < 100]
    labeled = [(r['num'], r['m'], r['seconds_median']) for r in rows if r['m'] >= 100]
    items = merge_close(ax, labeled)
    if tiny:
        top_tiny = max(tiny, key=lambda r: r['seconds_median'])
        items.append((', '.join(str(r['num']) for r in sorted(tiny, key=lambda r: r['num'])),
                      top_tiny['m'], top_tiny['seconds_median']))
    place_labels(fig, ax, items, [(r['m'], r['seconds_median']) for r in rows])
    fig.savefig(out + '/time_vs_edges.png')
    plt.close(fig)

    rows_n = sorted(rows, key=lambda r: r['num'])
    xs = [r['num'] for r in rows_n]

    # ---------------------------------------------------- time by graph id (dot plot, log y)
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)
    ax.set_yscale('log')
    ax.grid(True, axis='y', which='major', color=GRID, linewidth=0.8, linestyle='-')
    ax.set_axisbelow(True)
    for r in rows_n:
        if r['seconds_median'] >= 1e-3 and r['seconds_max'] > r['seconds_min'] * 1.02:
            ax.plot([r['num'], r['num']], [r['seconds_min'], r['seconds_max']], color=INK2, linewidth=1.2, zorder=2)
    ax.scatter([r['num'] for r in rows_n if r['graph'] not in BAD],
               [r['seconds_median'] for r in rows_n if r['graph'] not in BAD],
               s=64, color=ACCENT, edgecolors=SURFACE, linewidths=2, zorder=3)
    ax.scatter([r['num'] for r in rows_n if r['graph'] in BAD],
               [r['seconds_median'] for r in rows_n if r['graph'] in BAD],
               s=60, marker='D', color=DEEMPH, edgecolors=SURFACE, linewidths=2, zorder=3)
    time_handles = [
        Line2D([0], [0], marker='o', linestyle='none', markersize=8, markerfacecolor=ACCENT,
               markeredgecolor=SURFACE, label=runs_text(runs)),
        Line2D([0], [0], marker='D', linestyle='none', markersize=7, markerfacecolor=DEEMPH,
               markeredgecolor=SURFACE, label='graph23, graph24: часть рёбер при чтении заменяется случайными'),
        Line2D([0], [0], color=INK2, linewidth=1.2, label='разброс по запускам (для времени ≥ 1 мс)')]
    if runs == 1:
        time_handles = time_handles[:2]
    big = max(rows_n, key=lambda r: r['seconds_median'])
    ax.annotate(seconds_fmt(round(big['seconds_median'], 1)), (big['num'], big['seconds_median']), xytext=(0, 9),
                textcoords='offset points', ha='center', va='bottom', fontsize=8.5, color=INK2)
    ax.set_xlim(min(xs) - 0.7, max(xs) + 0.7)
    ax.xaxis.set_major_locator(FixedLocator(xs))
    ax.set_xticklabels([str(x) for x in xs], fontsize=8.5)
    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(seconds_fmt))
    ax.set_xlabel('номер графа')
    ax.set_ylabel('время алгоритма (логарифмическая шкала)')
    top = header(fig, 'Время работы по номеру графа', sub_time, time_handles)
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(out + '/time_by_graph.png')
    plt.close(fig)

    # ---------------------------------------------------- modularity by graph id (columns)
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)
    ax.grid(True, axis='y', color=GRID, linewidth=0.8, linestyle='-')
    ax.set_axisbelow(True)
    colors = [DEEMPH if r['graph'] in BAD else ACCENT for r in rows_n]
    ax.bar(xs, [r['modularity'] for r in rows_n], width=0.62, color=colors, zorder=2)
    spread = False
    for r in rows_n:
        if r['modularity_max'] - r['modularity_min'] > 1e-9:
            spread = True
            ax.plot([r['num'], r['num']], [r['modularity_min'], r['modularity_max']], color=INK, linewidth=1.2, zorder=3)
    best = max(rows_n, key=lambda r: r['modularity'])
    ax.annotate(f"{best['modularity']:.3f}", (best['num'], best['modularity']), xytext=(0, 4),
                textcoords='offset points', ha='center', va='bottom', fontsize=8.5, color=INK2)
    g1 = rows_n[0]
    if g1['modularity'] < 0.02:
        ax.text(g1['num'], 0.015, 'Q = 0: полный двудольный K₂,₃', rotation=90, ha='center', va='bottom',
                fontsize=8, color=INK2)
    ax.set_ylim(0, 1.0)
    ax.set_xlim(min(xs) - 0.7, max(xs) + 0.7)
    ax.xaxis.set_major_locator(FixedLocator(xs))
    ax.set_xticklabels([str(x) for x in xs], fontsize=8.5)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:.1f}'))
    ax.set_xlabel('номер графа')
    ax.set_ylabel('модулярность Q')
    handles = [Line2D([0], [0], color=ACCENT, linewidth=7, label=runs_text(runs)),
               Line2D([0], [0], color=DEEMPH, linewidth=7, label='graph23, graph24: часть рёбер заменяется случайными')]
    if spread:
        handles.append(Line2D([0], [0], color=INK, linewidth=1.2, label='разброс по запускам (мин–макс)'))
    top = header(fig, 'Модулярность найденного разбиения по номеру графа', sub_q, handles)
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(out + '/modularity_by_graph.png')
    plt.close(fig)


# ====================================================================== comparison
def _compare_inputs(seq_csv, par_csv):
    seq = {r['graph']: r for r in read(seq_csv)}
    par = {r['graph']: r for r in read(par_csv) if r['graph'] in seq}
    threads = int(next(iter(par.values()))['threads'])
    runs = int(next(iter(par.values()))['runs'])
    runs_note = '1 запуск каждой версии' if runs == 1 else f'медианы {runs} запусков'
    sub = (f'Параллельная фаза перемещений, {threads_gen(threads)}, против последовательной версии; '
           f'{runs_note}{machine_line()}')
    return seq, par, threads, runs, sub


def plot_compare(seq_csv, par_csv, out):
    seq, par, threads, runs, sub = _compare_inputs(seq_csv, par_csv)
    plot_speedup(seq, par, threads, runs, sub, out)
    plot_delta(seq, par, threads, runs, sub, out)


def plot_speedup(seq, par, threads, runs, sub, out):
    rows = sorted([par[g] for g in par if par[g]['n'] >= PAR_MIN_VERTICES], key=lambda r: r['num'])
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)
    ax.grid(True, axis='y', color=GRID, linewidth=0.8, linestyle='-')
    ax.set_axisbelow(True)
    pos = list(range(len(rows)))
    sp = [seq[r['graph']]['seconds_median'] / r['seconds_median'] for r in rows]
    lo = [seq[r['graph']]['seconds_median'] / r['seconds_max'] for r in rows]
    hi = [seq[r['graph']]['seconds_median'] / r['seconds_min'] for r in rows]
    ax.bar(pos, sp, width=0.6, color=[DEEMPH if r['graph'] in BAD else ACCENT for r in rows], zorder=2)
    for p, l, h in zip(pos, lo, hi):
        ax.plot([p, p], [l, h], color=INK, linewidth=1.2, zorder=3)
    ax.axhline(1.0, color=INK2, linewidth=1.0, zorder=2)
    for idx in (max(pos, key=lambda i: sp[i]), min(pos, key=lambda i: sp[i])):
        ax.annotate(f'{sp[idx]:.2f}×', (idx, hi[idx]), xytext=(0, 4), textcoords='offset points',
                    ha='center', va='bottom', fontsize=8.5, color=INK2)
    ax.set_xticks(pos)
    ax.set_xticklabels([f"{r['num']}\n{nice(r['m'])}" for r in rows], fontsize=8)
    ax.set_xlim(-0.6, len(rows) - 0.4)
    ax.set_ylim(0, max(hi) * 1.15)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}×'))
    ax.set_xlabel('номер графа и число рёбер m')
    ax.set_ylabel('ускорение  T_посл / T_пар')
    handles = [Line2D([0], [0], color=ACCENT, linewidth=7, label='ускорение' if runs == 1 else 'медиана'),
               Line2D([0], [0], color=DEEMPH, linewidth=7, label='graph23, graph24: часть рёбер заменяется случайными'),
               Line2D([0], [0], color=INK, linewidth=1.2, label=f'разброс по {runs} запускам'),
               Line2D([0], [0], color=INK2, linewidth=1.0, label='1× — без ускорения')]
    if runs == 1:
        del handles[2]
    top = header(fig, f'Ускорение {threads_loc(threads)} по графам', sub +
                 f'\nТолько графы с n ≥ {PAR_MIN_VERTICES // 1000} тыс.: на меньших параллельная фаза не включается',
                 handles)
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(out + '/speedup_by_graph.png')
    plt.close(fig)



def plot_delta(seq, par, threads, runs, sub, out):
    rows_all = sorted(par.values(), key=lambda r: r['num'])
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)
    ax.grid(True, axis='y', color=GRID, linewidth=0.8, linestyle='-')
    ax.set_axisbelow(True)
    xs = [r['num'] for r in rows_all]
    dq = [r['modularity'] - seq[r['graph']]['modularity'] for r in rows_all]
    cols = [DEEMPH if r['graph'] in BAD else (ACCENT if v >= 0 else NEGATIVE) for r, v in zip(rows_all, dq)]
    ax.bar(xs, dq, width=0.62, color=cols, zorder=2)
    for r in rows_all:
        q0 = seq[r['graph']]['modularity']
        if r['modularity_max'] - r['modularity_min'] > 1e-12:
            ax.plot([r['num'], r['num']], [r['modularity_min'] - q0, r['modularity_max'] - q0], color=INK,
                    linewidth=1.2, zorder=3)
    ax.axhline(0.0, color=INK2, linewidth=1.0, zorder=2)
    small = [r['num'] for r in rows_all if r['n'] < PAR_MIN_VERTICES]
    ax.set_xlim(min(xs) - 0.7, max(xs) + 0.7)
    ax.xaxis.set_major_locator(FixedLocator(xs))
    ax.set_xticklabels([str(x) for x in xs], fontsize=8.5)
    lim = max(abs(min(r['modularity_min'] - seq[r['graph']]['modularity'] for r in rows_all)),
              abs(max(r['modularity_max'] - seq[r['graph']]['modularity'] for r in rows_all))) * 1.25
    ax.set_ylim(-lim, lim)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:+.4g}' if abs(v) > 1e-12 else '0'))
    ax.set_xlabel('номер графа')
    ax.set_ylabel('Q_пар − Q_посл')
    handles = [Line2D([0], [0], color=ACCENT, linewidth=7, label='параллельная выше'),
               Line2D([0], [0], color=NEGATIVE, linewidth=7, label='параллельная ниже'),
               Line2D([0], [0], color=DEEMPH, linewidth=7, label='graph23, graph24'),
               Line2D([0], [0], color=INK, linewidth=1.2, label=f'разброс по {runs} запускам')]
    if runs == 1:
        del handles[3]
    top = header(fig, 'Изменение модулярности: параллельная версия минус последовательная', sub +
                 f'\nГрафы {", ".join(map(str, small))} (n < {PAR_MIN_VERTICES // 1000} тыс.) считаются последовательно, у них разница 0',
                 handles)
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(out + '/modularity_delta.png')
    plt.close(fig)



def plot_scaling(scal_csv, out):
    scal = read(scal_csv)
    runs = int(scal[0]['runs'])
    runs_note = '1 запуск' if runs == 1 else f'медианы {runs} запусков'
    if len({r['threads'] for r in scal}) < 2:
        return
    # graph20 is a copy of graph19; below the threshold the parallel phase never runs
    names = sorted({r['graph'] for r in scal if r['n'] >= PAR_MIN_VERTICES
                    and r['graph'] not in BAD and r['graph'] != 'graph20'}, key=lambda g: int(g[5:]))
    if not names:
        return
    ncols = min(4, len(names))
    nrows = math.ceil(len(names) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(11, 2.6 * nrows + 0.9), dpi=200, sharex=True, sharey=True,
                             squeeze=False)
    ymax = max(r['speedup'] for r in scal if r['graph'] in names)
    tvals = sorted({r['threads'] for r in scal if r['graph'] in names})
    for idx, ax in enumerate(axes.flat):
        if idx >= len(names):
            ax.axis('off')
            continue
        g = names[idx]
        pts = sorted([r for r in scal if r['graph'] == g], key=lambda r: r['threads'])
        ax.grid(True, color=GRID, linewidth=0.8, linestyle='-')
        ax.set_axisbelow(True)
        ax.axhline(1.0, color=INK2, linewidth=1.0, zorder=1)
        ax.plot([p['threads'] for p in pts], [p['speedup'] for p in pts], color=ACCENT, linewidth=2,
                marker='o', markersize=5, markeredgecolor=SURFACE, markeredgewidth=1.5, zorder=3,
                solid_capstyle='round')
        best = max(pts, key=lambda p: p['speedup'])
        ax.annotate(f"{best['speedup']:.2f}×", (best['threads'], best['speedup']), xytext=(0, 6),
                    textcoords='offset points', ha='center', va='bottom', fontsize=8, color=INK2)
        ax.set_title(f"{g} · m = {nice(pts[0]['m'])}", fontsize=9, color=INK, loc='left')
        ax.set_xticks(tvals)
        ax.set_ylim(0, ymax * 1.25)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}×'))
    for ax in axes[-1]:
        ax.set_xlabel('потоков', fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel('ускорение', fontsize=9)
    top = header(fig, 'Масштабирование по числу потоков',
                 'Ускорение = время последовательной версии / время параллельной при данном числе потоков; '
                 f'{runs_note}; линия 1× — без ускорения{machine_line()}\n'
                 f'только графы с n ≥ {PAR_MIN_VERTICES // 1000} тыс.; graph20 (копия graph19), graph23 и graph24 не показаны')
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(out + '/scaling.png')
    plt.close(fig)
