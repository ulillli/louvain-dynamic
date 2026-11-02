"""Tables and charts from a file written by `louvain_app --experiment`.

usage: python scripts/analyze.py <results.csv> [out_dir]

out_dir defaults to the CSV path without its extension and gets:
  sequential/          sequential.csv + time_vs_edges.png, time_by_graph.png, modularity_by_graph.png
  parallel_<T>/        parallel_<T>.csv + the same three charts, for every thread count T
  comparison_<T>/      speedup_by_graph.png, modularity_delta.png
  scaling/             scaling.csv + scaling.png (when several thread counts were measured)
Needs matplotlib; the analysis can run on a laptop after copying the CSV from the cluster.
"""
import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plots  # noqa: E402

INT_COLS = ('n', 'threads', 'run', 'communities', 'levels')
FLOAT_COLS = ('m', 'read_seconds', 'seconds', 'modularity', 'initial_modularity')


def read_experiment(path):
    meta, errors, data = {}, [], []
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\r\n')
            if line.startswith('#'):
                body = line[1:].strip()
                if body.startswith('error '):
                    errors.append(body)
                elif ':' in body:
                    key, value = body.split(':', 1)
                    meta.setdefault(key.strip(), value.strip())
            elif line.strip():
                data.append(line)
    rows = []
    for r in csv.DictReader(data):
        try:
            for k in INT_COLS:
                r[k] = int(r[k])
            for k in FLOAT_COLS:
                r[k] = float(r[k])
            r['num'] = int(r['graph'][len('graph'):])
        except (TypeError, ValueError):
            # a job killed by the time limit can leave a half-written last line
            errors.append(f'skipped incomplete line: {",".join(str(v) for v in r.values() if v is not None)}')
            continue
        rows.append(r)
    return meta, errors, rows


def summary(runs):
    first = runs[0]
    secs = [r['seconds'] for r in runs]
    qs = [r['modularity'] for r in runs]
    ks = [r['communities'] for r in runs]
    return dict(
        graph=first['graph'], num=first['num'], n=first['n'], m=int(first['m']),
        avg_degree=round(2 * first['m'] / first['n'], 3),
        seconds_median=statistics.median(secs), seconds_min=min(secs), seconds_max=max(secs),
        modularity=statistics.median(qs), modularity_min=min(qs), modularity_max=max(qs),
        communities=int(statistics.median(ks)), communities_all_runs=' '.join(map(str, ks)),
        levels=first['levels'], deterministic=int(len(set(qs)) == 1 and len(set(ks)) == 1), runs=len(runs))


def write_table(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter=';')
        w.writeheader()
        w.writerows(rows)


def group(rows, mode, threads=None):
    by_graph = {}
    for r in rows:
        if r['mode'] == mode and (threads is None or r['threads'] == threads):
            by_graph.setdefault(r['graph'], []).append(r)
    return [summary(v) for _, v in sorted(by_graph.items(), key=lambda kv: kv[1][0]['num'])]


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    path = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(path)[0]
    meta, errors, rows = read_experiment(path)
    if not rows:
        raise SystemExit(f'{path}: no result rows')

    plots.MACHINE = ''
    plots.PAR_MIN_VERTICES = int(meta.get('parallel_min_vertices', plots.PAR_MIN_VERTICES))
    for e in errors:
        print('WARNING (from the run):', e)

    seq = group(rows, 'seq')
    if not seq:
        raise SystemExit('no sequential runs in the file: speedup cannot be computed')
    seq_by_graph = {s['graph']: s for s in seq}
    seq_csv = os.path.join(out, 'sequential', 'sequential.csv')
    write_table(seq_csv, seq)
    plots.plot_version(seq_csv, os.path.join(out, 'sequential'), f'Последовательная версия')

    thread_counts = sorted({r['threads'] for r in rows if r['mode'] == 'par'})
    scaling = []
    for t in thread_counts:
        par = [p for p in group(rows, 'par', t) if p['graph'] in seq_by_graph]
        for p in par:
            p['threads'] = t
            p['speedup'] = seq_by_graph[p['graph']]['seconds_median'] / p['seconds_median']
            scaling.append(dict(graph=p['graph'], num=p['num'], n=p['n'], m=p['m'], threads=t,
                                seconds_median=p['seconds_median'], seconds_min=p['seconds_min'],
                                seconds_max=p['seconds_max'],
                                seq_seconds_median=seq_by_graph[p['graph']]['seconds_median'],
                                speedup=p['speedup'], modularity=p['modularity'],
                                seq_modularity=seq_by_graph[p['graph']]['modularity'], runs=p['runs']))
        par_dir = os.path.join(out, f'parallel_{t}')
        par_csv = os.path.join(par_dir, f'parallel_{t}.csv')
        write_table(par_csv, par)
        plots.plot_version(par_csv, par_dir,
                           f'Параллельная фаза перемещений (OpenMP, {plots.threads_gen(t)})')
        cmp_dir = os.path.join(out, f'comparison_{t}')
        os.makedirs(cmp_dir, exist_ok=True)
        plots.plot_compare(seq_csv, par_csv, cmp_dir)

    if len(thread_counts) > 1:
        scal_csv = os.path.join(out, 'scaling', 'scaling.csv')
        write_table(scal_csv, scaling)
        plots.plot_scaling(scal_csv, os.path.join(out, 'scaling'))

    # short console summary for the graphs where the parallel phase actually runs
    big = [s for s in seq if s['n'] >= plots.PAR_MIN_VERTICES]
    if big and thread_counts:
        print(f'\n{"graph":8} {"m":>10} {"seq, s":>9} ' + ' '.join(f'{f"x{t}":>7}' for t in thread_counts))
        for s in big:
            sp = {r['threads']: r['speedup'] for r in scaling if r['graph'] == s['graph']}
            print(f"{s['graph']:8} {s['m']:>10} {s['seconds_median']:9.3f} "
                  + ' '.join(f"{sp[t]:7.2f}" if t in sp else f"{'-':>7}" for t in thread_counts))
    print(f'\ncharts and tables: {out}')


if __name__ == '__main__':
    main()
