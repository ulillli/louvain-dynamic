"""Prepare one static, unweighted graph: python tools/prepare_dataset.py INPUT OUTPUT.

Only the Python standard library is required. The input must start with N M,
followed by two integer vertex IDs per edge. Original files are never overwritten.
"""
import argparse
from contextlib import closing
import csv
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile


def prepare(source, destination):
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if source == destination:
        raise ValueError('Input and output must be different files')
    if destination.suffix != '.txt':
        raise ValueError('Output must have the .txt extension')
    mapping_path = destination.with_suffix('.vertices.csv')
    report_path = destination.with_suffix('.report.json')
    for path in (destination, mapping_path, report_path):
        if path.exists():
            raise ValueError(f'Output already exists: {path}')
    destination.parent.mkdir(parents=True, exist_ok=True)
    labels = {}
    edge_rows = loops = outside_rows = 0
    with tempfile.TemporaryDirectory(prefix='prepare_', dir=destination.parent) as temp:
        temp = Path(temp)
        with closing(sqlite3.connect(temp / 'edges.sqlite')) as db:
            # Deduplicate on disk rather than holding millions of edges in RAM.
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA synchronous=OFF')
            db.execute('PRAGMA cache_size=-32768')
            db.execute('CREATE TABLE edges (u INTEGER, v INTEGER, PRIMARY KEY(u,v)) WITHOUT ROWID')
            with source.open(encoding='utf-8-sig') as stream:
                header = stream.readline().split()
                try:
                    if len(header) != 2:
                        raise ValueError()
                    declared_n, declared_m = map(int, header)
                    if declared_n < 0 or declared_m < 0:
                        raise ValueError()
                except ValueError:
                    raise ValueError(f'{source}: line 1: expected nonnegative N M') from None
                batch = []
                for line_number, line in enumerate(stream, 2):
                    if not line.strip():
                        continue
                    try:
                        values = line.split()
                        if len(values) != 2:
                            raise ValueError()
                        u, v = map(int, values)
                    except ValueError:
                        raise ValueError(f'{source}: line {line_number}: expected two integer vertex IDs') from None
                    edge_rows += 1
                    outside = not (0 <= u < declared_n and 0 <= v < declared_n)
                    outside_rows += outside
                    # Include vertices mentioned only in self-loops, too.
                    if u not in labels:
                        labels[u] = len(labels)
                    if v not in labels:
                        labels[v] = len(labels)
                    u, v = labels[u], labels[v]
                    if u == v:
                        loops += 1
                        continue
                    batch.append((min(u, v), max(u, v)))
                    if len(batch) >= 20000:
                        db.executemany('INSERT OR IGNORE INTO edges VALUES (?,?)', batch)
                        batch.clear()
                db.executemany('INSERT OR IGNORE INTO edges VALUES (?,?)', batch)
                db.commit()
            n = len(labels)
            m = db.execute('SELECT COUNT(*) FROM edges').fetchone()[0]
            report = dict(input=str(source), output=str(destination),
                          declared_n=declared_n, declared_m=declared_m, input_edge_rows=edge_rows,
                          n=n, m=m, removed_loops=loops,
                          removed_duplicates=edge_rows - loops - m,
                          rows_outside_declared_range=outside_rows)
            with (temp / 'graph.txt').open('w', encoding='utf-8', newline='\n') as out:
                out.write(f'{n} {m}\n')
                for u, v in db.execute('SELECT u,v FROM edges ORDER BY u,v'):
                    out.write(f'{u} {v}\n')
            with (temp / 'vertices.csv').open('w', newline='', encoding='utf-8') as out:
                writer = csv.writer(out)
                writer.writerow(['original_id', 'vertex'])
                writer.writerows(labels.items())
            (temp / 'report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
        # Publish only after the entire input has been parsed successfully.
        # Create new files in the destination directory so they inherit its
        # permissions. Moving files from TemporaryDirectory preserves its
        # restrictive Windows ACL and can prevent the user from reading them.
        for staged, target in ((temp / 'graph.txt', destination),
                               (temp / 'vertices.csv', mapping_path),
                               (temp / 'report.json', report_path)):
            with staged.open('rb') as source_stream, target.open('xb') as target_stream:
                shutil.copyfileobj(source_stream, target_stream)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    try:
        report = prepare(args.input, args.output)
    except (ValueError, OSError, sqlite3.Error) as error:
        parser.exit(1, f'Error: {error}\n')
    print(f"Prepared: {report['output']}\n"
          f"Vertices: {report['n']}; edges: {report['m']}\n"
          f"Removed loops: {report['removed_loops']}; duplicates: {report['removed_duplicates']}\n"
          f"Rows outside original range: {report['rows_outside_declared_range']}")
    print('Vertex IDs were remapped. Unlisted isolated vertices cannot be recovered from edge rows.')


if __name__ == '__main__':
    main()
