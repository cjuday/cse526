"""Run bootstrap experiments and export a browser-based tree viewer."""
import argparse
import csv
import hashlib
import json
import time
import platform
from pathlib import Path

import Bio
from Bio import Phylo

from bootstrap import bootstrap_support, rf_distance
from pipeline import read_alignment


def serialize_branch(branch):
    return {
        'name': branch.name or '',
        'length': branch.branch_length,
        'support': branch.confidence,
        'members': sorted(leaf.name for leaf in branch.get_terminals()),
        'children': [serialize_branch(child) for child in branch.clades],
    }


def run(alignment_paths, output, replicates, seed):
    results = []
    summary = []
    tasks = []
    output.mkdir(parents=True, exist_ok=True)
    for path in alignment_paths:
        names, sequences = read_alignment(path)
        dataset = {'name': path.stem, 'sequences': len(names), 'columns': len(sequences[0]),
                   'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'methods': {}}
        trees = {}
        for method in ('upgma', 'nj'):
            started = time.perf_counter()
            tree, alternatives = bootstrap_support(names, sequences, method, replicates, seed)
            elapsed = time.perf_counter() - started
            trees[method] = tree
            tree_path = output / f'{path.stem}_{method}.nwk'
            Phylo.write(tree, tree_path, 'newick')
            dataset['methods'][method] = {'tree': serialize_branch(tree.root),
                                          'alternatives': alternatives, 'seconds': elapsed}
            branches = [branch for branch in tree.get_nonterminals() if branch.confidence is not None]
            if branches:
                branch = max(branches, key=lambda item: item.confidence)
                members = ', '.join(sorted(leaf.name for leaf in branch.get_terminals()))
                count = round(branch.confidence * replicates / 100)
                tasks.append([path.stem, method, 'frequency',
                              f'How many of {replicates} replicates contain the grouping or split side [{members}]?',
                              count])
            tasks.append([path.stem, method, 'probability',
                          'Does bootstrap support establish the probability that a grouping is true?', 'No'])
        dataset['rf'] = rf_distance(trees['upgma'], trees['nj'])
        results.append(dataset)
        summary.append([path.stem, len(names), len(sequences[0]), dataset['rf'],
                        dataset['methods']['upgma']['seconds'], dataset['methods']['nj']['seconds']])
        print(f'{path.stem}: {len(names)} sequences, {len(sequences[0])} columns, RF={dataset["rf"]}')

    report = {'replicates': replicates, 'seed': seed, 'datasets': results,
              'distance': 'p-distance with pairwise deletion',
              'support': {'upgma': 'rooted clade frequency', 'nj': 'unrooted split frequency'},
              'rf': 'unrooted RF between UPGMA and NJ, same leaf set, no branch lengths',
              'outgroup': None, 'human_evaluation': 'not yet conducted',
              'python': platform.python_version(), 'biopython': Bio.__version__,
              'tie_handling': 'First eligible pair in active-cluster order; tied/zero-length resolutions can be arbitrary.'}
    (output / 'results.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    with (output / 'summary.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['dataset', 'sequences', 'columns', 'unrooted_rf', 'upgma_seconds', 'nj_seconds'])
        writer.writerows(summary)
    with (output / 'task_answer_key.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['dataset', 'method', 'task', 'question', 'answer'])
        writer.writerows(tasks)
    project = Path(__file__).parent
    template = (project / 'templates/viewer.html.in').read_text(encoding='utf-8')
    payload = json.dumps(report).replace('<', '\\u003c')
    viewer = template.replace('__RESULTS__', payload)
    (output / 'viewer.html').write_text(viewer, encoding='utf-8')
    (project / 'viewer.html').write_text(viewer, encoding='utf-8')
    print(f'Open {project.resolve() / "viewer.html"} in a browser.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('alignments', nargs='+', type=Path)
    parser.add_argument('--output', type=Path, default=Path('outputs/week3'))
    parser.add_argument('--replicates', type=int, default=100)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    paths = []
    for path in args.alignments:
        paths.extend(sorted(path.glob('*.fasta')) if path.is_dir() else [path])
    if not paths or len({path.stem for path in paths}) != len(paths):
        parser.error('Provide at least one alignment. File stems must be unique.')
    try:
        run(paths, args.output, args.replicates, args.seed)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
