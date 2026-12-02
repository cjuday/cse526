"""Aligned DNA -> p-distances -> independently implemented UPGMA and NJ."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Clade, Tree


def read_alignment(path):
    with Path(path).open(encoding='utf-8') as handle:
        records = list(SeqIO.parse(handle, 'fasta'))
    names = [record.id for record in records]
    sequences = [str(record.seq).upper() for record in records]
    if len(records) < 3 or len(set(names)) != len(names):
        raise ValueError('Provide at least three sequences with unique FASTA IDs.')
    if len({len(seq) for seq in sequences}) != 1 or not sequences[0]:
        raise ValueError('Aligned sequences must have equal, nonzero lengths.')
    if any(set(seq) - set('ACGTRYSWKMBDHVN-?') for seq in sequences):
        raise ValueError('Expected aligned DNA using IUPAC bases, gaps, or question marks.')
    return names, sequences


def distances(sequences):
    """Pairwise deletion: compare only columns with A/C/G/T in both sequences."""
    matrix = [[0.0] * len(sequences) for _ in sequences]
    counts = [[0] * len(sequences) for _ in sequences]
    for i, first in enumerate(sequences):
        counts[i][i] = sum(base in 'ACGT' for base in first)
        for j in range(i):
            pairs = [(a, b) for a, b in zip(first, sequences[j])
                     if a in 'ACGT' and b in 'ACGT']
            if not pairs:
                raise ValueError(f'Sequences {j + 1} and {i + 1} have no comparable sites.')
            matrix[i][j] = matrix[j][i] = sum(a != b for a, b in pairs) / len(pairs)
            counts[i][j] = counts[j][i] = len(pairs)
    return matrix, counts


def build_tree(names, matrix, method):
    """Deterministic first-pair tie breaking; preserve negative NJ branch lengths."""
    active = list(range(len(names)))
    nodes = {i: Clade(name=name) for i, name in enumerate(names)}
    sizes = dict.fromkeys(active, 1)
    heights = dict.fromkeys(active, 0.0)
    distance = {(i, j): matrix[i][j] for i in active for j in active}
    next_id = len(names)
    while len(active) > (1 if method == 'upgma' else 2):
        n = len(active)
        totals = {i: sum(distance[i, j] for j in active) for i in active}
        pairs = [(i, j) for index, i in enumerate(active) for j in active[index + 1:]]
        if method == 'upgma':
            i, j = min(pairs, key=lambda pair: distance[pair])
            height = distance[i, j] / 2
            left, right = height - heights[i], height - heights[j]
        else:
            i, j = min(pairs, key=lambda pair:
                       (n - 2) * distance[pair] - totals[pair[0]] - totals[pair[1]])
            left = distance[i, j] / 2 + (totals[i] - totals[j]) / (2 * (n - 2))
            right = distance[i, j] - left
            height = 0.0
        nodes[i].branch_length, nodes[j].branch_length = left, right
        nodes[next_id] = Clade(clades=[nodes[i], nodes[j]])
        remaining = [k for k in active if k not in (i, j)]
        for k in remaining:
            if method == 'upgma':
                value = (sizes[i] * distance[i, k] + sizes[j] * distance[j, k]) / (sizes[i] + sizes[j])
            else:
                value = (distance[i, k] + distance[j, k] - distance[i, j]) / 2
            distance[next_id, k] = distance[k, next_id] = value
        distance[next_id, next_id] = 0.0
        sizes[next_id] = sizes[i] + sizes[j]
        heights[next_id] = height
        active = remaining + [next_id]
        next_id += 1
    if method == 'upgma':
        return Tree(root=nodes[active[0]], rooted=True)
    i, j = active
    nodes[i].branch_length = nodes[j].branch_length = distance[i, j] / 2
    return Tree(root=Clade(clades=[nodes[i], nodes[j]]), rooted=False)


def write_matrix(path, names, matrix):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sequence'] + names)
        writer.writerows([name] + row for name, row in zip(names, matrix))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('alignment', type=Path)
    parser.add_argument('--output', type=Path, default=Path('outputs'))
    args = parser.parse_args()
    try:
        names, sequences = read_alignment(args.alignment)
        matrix, counts = distances(sequences)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    args.output.mkdir(parents=True, exist_ok=True)
    write_matrix(args.output / 'distances.csv', names, matrix)
    write_matrix(args.output / 'comparable_sites.csv', names, counts)
    for method in ('upgma', 'nj'):
        tree = build_tree(names, matrix, method)
        Phylo.write(tree, args.output / f'{method}.nwk', 'newick')
        fig, ax = plt.subplots(figsize=(10, max(4, len(names) * 0.35)))
        Phylo.draw(tree, axes=ax, do_show=False)
        ax.set_title(f'{method.upper()} | p-distance | ' + ('rooted' if tree.rooted else 'unrooted, displayed with arbitrary root'))
        ax.set_xlabel('Sequence distance (substitutions per compared site)')
        fig.tight_layout()
        fig.savefig(args.output / f'{method}.png', dpi=160)
        plt.close(fig)
    import Bio
    metadata = {'input': str(args.alignment.resolve()),
                'sha256': hashlib.sha256(args.alignment.read_bytes()).hexdigest(),
                'sequence_count': len(names), 'alignment_columns': len(sequences[0]),
                'distance': 'uncorrected p-distance; pairwise deletion of gaps and ambiguous bases',
                'biopython': Bio.__version__, 'matplotlib': matplotlib.__version__,
                'bootstrap': 'pending', 'outgroup': None,
                'note': 'NJ is unrooted. Negative NJ branches are retained. No stochastic steps.'}
    (args.output / 'run.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    print(f'Processed {len(names)} sequences, {len(sequences[0])} columns. Outputs: {args.output.resolve()}')


if __name__ == '__main__':
    main()
