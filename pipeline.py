"""Build UPGMA and neighbor-joining trees from an aligned DNA FASTA file."""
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


def build_upgma(names, matrix):
    """Merge the closest clusters using their sequence counts as weights."""
    clusters = list(range(len(names)))
    nodes = {index: Clade(name=name) for index, name in enumerate(names)}
    sizes = dict.fromkeys(clusters, 1)
    heights = dict.fromkeys(clusters, 0.0)
    distance = {(i, j): matrix[i][j] for i in clusters for j in clusters}
    next_id = len(names)

    while len(clusters) > 1:
        pairs = [(a, b) for position, a in enumerate(clusters)
                 for b in clusters[position + 1:]]
        first, second = min(pairs, key=lambda pair: distance[pair])
        height = distance[first, second] / 2

        nodes[first].branch_length = height - heights[first]
        nodes[second].branch_length = height - heights[second]
        nodes[next_id] = Clade(clades=[nodes[first], nodes[second]])
        remaining = [cluster for cluster in clusters if cluster not in (first, second)]
        merged_size = sizes[first] + sizes[second]

        for cluster in remaining:
            weighted_sum = (sizes[first] * distance[first, cluster]
                            + sizes[second] * distance[second, cluster])
            new_distance = weighted_sum / merged_size
            distance[next_id, cluster] = distance[cluster, next_id] = new_distance

        sizes[next_id] = merged_size
        heights[next_id] = height
        clusters = remaining + [next_id]
        next_id += 1

    return Tree(root=nodes[clusters[0]], rooted=True)


def build_neighbor_joining(names, matrix):
    """Choose neighbors with the Q criterion and calculate their branch lengths."""
    clusters = list(range(len(names)))
    nodes = {index: Clade(name=name) for index, name in enumerate(names)}
    distance = {(i, j): matrix[i][j] for i in clusters for j in clusters}
    next_id = len(names)

    while len(clusters) > 2:
        count = len(clusters)
        totals = {a: sum(distance[a, b] for b in clusters) for a in clusters}
        pairs = [(a, b) for position, a in enumerate(clusters)
                 for b in clusters[position + 1:]]

        def q_score(pair):
            first, second = pair
            return (count - 2) * distance[pair] - totals[first] - totals[second]

        first, second = min(pairs, key=q_score)
        pair_distance = distance[first, second]
        correction = (totals[first] - totals[second]) / (2 * (count - 2))
        first_length = pair_distance / 2 + correction
        # Negative NJ lengths are preserved in the exported tree.
        nodes[first].branch_length = first_length
        nodes[second].branch_length = pair_distance - first_length
        nodes[next_id] = Clade(clades=[nodes[first], nodes[second]])

        remaining = [cluster for cluster in clusters if cluster not in (first, second)]
        for cluster in remaining:
            new_distance = (distance[first, cluster] + distance[second, cluster]
                            - pair_distance) / 2
            distance[next_id, cluster] = distance[cluster, next_id] = new_distance
        distance[next_id, next_id] = 0.0
        clusters = remaining + [next_id]
        next_id += 1

    first, second = clusters
    nodes[first].branch_length = distance[first, second] / 2
    nodes[second].branch_length = distance[first, second] / 2
    return Tree(root=Clade(clades=[nodes[first], nodes[second]]), rooted=False)


def build_tree(names, matrix, method):
    if method == 'upgma':
        return build_upgma(names, matrix)
    if method == 'nj':
        return build_neighbor_joining(names, matrix)
    raise ValueError(f'Unknown tree method: {method}')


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
        root_label = 'rooted' if tree.rooted else 'unrooted, displayed with arbitrary root'
        ax.set_title(f'{method.upper()} | p-distance | {root_label}')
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
