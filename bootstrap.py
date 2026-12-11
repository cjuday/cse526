"""Column-resampling support for rooted clades and unrooted splits."""
from collections import Counter
import random

from pipeline import build_tree, distances


def branch_key(tree, branch, rooted):
    members = frozenset(leaf.name for leaf in branch.get_terminals())
    all_names = frozenset(leaf.name for leaf in tree.get_terminals())
    if rooted:
        return members if 1 < len(members) < len(all_names) else None
    other_side = all_names - members
    if min(len(members), len(other_side)) < 2:
        return None
    return min((members, other_side), key=lambda group: (len(group), sorted(group)))


def tree_groups(tree, rooted):
    return {key for branch in tree.find_clades()
            if (key := branch_key(tree, branch, rooted)) is not None}


def bootstrap_support(names, sequences, method, replicates=100, seed=42):
    if replicates < 1:
        raise ValueError('Bootstrap replicate count must be at least 1.')
    matrix, _ = distances(sequences)
    tree = build_tree(names, matrix, method)
    rng = random.Random(seed)
    length = len(sequences[0])
    occurrences = Counter()
    rooted = method == 'upgma'

    for replicate in range(replicates):
        columns = rng.choices(range(length), k=length)
        sample = [''.join(sequence[column] for column in columns) for sequence in sequences]
        try:
            sample_matrix, _ = distances(sample)
        except ValueError as error:
            raise ValueError(
                f'Bootstrap replicate {replicate + 1} has no comparable sites for a pair. '
                'Use an alignment with adequate shared A/C/G/T columns.'
            ) from error
        sample_tree = build_tree(names, sample_matrix, method)
        # A split is counted once even if an arbitrary root divides its edge.
        occurrences.update(tree_groups(sample_tree, rooted))

    for branch in tree.find_clades():
        key = branch_key(tree, branch, rooted)
        if key is not None:
            branch.confidence = 100 * occurrences[key] / replicates

    alternatives = []
    reference_groups = tree_groups(tree, rooted)
    for group, count in occurrences.most_common():
        if group not in reference_groups:
            alternatives.append({'members': sorted(group), 'count': count,
                                 'support': 100 * count / replicates})
    return tree, alternatives


def rf_distance(first, second):
    """Unnormalized unrooted RF distance on identical leaf sets."""
    first_names = {leaf.name for leaf in first.get_terminals()}
    second_names = {leaf.name for leaf in second.get_terminals()}
    if first_names != second_names:
        raise ValueError('RF comparison requires identical leaf sets.')
    return len(tree_groups(first, False) ^ tree_groups(second, False))
