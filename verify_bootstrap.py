"""Regression checks for bootstrap counting and unrooted comparisons."""
import io
import random
import unittest

from Bio import Phylo
from bootstrap import bootstrap_support, rf_distance, tree_groups
from pipeline import build_tree, distances


class BootstrapTests(unittest.TestCase):
    def test_split_counting_and_rerooting(self):
        tree = Phylo.read(io.StringIO('((A:1,B:1):1,(C:1,D:1):1);'), 'newick')
        self.assertEqual(tree_groups(tree, False), {frozenset('AB')})
        tree.root_with_outgroup('A')
        self.assertEqual(tree_groups(tree, False), {frozenset('AB')})

    def test_rf(self):
        first = Phylo.read(io.StringIO('((A,B),(C,D));'), 'newick')
        second = Phylo.read(io.StringIO('((A,C),(B,D));'), 'newick')
        self.assertEqual(rf_distance(first, first), 0)
        self.assertEqual(rf_distance(first, second), 2)

    def test_stable_split(self):
        names = list('ABCD')
        sequences = ['A' * 40, 'A' * 40, 'C' * 40, 'C' * 40]
        for method in ('upgma', 'nj'):
            tree, alternatives = bootstrap_support(names, sequences, method, 25, 42)
            supported = [branch.confidence for branch in tree.find_clades()
                         if branch.confidence is not None]
            self.assertTrue(supported)
            self.assertTrue(all(value == 100 for value in supported))
            self.assertEqual(alternatives, [])

    def test_support_against_manual_resampling(self):
        names = list('ABCDE')
        sequences = ['AAAACGACGT', 'AAAATGATGT', 'CCAACGCCGA',
                     'CCCATGCCGT', 'TTCATGATGA']
        for method in ('upgma', 'nj'):
            tree, alternatives = bootstrap_support(names, sequences, method, 30, 7)
            rooted = method == 'upgma'
            counts = {}
            rng = random.Random(7)
            for _ in range(30):
                columns = rng.choices(range(10), k=10)
                sample = [''.join(sequence[i] for i in columns) for sequence in sequences]
                matrix, _ = distances(sample)
                sample_tree = build_tree(names, matrix, method)
                # Read memberships directly, independently of branch_key().
                observed = set()
                for branch in sample_tree.get_nonterminals():
                    members = frozenset(leaf.name for leaf in branch.get_terminals())
                    if rooted:
                        if 1 < len(members) < 5:
                            observed.add(members)
                    else:
                        other = frozenset(names) - members
                        if min(len(members), len(other)) >= 2:
                            observed.add(min((members, other), key=lambda group: (len(group), sorted(group))))
                for group in observed:
                    counts[group] = counts.get(group, 0) + 1
            from bootstrap import branch_key
            for branch in tree.get_nonterminals():
                key = branch_key(tree, branch, rooted)
                if key is not None:
                    self.assertAlmostEqual(branch.confidence, counts.get(key, 0) * 100 / 30)
            repeated, repeated_alternatives = bootstrap_support(names, sequences, method, 30, 7)
            self.assertEqual(alternatives, repeated_alternatives)
            self.assertEqual([branch.confidence for branch in tree.find_clades()],
                             [branch.confidence for branch in repeated.find_clades()])

    def test_invalid_replicates(self):
        with self.assertRaises(ValueError):
            bootstrap_support(list('ABC'), ['AAA'] * 3, 'nj', 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
