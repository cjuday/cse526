"""Verify distances, rejection cases, and branch distances against independent references."""
import random
import unittest
import tempfile
from pathlib import Path

from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from pipeline import build_tree, distances, read_alignment


class Verification(unittest.TestCase):
    def test_invalid_alignments(self):
        examples = ['>A\nAAA\n>B\nAAA\n',
                    '>A\nAAA\n>A\nAAA\n>C\nAAA\n',
                    '>A\nAAA\n>B\nAA\n>C\nAAA\n',
                    '>A\nAA!\n>B\nAAA\n>C\nAAA\n']
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'invalid.fasta'
            for contents in examples:
                path.write_text(contents, encoding='utf-8')
                with self.subTest(contents=contents), self.assertRaises(ValueError):
                    read_alignment(path)

    def test_pairwise_deletion(self):
        matrix, counts = distances(['ACGN-', 'ATGTA'])
        self.assertAlmostEqual(matrix[0][1], 1 / 3)
        self.assertEqual(counts[0][1], 3)
        with self.assertRaises(ValueError):
            distances(['NNN', 'AAA'])

    def test_toy_expected_distances(self):
        names, sequences = read_alignment(Path(__file__).parent / 'data/toy.fasta')
        matrix, _ = distances(sequences)
        self.assertAlmostEqual(matrix[0][1], 0.05)
        self.assertAlmostEqual(matrix[0][4], 0.5)
        self.assertAlmostEqual(matrix[2][3], 0.05)
        self.assertEqual(names, list('ABCDE'))

    def test_additive_nj(self):
        names = list('ABCD')
        matrix = [[0, 2, 6, 6], [2, 0, 6, 6], [6, 6, 0, 2], [6, 6, 2, 0]]
        tree = build_tree(names, matrix, 'nj')
        for i in range(4):
            for j in range(i):
                self.assertAlmostEqual(tree.distance(names[i], names[j]), matrix[i][j])

    def test_against_biopython(self):
        # Continuous random distances avoid exact ties and exercise unequal cluster sizes.
        rng = random.Random(42)
        for n in range(3, 10):
            names = [f'S{i}' for i in range(n)]
            for repeat in range(10):
                matrix = [[0.0] * n for _ in range(n)]
                for i in range(n):
                    for j in range(i):
                        matrix[i][j] = matrix[j][i] = rng.uniform(0.01, 1)
                reference_matrix = DistanceMatrix(names, [row[:i + 1] for i, row in enumerate(matrix)])
                for method in ('nj',):
                    with self.subTest(n=n, repeat=repeat, method=method):
                        actual = build_tree(names, matrix, method)
                        expected = getattr(DistanceTreeConstructor(), method)(reference_matrix)
                        for i in range(n):
                            for j in range(i):
                                self.assertAlmostEqual(actual.distance(names[i], names[j]),
                                                       expected.distance(names[i], names[j]), places=10)

                # Independent UPGMA oracle recomputes every cluster distance from
                # original leaf pairs instead of using the update recurrence.
                groups = [{i} for i in range(n)]
                expected_pairs = {}
                while len(groups) > 1:
                    candidates = [(a, b) for a in range(len(groups)) for b in range(a + 1, len(groups))]
                    def average(pair):
                        first, second = (groups[index] for index in pair)
                        return sum(matrix[i][j] for i in first for j in second) / (len(first) * len(second))
                    a, b = min(candidates, key=average)
                    value = average((a, b))
                    for i in groups[a]:
                        for j in groups[b]:
                            expected_pairs[tuple(sorted((i, j)))] = value
                    merged = groups[a] | groups[b]
                    groups = [group for index, group in enumerate(groups) if index not in (a, b)] + [merged]
                actual = build_tree(names, matrix, 'upgma')
                for (i, j), value in expected_pairs.items():
                    self.assertAlmostEqual(actual.distance(names[i], names[j]), value, places=10)


if __name__ == '__main__':
    unittest.main(verbosity=2)
