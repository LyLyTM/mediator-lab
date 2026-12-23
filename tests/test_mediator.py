import unittest
from fractions import Fraction

from mediator.core import (
    census_codependent, census_equilibrium, census_rank, census_sparse_rows,
    classify, codependent_pattern, cyclic_matrix, det_bareiss,
    essentiality_census, left_nullspace, matmul, nullspace,
    positive_solution_exists, rank, sign_matrices, solve_unique,
)


class TestExactAlgebra(unittest.TestCase):
    def test_rank_basic(self):
        self.assertEqual(rank([[1, 0], [0, 1]]), 2)
        self.assertEqual(rank([[1, 1], [1, 1]]), 1)
        self.assertEqual(rank([[0, 0], [0, 0]]), 0)
        self.assertEqual(rank([[1, 2, 3]]), 1)

    def test_nullspace(self):
        basis = nullspace([[1, 1, 0], [0, 1, 1]])
        self.assertEqual(len(basis), 1)
        v = basis[0]
        self.assertEqual(v[0] + v[1], 0)
        self.assertEqual(v[1] + v[2], 0)

    def test_left_nullspace(self):
        basis = left_nullspace([[1, 0], [0, 1], [1, 1]])
        self.assertEqual(len(basis), 1)
        y = basis[0]
        self.assertEqual(y[0] + y[2], 0)
        self.assertEqual(y[1] + y[2], 0)

    def test_det_bareiss(self):
        self.assertEqual(det_bareiss([[2, -1], [-1, 2]]), 3)
        self.assertEqual(det_bareiss([[0, 1], [1, 0]]), -1)
        self.assertEqual(det_bareiss([[1, 1], [1, 1]]), 0)
        self.assertEqual(det_bareiss([[1, 2, 3], [4, 5, 6], [7, 8, 10]]), -3)

    def test_classify(self):
        self.assertEqual(classify([[1, 0], [0, 1]], [1, 1]), "unique")
        self.assertEqual(classify([[1, 1], [1, 1]], [1, 0]), "none")
        kind, dim = classify([[1, 1], [1, 1]], [1, 1])
        self.assertEqual((kind, dim), ("continuum", 1))

    def test_solve_unique(self):
        self.assertEqual(solve_unique([[2, 0], [0, 4]], [1, 1]),
                         (Fraction(1, 2), Fraction(1, 4)))
        self.assertIsNone(solve_unique([[1, 1], [1, 1]], [1, 1]))

    def test_matmul_rank_bound(self):
        # rank(A P) <= m luôn đúng: bóng tuyến tính của cận m >= n
        for A in sign_matrices(2, 1):
            for P in sign_matrices(1, 2):
                self.assertLessEqual(rank(matmul(A, P)), 1)


class TestPositiveSolution(unittest.TestCase):
    def test_identity(self):
        self.assertTrue(positive_solution_exists([[1, 0], [0, 1]], [1, 1]))

    def test_negative_demand(self):
        self.assertFalse(positive_solution_exists([[1, 0], [0, 1]], [1, -1]))

    def test_continuum_positive(self):
        # c1 + c2 = 1 có nghiệm dương hẳn
        self.assertTrue(positive_solution_exists([[1, 1]], [1]))

    def test_boundary_only(self):
        # c1 = 1, c1 + c2 = 1 ép c2 = 0: không dương hẳn
        self.assertFalse(positive_solution_exists([[1, 0], [1, 1]], [1, 1]))

    def test_inconsistent(self):
        self.assertFalse(positive_solution_exists([[1], [1]], [1, 2]))


class TestCensus(unittest.TestCase):
    def test_rank_census_totals(self):
        dist = census_rank(2, 2)
        self.assertEqual(sum(dist.values()), 81)
        # ma trận dấu 2x2 khả nghịch: đếm tay qua det != 0
        inv = sum(1 for A in sign_matrices(2, 2) if det_bareiss(A) != 0)
        self.assertEqual(dist[2], inv)

    def test_m_less_n_demand_usually_unreachable(self):
        # m < n: hệ quá xác định, phần lớn nhu cầu d không tới được; nhưng
        # khi nhất quán và rank(A) = m thì c vẫn duy nhất.
        counts = census_equilibrium(3, 2)
        total = sum(counts.values())
        self.assertGreater(counts["none"] / total, 0.5)
        self.assertGreater(counts["unique"], 0)
        counts_sq = census_equilibrium(3, 3)
        total_sq = sum(counts_sq.values())
        self.assertLess(counts_sq["none"] / total_sq,
                        counts["none"] / total)

    def test_unique_solution_exists_when_m_equals_n(self):
        counts = census_equilibrium(2, 2)
        self.assertGreater(counts["unique"], 0)

    def test_codependent_pattern_examples(self):
        # vòng tròn 2 chủng 2 mediator
        self.assertTrue(codependent_pattern([[1, -1], [-1, 1]]))
        # tự sản tự tiêu không tính là đồng phụ thuộc chéo
        self.assertFalse(codependent_pattern([[1, -1], [1, -1]]))
        # mediator không ai tiêu thụ
        self.assertFalse(codependent_pattern([[1, 1], [-1, 1]]))

    def test_codependent_census_weighting(self):
        # đối chiếu gom loại hàng với liệt kê thẳng ở cỡ nhỏ
        for n, m in [(2, 2), (3, 2)]:
            good, total = census_codependent(n, m)
            brute_total = 0
            brute_good = 0
            for S in sign_matrices(n, m):
                brute_total += 1
                if codependent_pattern(S):
                    brute_good += 1
            self.assertEqual((good, total), (brute_good, brute_total))

    def test_sparse_rows_k1(self):
        # k=1, n=m=3: rank đầy đủ iff các cột chạm là hoán vị: 3! * 2^3 = 48
        full, total = census_sparse_rows(3, 3, 1)
        self.assertEqual(total, 216)
        self.assertEqual(full, 48)

    def test_essentiality_counts_consistent(self):
        s = essentiality_census(2, 2)
        self.assertGreater(s["patterns"], 0)
        self.assertLessEqual(s["every_mediator_essential"],
                             s["some_mediator_essential"])
        self.assertLessEqual(s["some_mediator_essential"], s["patterns"])


class TestCyclicConstruction(unittest.TestCase):
    def test_det_formula(self):
        for n in range(2, 9):
            self.assertEqual(det_bareiss(cyclic_matrix(n)), 2 ** n - 1)

    def test_positive_solution_ones(self):
        for n in range(2, 7):
            sol = solve_unique(cyclic_matrix(n), [1] * n)
            self.assertEqual(sol, tuple(Fraction(1) for _ in range(n)))

    def test_drop_mediator_loses_rank(self):
        for n in range(2, 7):
            A = cyclic_matrix(n)
            drop = [row[:-1] for row in A]
            self.assertEqual(rank(drop), n - 1)
            self.assertNotEqual(classify(drop, [1] * n), "unique")

    def test_drop_strain_continuum(self):
        for n in range(2, 7):
            A = cyclic_matrix(n)[:-1]
            kind, dim = classify(A, [1] * (n - 1))
            self.assertEqual((kind, dim), ("continuum", 1))


if __name__ == "__main__":
    unittest.main()
