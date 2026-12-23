"""Benchmark 8 bảng cho mediator-lab. Chạy: python3 -m benchmarks.bench"""

import random
import time
from collections import Counter
from fractions import Fraction

from mediator.core import (
    census_codependent, census_equilibrium, census_rank, census_sparse_rows,
    classify, cyclic_matrix, det_bareiss,
    essentiality_census, matmul, positive_solution_exists, rank,
    sign_matrices, solve_unique,
)


def pct(a, b):
    return f"{100.0 * a / b:.2f}%" if b else "n/a"


def table1_rank_census():
    print("## Bảng 1 — Census rank ma trận dấu n chủng x m mediator")
    print("| n | m | tổng mẫu | phân phối rank | rank đầy đủ |")
    print("|---|---|---|---|---|")
    for n, m in [(2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (4, 2)]:
        dist = census_rank(n, m)
        total = sum(dist.values())
        full = dist.get(min(n, m), 0)
        dist_s = ", ".join(f"r{r}:{dist[r]}" for r in sorted(dist))
        print(f"| {n} | {m} | {total} | {dist_s} | {pct(full, total)} |")
    rng = random.Random(20261224)
    for n, m in [(3, 4), (4, 3), (4, 4)]:
        trials = 20000
        dist = Counter()
        for _ in range(trials):
            A = [[rng.choice((-1, 0, 1)) for _ in range(m)] for _ in range(n)]
            dist[rank(A)] += 1
        full = dist.get(min(n, m), 0)
        dist_s = ", ".join(f"r{r}:{dist[r]}" for r in sorted(dist))
        print(f"| {n} | {m} | {trials} (mẫu seed) | {dist_s} | {pct(full, trials)} |")
    print()


def table2_codependent_patterns():
    print("## Bảng 2 — Mẫu dấu đồng phụ thuộc: m < n có tồn tại không?")
    print("| n | m | mẫu đồng phụ thuộc | tổng | tỉ lệ |")
    print("|---|---|---|---|---|")
    for n, m in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (3, 4),
                 (4, 2), (4, 3), (4, 4)]:
        good, total = census_codependent(n, m)
        print(f"| {n} | {m} | {good} | {total} | {pct(good, total)} |")
    print()


def table3_equilibrium():
    print("## Bảng 3 — Nhu cầu d có tới được không: phân loại A c = d "
          "(A dấu, d in {0,1}^n khác 0)")
    print("| n | m | cặp (A,d) | vô nghiệm | nghiệm duy nhất | vô số nghiệm |")
    print("|---|---|---|---|---|---|")
    for n, m in [(2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (3, 1)]:
        counts = census_equilibrium(n, m)
        total = sum(counts.values())
        print(f"| {n} | {m} | {total} | {pct(counts['none'], total)} | "
              f"{pct(counts['unique'], total)} | {pct(counts['continuum'], total)} |")
    print()


def table4_cyclic():
    print("## Bảng 4 — Xây dựng vòng tròn chặt m = n và bỏ một mediator/chủng")
    print("| n | det(A) | 2^n - 1 | nghiệm d=1 | bỏ 1 mediator: rank/phân loại | "
          "bỏ 1 chủng: rank/phân loại |")
    print("|---|---|---|---|---|---|")
    for n in range(2, 9):
        A = cyclic_matrix(n)
        d = [1] * n
        sol = solve_unique(A, d)
        sol_s = ",".join(str(x) for x in sol)
        drop_med = [row[:-1] for row in A]
        drop_strain = A[:-1]
        print(f"| {n} | {det_bareiss(A)} | {2 ** n - 1} | ({sol_s}) | "
              f"{rank(drop_med)}/{classify(drop_med, d)} | "
              f"{rank(drop_strain)}/{classify(drop_strain, d[:-1])} |")
    print()


def table5_jacobian():
    print("## Bảng 5 — Jacobian hợp thành J = A P: nullity (hướng trung tính)")
    print("| n | m | cách đếm | phân phối nullity | nullity >= n-m |")
    print("|---|---|---|---|---|")
    # census n=2, m=1
    dist = Counter()
    total = 0
    for A in sign_matrices(2, 1):
        for P in sign_matrices(1, 2):
            dist[2 - rank(matmul(A, P))] += 1
            total += 1
    dist_s = ", ".join(f"null{k}:{dist[k]}" for k in sorted(dist))
    ge = sum(v for k, v in dist.items() if k >= 1)
    print(f"| 2 | 1 | census {total} | {dist_s} | {pct(ge, total)} |")
    rng = random.Random(20261224)
    for n, m in [(3, 2), (3, 3), (4, 2), (4, 4)]:
        trials = 20000
        dist = Counter()
        for _ in range(trials):
            A = [[rng.choice((-1, 0, 1)) for _ in range(m)] for _ in range(n)]
            P = [[rng.choice((-1, 0, 1)) for _ in range(n)] for _ in range(m)]
            dist[n - rank(matmul(A, P))] += 1
        dist_s = ", ".join(f"null{k}:{dist[k]}" for k in sorted(dist))
        ge = sum(v for k, v in dist.items() if k >= n - m)
        print(f"| {n} | {m} | mẫu seed {trials} | {dist_s} | {pct(ge, trials)} |")
    print()


def table6_sparse():
    print("## Bảng 6 — Mỗi chủng chạm đúng k mediator: tỉ lệ rank đầy đủ")
    print("| n | m | k | rank đầy đủ | tổng | tỉ lệ |")
    print("|---|---|---|---|---|---|")
    for n, m, k in [(3, 3, 1), (3, 3, 2), (3, 3, 3), (4, 3, 2), (3, 2, 1),
                    (3, 2, 2)]:
        full, total = census_sparse_rows(n, m, k)
        print(f"| {n} | {m} | {k} | {full} | {total} | {pct(full, total)} |")
    print()


def table7_det_perturbation():
    print("## Bảng 7 — |det| của ma trận dấu 3x3 khả nghịch và nhiễu +-1/2 một ô")
    dist = Counter()
    invertible = []
    for A in sign_matrices(3, 3):
        d = det_bareiss(A)
        if d != 0:
            dist[abs(d)] += 1
            invertible.append(A)
    total = sum(dist.values())
    print("phân phối |det|:", ", ".join(
        f"|det|={k}: {dist[k]} ({pct(dist[k], total)})" for k in sorted(dist)))
    # nhiễu một ô +-1/2: còn khả nghịch? nghiệm d=1 giữ dấu từng thành phần?
    keep_inv = keep_sign = trials = sign_trials = 0
    for A in invertible:
        base = solve_unique(A, [1, 1, 1])
        for i in range(3):
            for j in range(3):
                for delta in (Fraction(1, 2), Fraction(-1, 2)):
                    B = [[Fraction(x) for x in row] for row in A]
                    B[i][j] += delta
                    trials += 1
                    sol = solve_unique(B, [1, 1, 1])
                    if sol is None:
                        continue
                    keep_inv += 1
                    if all(x != 0 for x in base):
                        sign_trials += 1
                        if all((x > 0) == (y > 0) for x, y in zip(sol, base)):
                            keep_sign += 1
    print(f"nhiễu một ô +-1/2 ({trials} ca): còn khả nghịch {pct(keep_inv, trials)}; "
          f"giữ nguyên dấu nghiệm d=1 {pct(keep_sign, sign_trials)} "
          f"({sign_trials} ca nghiệm gốc không có thành phần 0)")
    # nghiệm dương: trong các A khả nghịch, nghiệm d=1 dương hẳn bao nhiêu?
    pos = sum(1 for A in invertible
              if all(x > 0 for x in solve_unique(A, [1, 1, 1])))
    print(f"nghiệm d=(1,1,1) dương hẳn: {pos}/{total} = {pct(pos, total)} "
          f"trong các A khả nghịch")
    print()


def table8_essentiality_positive():
    print("## Bảng 8 — Tính thiết yếu khi bỏ mediator/chủng + nghiệm dương m<n")
    for n, m in [(3, 2), (3, 3), (2, 2)]:
        s = essentiality_census(n, m)
        p = s["patterns"]
        print(f"n={n}, m={m}: {p} mẫu đồng phụ thuộc; mọi mediator đều thiết yếu "
              f"{pct(s['every_mediator_essential'], p)}, có mediator thiết yếu "
              f"{pct(s['some_mediator_essential'], p)}; mọi chủng đều thiết yếu "
              f"{pct(s['every_strain_essential'], p)}, có chủng thiết yếu "
              f"{pct(s['some_strain_essential'], p)}")
    # nghiệm c > 0 cho A c = (1,...,1): census n=3, m=2 và m=3 (Fourier-Motzkin)
    for n, m in [(3, 2), (3, 3), (2, 1), (2, 2)]:
        good = total = 0
        for A in sign_matrices(n, m):
            total += 1
            if positive_solution_exists(A, [1] * n):
                good += 1
        print(f"n={n}, m={m}: tồn tại c>0 với A c=1 ở {good}/{total} = "
              f"{pct(good, total)} ma trận dấu A")
    print()


def main():
    start = time.time()
    table1_rank_census()
    table2_codependent_patterns()
    table3_equilibrium()
    table4_cyclic()
    table5_jacobian()
    table6_sparse()
    table7_det_perturbation()
    table8_essentiality_positive()
    print(f"tổng thời gian benchmark: {time.time() - start:.1f} giây")


if __name__ == "__main__":
    main()
