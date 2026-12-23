"""mediator-lab: census exact cho bài toán số chất trung gian của consortium.

Mô hình đồ chơi tự định nghĩa (chỉ đọc abstract arXiv:2612.37104, không tái
lập chứng minh/mô hình reaction network của tác giả):

- n chủng, m chất trung gian (mediator) khuếch tán.
- Ma trận dấu S (n x m), S[i][j] in {-1, 0, 1}: +1 chủng i sản xuất mediator
  j, -1 chủng i tiêu thụ/cần mediator j, 0 không liên quan.
- Cân bằng tuyến tính: A c = d, A là ma trận dấu n x m (hệ số tăng trưởng
  của chủng theo nồng độ mediator c), d là nhu cầu. Tập tốc độ tăng trưởng
  tới được {A c} là không gian con chiều <= m của R^n: khi m < n, nhu cầu
  generic không tới được (hệ quá xác định), dù c vẫn có thể duy nhất khi
  hệ nhất quán.
- Jacobian hợp thành J = A P (P: mediator theo chủng) có rank <= m, nên
  cân bằng cô lập của động lực học chủng (J khả nghịch) đòi m >= n, và
  m < n để lại ít nhất n - m hướng trung tính (nullity). Đây là bóng tuyến
  tính của cận m >= n trong abstract.

Mọi phép tính exact bằng Fraction / số nguyên, thư viện chuẩn thuần.
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial

SIGNS = (-1, 0, 1)


# ---------------------------------------------------------------- đại số exact

def rref(mat):
    """Dạng bậc thang rút gọn exact. Trả (hàng khác 0, danh sách cột pivot)."""
    a = [[Fraction(x) for x in row] for row in mat]
    rows = len(a)
    cols = len(a[0]) if rows else 0
    pivots = []
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if a[i][c] != 0), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        pv = a[r][c]
        a[r] = [x / pv for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return a[:r], pivots


def rank(mat):
    return len(rref(mat)[1])


def nullspace(mat):
    """Cơ sở exact của {x : mat x = 0} (danh sách vector Fraction)."""
    rows = len(mat)
    cols = len(mat[0]) if rows else 0
    rr, pivots = rref(mat)
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * cols
        v[f] = Fraction(1)
        for row, p in zip(rr, pivots):
            v[p] = -row[f]
        basis.append(tuple(v))
    return basis


def left_nullspace(mat):
    """Cơ sở exact của {y : y^T mat = 0}."""
    if not mat:
        return []
    return nullspace([list(col) for col in zip(*mat)])


def det_bareiss(mat):
    """Định thức exact của ma trận vuông nguyên (Bareiss, có đổi hàng)."""
    n = len(mat)
    a = [[int(x) for x in row] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if piv is None:
                return 0
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1] if n else 1


def classify(A, d):
    """Phân loại nghiệm A c = d: 'none' | 'unique' | ('continuum', dim)."""
    m = len(A[0]) if A else 0
    for y in left_nullspace(A):
        if sum(yi * di for yi, di in zip(y, d)) != 0:
            return "none"
    r = rank(A)
    if r == m:
        return "unique"
    return ("continuum", m - r)


def solve_unique(A, d):
    """Nghiệm exact khi A vuông khả nghịch; None nếu không."""
    n = len(A)
    aug = [list(A[i]) + [d[i]] for i in range(n)]
    rr, pivots = rref(aug)
    if pivots != list(range(n)):
        return None
    return tuple(row[n] for row in rr)


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


# ------------------------------------------------- khả thi dương (Fourier-Motzkin)

def positive_solution_exists(A, d):
    """Có tồn tại c > 0 (mọi thành phần) sao cho A c = d không? Exact.

    Fourier-Motzkin trên các bất đẳng thức coeffs.x >= rhs (strict: > rhs).
    Chỉ dùng cho hệ nhỏ (n, m <= 3) trong lab này.
    """
    m = len(A[0]) if A else 0
    # bất đẳng thức: (coeffs tuple Fraction độ dài m, rhs, strict)
    ineqs = []
    for row, di in zip(A, d):
        coeffs = tuple(Fraction(x) for x in row)
        ineqs.append((coeffs, Fraction(di), False))
        ineqs.append((tuple(-x for x in coeffs), Fraction(-di), False))
    for j in range(m):  # c_j > 0
        e = tuple(Fraction(1) if k == j else Fraction(0) for k in range(m))
        ineqs.append((e, Fraction(0), True))

    for var in range(m):
        pos, neg, rest = [], [], []
        for coeffs, rhs, strict in ineqs:
            a = coeffs[var]
            if a > 0:
                pos.append((coeffs, rhs, strict))
            elif a < 0:
                neg.append((coeffs, rhs, strict))
            else:
                rest.append((coeffs, rhs, strict))
        new = list(rest)
        for cp, rp, sp in pos:
            for cn, rn, sn in neg:
                # cp[var]*x + ... >= rp ; cn[var]*x + ... >= rn (cn[var] < 0)
                # khử x: (-cn[var])*(bất đẳng thức pos) + cp[var]*(neg)
                fp, fn = -cn[var], cp[var]
                coeffs = tuple(fp * cp[k] + fn * cn[k] for k in range(m))
                new.append((coeffs, fp * rp + fn * rn, sp or sn))
        # bỏ trùng lặp để giữ hệ nhỏ
        ineqs = list(dict.fromkeys(new))
        if len(ineqs) > 4000:
            raise ValueError("Fourier-Motzkin phình quá lớn cho hệ này")
    for coeffs, rhs, strict in ineqs:
        if all(x == 0 for x in coeffs):
            if strict and not (0 > rhs):
                return False
            if not strict and not (0 >= rhs):
                return False
    return True


# ------------------------------------------------------------------ census dấu

def sign_matrices(n, m):
    for flat in product(SIGNS, repeat=n * m):
        yield [list(flat[i * m:(i + 1) * m]) for i in range(n)]


def census_rank(n, m):
    """Phân phối rank của mọi ma trận dấu n x m."""
    dist = {}
    for A in sign_matrices(n, m):
        r = rank(A)
        dist[r] = dist.get(r, 0) + 1
    return dist


def codependent_pattern(S):
    """Mẫu dấu đồng phụ thuộc (định nghĩa đồ chơi của lab):

    - mỗi chủng tiêu thụ >= 1 mediator do chủng KHÁC sản xuất;
    - mỗi chủng sản xuất >= 1 mediator do chủng khác tiêu thụ;
    - mỗi mediator được sản xuất bởi >= 1 chủng và tiêu thụ bởi >= 1 chủng.
    """
    n = len(S)
    m = len(S[0]) if n else 0
    for j in range(m):
        if not any(S[i][j] == 1 for i in range(n)):
            return False
        if not any(S[i][j] == -1 for i in range(n)):
            return False
    for i in range(n):
        consumes_cross = any(
            S[i][j] == -1 and any(S[k][j] == 1 for k in range(n) if k != i)
            for j in range(m))
        produces_cross = any(
            S[i][j] == 1 and any(S[k][j] == -1 for k in range(n) if k != i)
            for j in range(m))
        if not (consumes_cross and produces_cross):
            return False
    return True


def census_codependent(n, m):
    """(số mẫu đồng phụ thuộc, tổng số mẫu) cho ma trận dấu n x m.

    Gom theo loại hàng (đa tập hàng) kèm trọng số đa thức để census được
    cả 3x4 / 4x3 mà không liệt kê 3^12 mẫu.
    """
    row_types = list(product(SIGNS, repeat=m))
    total = 0
    good = 0
    for rows in combinations_with_replacement(row_types, n):
        counts = {}
        for row in rows:
            counts[row] = counts.get(row, 0) + 1
        weight = factorial(n)
        for c in counts.values():
            weight //= factorial(c)
        total += weight
        if codependent_pattern([list(r) for r in rows]):
            good += weight
    return good, total


def census_equilibrium(n, m):
    """Phân loại A c = d trên mọi A dấu n x m và mọi d in {0,1}^n \\ {0}.

    Trả dict đếm theo 'none' / 'unique' / 'continuum'.
    """
    demands = [d for d in product((0, 1), repeat=n) if any(d)]
    counts = {"none": 0, "unique": 0, "continuum": 0}
    for A in sign_matrices(n, m):
        left = left_nullspace(A)
        r = rank(A)
        for d in demands:
            if any(sum(yi * di for yi, di in zip(y, d)) != 0 for y in left):
                counts["none"] += 1
            elif r == m:
                counts["unique"] += 1
            else:
                counts["continuum"] += 1
    return counts


def cyclic_matrix(n):
    """Xây dựng vòng tròn chặt m = n: A[i][i] = 2, A[i][(i+1) mod n] = -1."""
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 2
        A[i][(i + 1) % n] = -1
    return A


def census_sparse_rows(n, m, k):
    """Mọi ma trận n x m mà mỗi hàng có đúng k phần tử khác 0 (dấu +-1).

    Trả (số ma trận rank đầy đủ min(n,m), tổng số).
    """
    row_options = []
    for cols in combinations(range(m), k):
        for signs in product((-1, 1), repeat=k):
            row = [0] * m
            for c, s in zip(cols, signs):
                row[c] = s
            row_options.append(row)
    full = 0
    total = 0
    target = min(n, m)
    for rows in product(row_options, repeat=n):
        total += 1
        if rank([list(r) for r in rows]) == target:
            full += 1
    return full, total


def essentiality_census(n, m):
    """Trong các mẫu đồng phụ thuộc n x m: tỉ lệ mà bỏ bất kỳ mediator nào
    (mọi lựa chọn) cũng phá đồng phụ thuộc, và tương tự bỏ bất kỳ chủng nào.
    """
    stats = {"patterns": 0, "every_mediator_essential": 0,
             "some_mediator_essential": 0, "every_strain_essential": 0,
             "some_strain_essential": 0}
    for S in sign_matrices(n, m):
        if not codependent_pattern(S):
            continue
        stats["patterns"] += 1
        med_breaks = []
        for j in range(m):
            sub = [[S[i][k] for k in range(m) if k != j] for i in range(n)]
            med_breaks.append(not codependent_pattern(sub))
        strain_breaks = []
        for i in range(n):
            sub = [S[k] for k in range(n) if k != i]
            strain_breaks.append(not codependent_pattern(sub))
        if all(med_breaks):
            stats["every_mediator_essential"] += 1
        if any(med_breaks):
            stats["some_mediator_essential"] += 1
        if all(strain_breaks):
            stats["every_strain_essential"] += 1
        if any(strain_breaks):
            stats["some_strain_essential"] += 1
    return stats
