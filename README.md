# mediator-lab

Census exact cho câu hỏi: một consortium vi sinh đồng phụ thuộc gồm `n`
chủng trao đổi qua `m` chất trung gian (mediator) khuếch tán cần tối thiểu
bao nhiêu mediator?

Điểm xuất phát là abstract của Fuegger, Nowak & Vincent, *Brief
Announcement: On the Linearity of the Number of Mediators of Co-dependent
Microbial Consortia* (arXiv:2612.37104, nộp 22/12/2026): consortium đồng
phụ thuộc (mỗi chủng chỉ phát triển được khi mọi chủng đều phát triển
được), tương tác chỉ qua mediator, không xét cấu hình suy giảm/dao động,
thì cần `m >= n` và cận này chặt mọi `n` (khẳng định của tác giả).

Lab này **chỉ đọc abstract**, không tái lập mô hình chemical reaction
network, chứng minh hay xây dựng chặt của tác giả. Thay vào đó lab tự định
nghĩa mô hình đồ chơi tuyến tính/dấu và census exact bằng `Fraction`/số
nguyên, thư viện chuẩn thuần:

- Ma trận dấu `S` (`n x m`), `S[i][j] in {-1, 0, 1}`: `+1` chủng `i` sản
  xuất mediator `j`, `-1` tiêu thụ/cần, `0` không liên quan. Mẫu *đồng phụ
  thuộc* (định nghĩa của lab): mỗi chủng tiêu thụ ít nhất một mediator do
  chủng khác sản xuất, sản xuất ít nhất một mediator do chủng khác tiêu
  thụ, và mỗi mediator đều có chủng sản xuất lẫn chủng tiêu thụ.
- Cân bằng tuyến tính `A c = d`: tập tốc độ tăng trưởng tới được `{A c}` là
  không gian con chiều `<= m` của `R^n`.
- Jacobian hợp thành `J = A P` (`P`: mediator theo chủng) có
  `rank <= m`; cân bằng cô lập của động lực học chủng đòi `J` khả nghịch,
  tức `m >= n` — bóng tuyến tính của cận trong abstract.
- Nghiệm dương hẳn `c > 0` kiểm exact bằng Fourier–Motzkin hữu tỉ.

## Phát hiện chính (benchmark 8 bảng, ~50 giây)

- **Mẫu dấu đồng phụ thuộc không tự nó ép `m >= n`.** Census toàn bộ:
  `n=3, m=2` vẫn có 6 mẫu đồng phụ thuộc; `n=4, m=3` có 10.122 mẫu
  (1,90%). Chỉ `m=1` là bất khả thi với mọi `n >= 2` đã census. Vậy cận
  `m >= n` phải đến từ động lực học/cấu hình không suy giảm, không phải từ
  cấu trúc sản xuất–tiêu thụ đơn thuần. Số mẫu đối xứng chuyển vị:
  `(n,m)=(3,4)` và `(4,3)` đều đúng 10.122.
- **Khi `m < n`, nhu cầu tăng trưởng phần lớn không tới được.** Census
  `A c = d` với `A` dấu, `d in {0,1}^n` khác 0: vô nghiệm 74,92%
  (`n=3, m=2`) và 92,59% (`n=3, m=1`), so với 28,75% khi `m = n = 3`.
  Lưu ý khi hệ nhất quán và `rank(A) = m` thì `c` vẫn duy nhất — cái mất
  khi `m < n` là tính tới được của `d` và tính cô lập của cân bằng chủng,
  không phải tính duy nhất của nồng độ mediator.
- **Jacobian hợp thành luôn để lại hướng trung tính khi `m < n`, và ngay cả
  `m = n` cũng thường suy biến ở mức dấu.** Nullity `>= n - m` trong
  100% census/mẫu; nhưng với `m = n = 3`, 64,4% cặp dấu `(A, P)` vẫn có
  nullity `>= 1` (mẫu seed 20.000) — cận chặt không có nghĩa mẫu dấu ngẫu
  nhiên đạt được nó.
- **Xây dựng vòng tròn chặt `m = n` của lab:** `A[i][i] = 2`,
  `A[i][(i+1) mod n] = -1` có `det = 2^n - 1`, nghiệm `d = 1` là
  `c = (1, ..., 1)` dương hẳn. Bỏ một mediator: rank tụt còn `n - 1` và
  `d = 1` thành vô nghiệm; bỏ một chủng: hệ thành vô số nghiệm 1 chiều.
- **Nghiệm dương hẳn là hiếm và hiếm hơn khi `m < n`.** Tồn tại `c > 0`
  với `A c = 1` ở 6,04% ma trận dấu `3x3` nhưng chỉ 3,16% ma trận `3x2`;
  trong các `A` `3x3` khả nghịch, nghiệm `d = (1,1,1)` dương hẳn chỉ
  5,49%.
- **Mật độ tương tác tối ưu ở giữa.** Mỗi chủng chạm đúng `k` mediator
  (`n = m = 3`, census): tỉ lệ rank đầy đủ `k=1`: 22,22% (đúng `3!·2^3`),
  `k=2`: 44,44%, `k=3`: 37,50% — chạm mọi mediator thua chạm đúng hai.
- **Tính thiết yếu:** mọi mẫu đồng phụ thuộc `3x3` đều có ít nhất một
  mediator thiết yếu và ít nhất một chủng thiết yếu (bỏ đi là phá đồng phụ
  thuộc); 54,79% mẫu mà *mọi* mediator đều thiết yếu, và đúng 54,79% cho
  chủng (đối xứng chuyển vị). Ở `n=3, m=2`, cả 6 mẫu đều có mọi mediator
  thiết yếu nhưng không mẫu nào có mọi chủng thiết yếu.
- **Định thức nhỏ nhưng bền:** ma trận dấu `3x3` khả nghịch có `|det| = 1`
  ở 58,94% trường hợp; nhiễu một ô `±1/2` vẫn giữ khả nghịch 98,92% và giữ
  nguyên dấu nghiệm `d = 1` ở 97,97% ca.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench             # 8 bảng, ~50 giây
```

## English summary

Exact census lab inspired by the abstract of arXiv:2612.37104 (co-dependent
microbial consortia need at least as many diffusible mediators as strains).
Only the abstract was read; the authors' reaction-network model and proof
are not reproduced. In this lab's self-defined sign/linear toy model:
co-dependent sign patterns already exist for `m < n` (e.g. 6 patterns for
3 strains and 2 mediators), so the `m >= n` bound must come from dynamics
rather than production/consumption structure alone; for `m < n` most growth
demands are unreachable (74.92% inconsistent at `n=3, m=2` vs 28.75% at
`m=n=3`); the composite Jacobian `J = A P` always has nullity `>= n - m`,
yet even at `m = n = 3` about 64% of sign pairs are still singular; a cyclic
tight construction has determinant `2^n - 1` and loses solvability when one
mediator is removed. Pure standard library, exact `Fraction` arithmetic.

## Giấy phép

MIT.
