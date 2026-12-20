# eulgen-lab — Genus định hướng cực đại của đồ thị có hướng Euler, liệt kê chính xác

Mô phỏng chính xác công thức genus cực đại của đồ thị có hướng Euler
lấy cảm hứng từ bài báo Yichao Chen, *The Maximum Orientable Genus of
an Eulerian Digraph* ([arXiv:2612.27829](https://arxiv.org/abs/2612.27829),
nộp 17/12/2026):

- Đồ thị có hướng Euler `D` (đồ thị nền liên thông, bậc vào = bậc ra
  tại mọi đỉnh) có số Betti `beta(D) = m - n + 1`. Với hai chu trình
  Euler `P, Q` xem như hệ chuyển tiếp (transition system), *khuyết
  chẵn lẻ* (parity defect) là `xi(P, Q) = #{v : c_v(P, Q) chẵn}`, trong
  đó `c_v` là số chu trình của `P_v^{-1} Q_v` trên các cung vào `v`;
  đặt `xi_D = min xi(P, Q)`.
- **Theorem 3**: `gamma_M(D) = (beta(D) - 1 - xi_D)/2`, số mặt tối
  thiểu của một nhúng định hướng được là `2 + xi_D`; `D`
  upper-embeddable (đạt cận Euler) khi và chỉ khi `xi_D <= 1`.
- **Corollary 2.3**: ấn định trước các mặt thuận chiều kim đồng hồ
  `P` thì `gamma_M(D | P) = (beta(D) - c(P) - xi(P))/2` với
  `xi(P) = min_Q xi(P, Q)`.
- **Theorem 3.1**: genus của hợp nhất đỉnh cộng thêm
  `floor((k - 1 + s)/2)` so với tổng genus các thành phần, với `s` là
  số phía có khuyết tại đỉnh hợp nhất trong cặp tối ưu (chọn theo
  chẵn lẻ như phát biểu).

## Mô hình

Hai oracle độc lập, đối chiếu lẫn nhau: (1) hệ rotation luân phiên
cung vào/cung ra tại mỗi đỉnh, truy vết mặt bằng dart; (2) cặp chuyển
tiếp `(P, R)` — song ánh cung vào → cung ra cho mặt thuận và mặt
ngược — tương thích khi `R^{-1}P` là một chu trình duy nhất tại mỗi
đỉnh. Lab liệt kê toàn bộ nhúng của các họ nhỏ, toàn bộ đồ thị
2-regular không khuyên `n <= 6` (7.560 đồ thị liên thông tại `n = 6`),
toàn bộ cặp chu trình Euler để tính `xi_D`, đếm chu trình Euler bằng
định lý BEST (định thức nguyên Bareiss), và annealing trên cặp chu
trình Euler cho đồ thị lớn hơn (khởi tạo Hierholzer). Thư viện chuẩn
thuần, mọi số đếm đều nguyên chính xác. Chưa tái lập họ bracelet
`BB/UB` của bài báo (cấu trúc không có trong abstract).

## Phát hiện chính (benchmark 15 bảng)

- **Theorem 3 đúng tuyệt đối ở mọi quy mô liệt kê được**: số mặt tối
  thiểu brute-force bằng `2 + xi_D` trên 13 họ mẫu (bouquet, theta,
  chu trình hai chiều, chu trình có hướng bội, tournament đều,
  `K_4`/`K_{2,3}` hai chiều), trên toàn bộ đồ thị 2-regular liên
  thông `n <= 6`, và trên 300 đồ thị Euler ngẫu nhiên nhỏ (228/300
  upper-embeddable, phân phối `xi` là `{0: 84, 1: 144, 2: 60, 3: 9,
  4: 3}`). Hai oracle cho phân phối số mặt trùng khớp từng số, ví dụ
  bouquet 5 khuyên: 2.880 nhúng, phân phối mặt `{2: 192, 4: 1680,
  6: 1008}`.
- **Chu trình hai chiều là cực trị xấu**: `xi = n - 2`, `gamma_M = 1`
  với mọi `n`, trong khi cận Euler cho genus tới `floor(n/2)`; tỉ số
  `xi/beta = (n-2)/(n+1)` tiến về 1. Trong lớp 2-regular, tại
  `n = 4, 5` các đồ thị không upper-embeddable *chính xác* là các chu
  trình hai chiều có nhãn (3 và 12 đồ thị, đúng `(n-1)!/2`); tại
  `n = 6` xuất hiện thêm tầng `xi = 2` gồm 2.580 đồ thị, tầng cực trị
  `xi = 4` vẫn đúng 60 chu trình hai chiều, và 4.920/7.560 (65%)
  upper-embeddable.
- **Khuyết chu trình và khuyết chẵn lẻ có cùng cực tiểu**: với
  `S(P, Q) = sum_v (c_v - 1)` thì `min S = xi_D` trên mọi họ kiểm
  được, dù từng cặp riêng lẻ `S - xi` là số chẵn không âm và lấy mẫu
  thấy khe hở tới 8 (`K_4` hai chiều); tại `3xC_3` các cặp lấy mẫu
  đều có khe hở `>= 2` trong khi cực tiểu chung bằng 0 — cặp tối ưu
  là hiếm, không phải điển hình.
- **`xi(P, P)` bằng số đỉnh bậc chẵn** `ell`, nên mọi đỉnh bậc lẻ
  kéo theo `xi_D = 0` (upper-embeddable ngay, không cần tìm kiếm).
  Nhưng cận `ell` lỏng xa: tournament 5 đỉnh có `ell = 5` mà
  `xi_D = 1`, chu trình có hướng đôi `2xC_4` có `ell = 4` mà
  `xi_D = 0`, chu trình hai chiều `C_6` có `ell = 6`, `xi_D = 4`.
- **Ấn định mặt thuận tốn genus đo được**: công thức Corollary 2.3
  khớp brute-force trên toàn bộ `P` của bốn họ (216 hệ chuyển tiếp
  tại `3xC_3`, 0 vi phạm), và `P` xấu nhất nâng số mặt tối thiểu từ
  5 lên 7 (`C_5` hai chiều), từ 2 lên 4 (theta 3, `3xC_3`) — ấn định
  trước một mặt Euler xấu có thể mất đúng một genus.
- **Hợp nhất đỉnh: quy tắc sắc hơn "upper"**: trên lưới 81 cặp họ,
  `gamma(hợp nhất) - gamma_1 - gamma_2` bằng 0 đúng 9 lần và bằng 1
  đúng 72 lần, theo quy tắc *0 khi và chỉ khi `xi_1 = xi_2 = 0`* —
  một phía chỉ cần `xi = 1` (vẫn upper-embeddable) đã ép cộng thêm 1.
- **`xi` chỉ phụ thuộc dấu hoán vị từng đỉnh**: số mẫu dấu phân biệt
  của các chu trình Euler tối đa `2^n` và thường nhỏ hơn nhiều — 5.040
  chu trình Euler của bouquet 8 khuyên sụp thành 1 mẫu dấu, 2.880 của
  theta 5 thành 2 mẫu, 256 của `K_4` hai chiều thành 8 mẫu — nhưng
  chu trình hai chiều và tournament không nén được chút nào (số mẫu
  bằng số chu trình Euler). Đây là đường tính `xi_D` nhanh khi số
  chu trình Euler bùng nổ mà `n` còn nhỏ.
- **Khoảng genus là một khoảng nguyên** trên mọi họ liệt kê (tương tự
  định lý Duke), và `2xC_5` là trường hợp suy biến: mọi nhúng đều có
  đúng 3 mặt, genus duy nhất 2 — mọi nhúng đều cực đại.
- **Annealing chạm cực trị khi có cấu trúc, hụt khi ngẫu nhiên**:
  annealing cặp chu trình Euler (phép đổi chỗ/quay 3 ảnh, giữ tính
  Euler kiểm chứng chính xác) đạt `xi = 0` cho circulant/tournament
  bậc lẻ và `xi = 7` đúng cực trị cho `C_9` hai chiều, nhưng trên đồ
  thị ngẫu nhiên `n = 24, m = 72` chỉ xuống `xi <= 6` so với cận
  chẵn lẻ 0 và cận `ell = 12` — khoảng trống giữa tìm kiếm cục bộ và
  cực trị thật còn nguyên, đúng tinh thần hai câu hỏi mở của bài báo
  (đặc trưng trực tiếp `xi_D = 0`, biểu diễn qua lát cắt kiểu Xuong).

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 28 test
python3 benchmarks/bench_eulgen.py         # 15 bảng kiểm chứng
```

## English summary

Exact simulation of the maximum orientable genus of Eulerian digraphs
(arXiv:2612.27829). Two independent oracles — alternating rotation
systems with dart face tracing, and compatible transition pairs —
give identical face distributions, and the minimum face count equals
`2 + xi_D` on every family tested, on all connected 2-regular
digraphs with `n <= 6` (7,560 at `n = 6`), and on 300 random small
Eulerian digraphs. Bidirected cycles are the extremal bad case
(`xi = n - 2`, `gamma_M = 1` for all `n`) and are exactly the
non-upper-embeddable 2-regular digraphs at `n = 4, 5`; at `n = 6` a
middle layer `xi = 2` of 2,580 digraphs appears. The cycle defect
`sum_v (c_v - 1)` and the parity defect `xi` have the same minimum
although individual pairs differ by an even gap up to 8 in samples.
Since `xi(P, P)` counts even-degree vertices, all-odd degree implies
upper-embeddable, but that bound is loose (tournament on 5 vertices:
`ell = 5`, `xi_D = 1`). Prescribing a bad clockwise Euler face costs
exactly one genus in the worst cases tested; vertex amalgamation
adds 0 iff both sides have `xi = 0` and 1 otherwise on an 81-pair
grid, sharper than upper-embeddability. Finally, `xi` depends only
on per-vertex permutation signs: 5,040 Eulerian circuits of the
8-loop bouquet collapse to a single sign pattern, while bidirected
cycles and tournaments do not compress at all. Standard library only.
