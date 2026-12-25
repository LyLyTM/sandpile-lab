# sandpile-lab

Mô hình **abelian sandpile** (chip-firing có sink toàn cục) trên đồ thị hữu
hạn, tính toán **exact** bằng số nguyên và `Fraction` — thư viện chuẩn
Python thuần, không phụ thuộc ngoài.

> English summary: exact-arithmetic laboratory for the abelian sandpile on
> finite graphs with a global sink: sandpile group structure (identity,
> element orders, exponent), Dhar's burning test checked against the group
> orbit by complete census, Kirchhoff's spanning-tree count via a Bareiss
> determinant, avalanche size/duration censuses over all recurrent
> configurations, the least-action odometer checked by brute force, grid
> identity patterns, sink placement, and closed (sink-free) chip-firing as
> an ablation. All numbers below are exact.

## Mô hình

Đồ thị có một đỉnh **sink** đặc biệt. Cấu hình gán số chip nguyên không âm
cho mỗi đỉnh không phải sink. Đỉnh `v` có `deg(v)` cạnh (kể cả cạnh tới
sink và cạnh song song) là *không ổn định* khi giữ ít nhất `deg(v)` chip;
**topple** `v` gửi một chip dọc mỗi cạnh, chip gửi vào sink biến mất.
**Stabilization** lặp topple tới khi mọi đỉnh ổn định
(`0 <= c(v) <= deg(v)-1`).

Các họ đồ thị: path, star, cycle + sink, complete `K_n` + sink (đồ thị đầy
đủ là `K_{n+1}`), wheel, lưới `rows x cols` (sink hấp thụ chip rời hình chữ
nhật, mỗi ô bậc 4), Petersen + sink, cây nhị phân.

## Phát hiện chính (exact, kiểm chứng bằng census đầy đủ)

- **Nhóm sandpile và Kirchhoff.** Số cấu hình recurrent bằng đúng số cây
  khung (định thức Bareiss của Laplacian rút gọn) ở mọi họ đã kiểm:
  path/star/cây nhị phân cho nhóm tầm thường (1 phần tử), cycle `C8` cho 8,
  `K3/K4/K5 + sink` cho 16/125/1296, wheel5 cho 121, lưới 2x2 cho 192,
  lưới 2x3 cho 2415, lưới 3x3 cho 100352, Petersen cho 2000.
- **Burning test của Dhar khớp quỹ đạo nhóm từng cấu hình** trong census
  toàn bộ cấu hình ổn định (tới 262144 cấu hình ở lưới 3x3, trong đó
  recurrent chiếm đúng 49/128). Tỉ lệ recurrent sụp theo họ: lưới 2x2 là
  3/4, `K4+sink` là 125/256, cycle8 chỉ 1/48, Petersen chỉ 500/19683.
- **Cấu trúc nhóm rất khác nhau giữa các họ.** Lưới 2x3 là nhóm **cyclic**
  cấp 2415 (exponent = 2415, 1056 phần tử sinh); cycle cũng cyclic.
  Ngược lại `K4+sink` cấp 125 nhưng exponent chỉ 5 (mọi phần tử khác đơn
  vị đều cấp 5), wheel5 cấp 121 exponent 11, Petersen cấp 2000 exponent
  10, lưới 2x2 cấp 192 exponent 24. Đơn vị cộng một chip ở góc lưới 2x3
  có cấp 2415 (là phần tử sinh), ở giữa cạnh dài chỉ cấp 161.
- **Tính abelian + least action.** Cấu hình cuối và odometer (số lần
  topple từng đỉnh) không phụ thuộc thứ tự topple: 720 kiểm tra thứ tự
  (đầu/cuối/ngẫu nhiên) trên 4 họ, 0 bất đồng. Brute-force các vector
  `u` khả thi (`c - L u` ổn định, hộp `cand_i <= u_i+1`) cho thấy `u` khả thi **không duy nhất**
  (ví dụ cycle4, `c=(0,0,0,2)`: cả `(0,0,0,1)` và `(1,1,1,2)` đều khả
  thi) nhưng odometer là phần tử **cực tiểu từng tọa độ** của tập khả thi.
- **Avalanche trên census recurrent đầy đủ.** Thêm 1 chip vào cấu hình
  recurrent ngẫu nhiên đều và đỉnh ngẫu nhiên đều: kích thước avalanche
  trung bình exact là 1/2 (lưới 2x2), 13/21 (lưới 2x3), đúng **1**
  (`K4+sink`), nhưng 53/4 = 13,25 ở cycle8 — một cạnh sink duy nhất làm
  avalanche dài hơn hẳn. Theo đỉnh: lưới 2x3 góc 4/7, giữa cạnh 5/7;
  cycle8 đỉnh đối diện sink trung bình 16, đỉnh gắn sink chỉ 8; wheel5
  vành 7, hub 6. Xác suất không topple lần nào: `K4+sink` 3/5, lưới 2x2
  17/24, cycle8 chỉ 7/64.
- **Identity trên lưới đối xứng dihedral hoàn toàn** (kiểm tới 10x10).
  Mẫu 5x5:

  ```
  2 3 2 3 2
  3 2 1 2 3
  2 1 0 1 2
  3 2 1 2 3
  2 3 2 3 2
  ```

  Lưới chẵn không có ô 0 ở tâm kiểu lưới lẻ: 4x4 chỉ gồm 2 và 3, 6x6 gồm
  {1: 8, 2: 20, 3: 8}; 3x3 identity là `(2,1,2,1,0,1,2,1,2)`.
- **Vị trí sink đổi nhóm, không chỉ đổi cấp.** Cùng cycle `C8`: một cạnh
  sink cho nhóm cyclic cấp 8; hai cạnh song song vào cùng đỉnh nhân đôi
  cấp lên 16 nhưng exponent giữ nguyên 8 và identity không đổi; sink gắn
  hai đỉnh đối diện cho cấp 32 exponent 16; gắn bốn đỉnh xen kẽ cho cấp
  192 exponent 24 identity `(2,0,2,0,2,0,2,0)`; gắn mọi đỉnh cho cấp
  2205 exponent 105.
- **Bỏ sink thì stabilization có thể không bao giờ kết thúc.** Chip-firing
  đóng (song song): `C5` toàn 2 và `K4` toàn 3 topple vĩnh viễn chu kỳ 1;
  path4 với đống 5 chip ở đầu vào chu kỳ 2 sau transient 9 — ngay cả cây
  cũng dao động dưới động lực song song khi không có sink hấp thụ.
  Ngược lại `C5` một đống 3 vẫn ổn định được.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench             # 10 bảng census/benchmark
```

Benchmark in 10 bảng: (1) Kirchhoff + identity, (2) burning test vs quỹ
đạo, (3) cấu trúc nhóm/census cấp phần tử, (4) tính abelian, (5) least
action brute-force, (6) avalanche census, (7) identity lưới, (8) đống chip
lớn ở tâm lưới, (9) vị trí sink trên `C8`, (10) ablation bỏ sink.

## Cấu trúc

- `sandpile/core.py` — đồ thị + sink, stabilization/odometer, nhóm
  sandpile (identity, cấp phần tử bằng phân tích thừa số nguyên tố của
  cấp nhóm), burning test, định thức Bareiss, avalanche, chip-firing đóng.
- `benchmarks/bench.py` — 10 bảng trên.
- `tests/test_sandpile.py` — 22 test unittest.

## Giới hạn / hướng mở

- Census recurrent đầy đủ chỉ tới cấp nhóm vài nghìn (lưới 3x3 cấp
  100352 chỉ đếm bằng Kirchhoff + burning, không liệt kê quỹ đạo).
- Chưa tính cấu trúc nhóm dạng tích cyclic (Smith normal form của
  Laplacian rút gọn) — mới có exponent/census cấp phần tử.
- Avalanche lưới lớn (3x3 trở lên) chưa census đầy đủ; phân phối đuôi
  avalanche và giới hạn scaling chưa chạm.
- Identity lưới `n x n` lớn và mẫu fractal của đống chip tâm lưới mới đo
  số liệu, chưa chứng minh dạng đóng.

## Giấy phép

MIT — xem `LICENSE`.
