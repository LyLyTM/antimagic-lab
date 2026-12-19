# antimagic-lab

Mô phỏng chính xác ở quy mô nhỏ **nhãn antimagic của đồ thị và digraph** — liệt kê toàn bộ làm oracle ở n nhỏ, đếm chính xác bằng backtracking có cắt tỉa, và leo đồi hoán đổi nhãn tăng dần để tìm witness ở n lớn.

Bài báo tham chiếu: Yuping Gao, Songling Shan, *Proof of the Antimagic Labeling Conjecture for Graphs and Digraphs of Large Order*, arXiv:2612.27761 (nộp 17/12/2026). Bài báo chứng minh mọi đồ thị liên thông và mọi digraph liên thông (kể cả có digon) bậc ít nhất `10^795` đều antimagic. Ở đây là phía đối diện của thang đo: kiểm chứng toàn bộ ở bậc nhỏ, đếm số nhãn, và đo xem bài toán dễ/khó ra sao trong thực hành tìm kiếm.

## Bài toán

Đồ thị có `m` cạnh, gán song ánh nhãn `{1, ..., m}` cho các cạnh. Tổng tại đỉnh là tổng nhãn các cạnh kề. Nhãn là **antimagic** nếu mọi tổng đỉnh đôi một khác nhau (Hartsfield–Ringel, 1990; ngoại lệ duy nhất được phỏng đoán là `K2`). Với digraph, tổng tại đỉnh là (nhãn cung vào) − (nhãn cung ra); digon (cả hai cung giữa một cặp đỉnh) được phép. Ba câu hỏi bài báo trả lời ở bậc lớn: đồ thị liên thông có antimagic không, mọi orientation có antimagic không (bậc ≥ 4), và có orientation antimagic không.

## Cài đặt ở đây

- Liệt kê toàn bộ: đồ thị liên thông có nhãn n ≤ 6 (26.704 đồ thị), mọi orientation n ≤ 5 (55.248 digraph), mọi digraph có digon n ≤ 4, mọi cây có nhãn n ≤ 7 qua dãy Prüfer (16.807 cây).
- Đếm chính xác số nhãn antimagic bằng backtracking đặt nhãn giảm dần, cắt nhánh khi một đỉnh đã hoàn tất trùng tổng với đỉnh hoàn tất khác (đối chiếu brute-force hoán vị trong test).
- Leo đồi hoán đổi hai nhãn với đánh giá O(1) theo bội số của tổng đỉnh (kiểm chứng từng bước so với tính lại toàn bộ), chọn cạnh đích từ đỉnh đang va chạm; witness trả về kiểm chứng được trong O(m).
- Các phản ví dụ không liên thông của bài báo: `tP3` (t ≥ 2), đường có hướng cộng t cung đơn, hai đỉnh cô lập, `K2 + K2`; mẹo orientation hai phía; digon-cycle cộng cung treo kiểu Nalliah; offset kê trước tại đỉnh (hương vị Deng–Yu: tổng + offset đôi một khác nhau).

Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench_antimagic.py
```

## Phát hiện chính (liệt kê chính xác + witness)

- **Ở bậc nhỏ, phỏng đoán đúng tuyệt đối**: mọi đồ thị liên thông có nhãn n ≤ 6 trừ `K2` đều antimagic (26.704/26.704 tại n = 6); mọi orientation tại n = 4 và n = 5 đều antimagic (624/624 và 55.248/55.248 — khớp kiểm chứng máy tính của Hefetz–Mütze–Schwartz cho n = 4..7 ở phía dưới); mọi digraph có digon tại n = 4 cũng vậy (3.834/3.834), kể cả digraph hai đỉnh một digon. Tại n = 3, đúng 8 digraph không antimagic: 6 đường có hướng và 2 chu trình có hướng, đúng như bài báo chỉ ra; thêm digon không cứu được chúng (vẫn 8/54 thất bại, cùng 8 ca đó). Mọi cây có nhãn n ≤ 7 đều antimagic (16.807/16.807).
- **Số nhãn antimagic chênh nhau cực mạnh theo họ**: sao `K1,n-1` mọi nhãn đều antimagic (tổng lá là chính các nhãn, tâm lớn hơn tất cả) — tỉ lệ 1,000. Đường và chu trình tụt dần: P9 còn 1.910/40.320 = 4,7%, C8 còn 7,0%. Ngược lại đồ thị đầy đủ K5 có 2.292.480/3.628.800 = 63,2% nhãn antimagic, K3,3 là 30,8%, wheel5 là 47,1%. Mật độ cạnh, không phải bậc, quyết định độ dễ của nhãn ngẫu nhiên.
- **Nhãn ngẫu nhiên gần như không bao giờ trúng ở đồ thị thưa**: P20/C20/cây 50 đỉnh/cubic 40 đỉnh có xác suất antimagic 0,0001–0,0006 và trung bình 5,0–6,7 đỉnh va chạm; đồ thị dày p = 0,5 tại n = 30 trúng 75%, K10 trúng 71%, K5,5 trúng 44%. Nhưng leo đồi hoán đổi tìm witness gần như tức thì ở mọi thang đã thử: n = 1.000, đồ thị dày p = 0,2 (m = 101.351) xong trong 0,07 giây; cây/sparse cùng cỡ 0,01–0,03 giây. Khoảng cách giữa "nhãn ngẫu nhiên" và "tìm kiếm cục bộ" là toàn bộ câu chuyện thực hành của bài toán này.
- **Phản ví dụ không liên thông là "suýt đúng"**: `tP3` với t = 2,3,4 có đúng 0 nhãn antimagic nhưng số va chạm tối thiểu chỉ là 1 — cơ chế của bài báo (tổng lá chiếm hết `{1..2t}`, ép mọi đỉnh giữa bằng `2t+1`) hiện ra nguyên vẹn. Đường có hướng cộng t cung đơn cũng 0 nhãn với mọi t = 0..3 đã đếm.
- **Va chạm không bao giờ nằm giữa hai lá** (đồ thị vô hướng): tổng lá là nhãn cạnh duy nhất nên đôi một khác nhau — kiểm chứng 0,00 cặp lá–lá trên mọi họ. Trong cây 60 đỉnh, va chạm của nhãn ngẫu nhiên chủ yếu là lá–phi lá (4,87 cặp/nhãn) hơn phi lá–phi lá (3,36); trong đường 60 đỉnh thì ngược lại áp đảo (18,32 so 1,02). Đây chính là lý do chứng minh của bài báo chia ba trường hợp theo số lá.
- **Khoảng trống tối thiểu bị chặn cứng ở họ thưa**: max của min-gap giữa các tổng đỉnh sắp xếp là đúng 1 cho P8, C8, sao 8 đỉnh (đếm chính xác), và 2 cho K4, K2,3. Witness tìm được cho cây 100 đỉnh luôn có min-gap đúng 1, trong khi K20 đạt median 2, max 10.
- **Offset kê trước không làm khó tìm kiếm**: với offset nguyên ngẫu nhiên trong `[-10000, 10000]` tại mỗi đỉnh, leo đồi vẫn tìm được witness 30/30 cho K9, cây 30 đỉnh và đồ thị sparse 30 đỉnh — vượt xa điều kiện bậc tối thiểu 7 của Deng–Yu ở phía thực hành, dù đây chỉ là witness heuristic chứ không phải chứng minh.
- **Digon-cycle cộng cung treo antimagic ở mọi k đã thử** (k = 3..10), không chỉ k ≡ 2, 3 (mod 4) như xây dựng hooked Skolem của Nalliah trích trong bài báo; và mọi orientation của đồ thị Petersen (32.768 orientation) đều antimagic.

## English summary

Exact small-scale simulation of antimagic labelings of graphs and digraphs (arXiv:2612.27761, which proves the Hartsfield–Ringel and orientation conjectures for order at least 10^795). Exhaustive enumeration of connected labeled graphs (n ≤ 6), all orientations (n ≤ 5), digraphs with digons (n ≤ 4) and labeled trees (n ≤ 7); exact labeling counts by pruned backtracking; O(1)-swap hill-climbing for witnesses up to n = 1000; the paper's disconnected counterexamples, bipartite-orientation trick, Nalliah digon cycles and prescribed vertex offsets. Findings: every connected graph except K2 is antimagic up to n = 6 and every orientation is antimagic at n = 4, 5, with exactly the directed paths/cycles failing at n = 3; stars have only antimagic labelings while paths/cycles decay to ~5–7% and K5 sits at 63%; random labelings almost never work on sparse graphs yet swap hill-climbing finds witnesses in well under a second at n = 1000; leaf–leaf collisions are impossible, which is why the proof splits by leaf count. Pure Python standard library; 25 unit tests, 15 benchmark tables.
