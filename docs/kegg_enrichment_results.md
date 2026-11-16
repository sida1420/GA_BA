# 4.5. Phân tích làm giàu con đường KEGG

Phân tích sử dụng 16 bicluster từ hai bộ dữ liệu nấm men GSE28 (chuyển pha
diauxic) và GSE13097 (stress thẩm thấu). Mỗi bộ dữ liệu có hai thuật toán,
IBA gốc và biến thể bat-only với xác suất đột biến theo kích thước ma trận,
với bốn seed tối ưu hóa cho mỗi thuật toán. Tập nền của từng bộ dữ liệu gồm
toàn bộ 256 gen ORF mà thuật toán có thể chọn. Mã gen được đối chiếu chính
xác với cơ sở KEGG của *Saccharomyces cerevisiae* S288c (`sce`). Bản chú giải
được lưu cục bộ ngày 16/11/2026. KEGG PATHWAY ghi ngày cập nhật 09/11/2026.
[Tài liệu API KEGG](https://www.kegg.jp/kegg/rest/) · [Hệ gen tham chiếu](https://www.kegg.jp/kegg-bin/show_organism?org=sce)

Với mỗi bicluster, kiểm định siêu bội một phía $P(X \ge k)$ đánh giá số
gen trùng (k) so với khi lấy ngẫu nhiên cùng số gen từ tập nền. Chỉ xét
những con đường có ít nhất ba gen trong tập nền. Khi hiệu chỉnh đa kiểm định,
tính cả các trường hợp không có gen trùng. Áp dụng Benjamini–Yekutieli một
lần trên cả 416 kiểm định để xử lý sự phụ thuộc giữa các con đường và các
lần chạy. Ngưỡng ý nghĩa là $p$ hiệu chỉnh ≤ 0,05.
[Phân phối siêu bội](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html) · [Hiệu chỉnh FDR](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html)

| Bộ dữ liệu | Gen trong tập nền khớp mã KEGG | Gen trong tập nền có liên kết con đường | Số con đường mỗi bicluster | Số kiểm định có ý nghĩa |
| --- | ---: | ---: | ---: | ---: |
| GSE28 | 236/256 | 108/256 | 28 | 0/224 |
| GSE13097 | 243/256 | 100/256 | 24 | 0/192 |

Không có con đường nào đạt ngưỡng sau hiệu chỉnh. Trên GSE28, tín hiệu trước
hiệu chỉnh mạnh nhất thuộc bản đồ chuyển hóa `sce01100` trong bicluster của
IBA gốc tại seed 101. Có 8 trong 22 gen được chọn thuộc bản đồ, so với 3,27
gen kỳ vọng. Tỷ số quan sát trên kỳ vọng là 2,45, với $p = 0{,}00760$ trước
hiệu chỉnh và $p$ hiệu chỉnh bằng 1,00. Đây là trường hợp đại diện cho bảy
lần chạy có cùng giá trị $p$ nhỏ nhất và cùng tám gen trùng. Cả hai thuật
toán đều có tín hiệu chuyển hóa và phosphoryl hóa oxy hóa trước hiệu chỉnh
ở cả bốn seed. Trên GSE28, bốn seed của biến thể bat-only trả về cùng một
tập gen và bốn seed của IBA gốc trả về hai tập gen khác nhau.
[Bản đồ chuyển hóa](https://www.kegg.jp/pathway/sce01100)

Trên GSE13097, tín hiệu trước hiệu chỉnh mạnh nhất là con đường tự thực
`sce04138` ở biến thể bat-only tại seed 211. Hai gen `YHR186C` và `YKL048C`
trùng với con đường, so với 0,246 gen kỳ vọng. Giá trị $p$ trước hiệu
chỉnh là 0,01834 và sau hiệu chỉnh là 1,00.
[Con đường tự thực ở nấm men](https://www.kegg.jp/pathway/sce04138)

Các seed đánh giá độ lặp lại của thuật toán trên cùng một ma trận. Kết quả
trùng lặp qua seed không tăng số mẫu sinh học độc lập. Phân tích dựa trên
hai tập con gồm 256 gen và chú giải KEGG của hệ gen tham chiếu. Những gen
chưa khớp mã KEGG vẫn nằm trong mẫu số vì thuật toán có thể chọn chúng.
Kết quả mô tả mức độ trùng khớp theo chú giải của các gen đã chọn. Dữ liệu
hiện tại chưa đủ bằng chứng để kết luận có làm giàu con đường ở ngưỡng đã
định, hoặc suy ra mức hoạt hóa của con đường.

[Báo cáo kèm biểu đồ](../results/optimizer_study/kegg_validation/report.html) · [Toàn bộ kiểm định](../results/optimizer_study/kegg_validation/pathway_tests.csv) · [Độ lặp giữa các seed](../results/optimizer_study/kegg_validation/pathway_recurrence.csv)
