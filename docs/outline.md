# Đề cương báo cáo IGA–IBA

[Final assignment report (English)](final_assignment_report.md)

## Mở đầu

### Lý do chọn đề tài

<!-- TODO: nêu bối cảnh, vấn đề và dẫn nguồn. -->

### Mục tiêu nghiên cứu

<!-- TODO: phân biệt mục tiêu phương pháp, thực nghiệm và ý nghĩa y sinh. -->

### Đối tượng và phạm vi nghiên cứu

<!-- TODO: dataset, loại bicluster, thuật toán đối chứng và giới hạn. -->

### Phương pháp nghiên cứu

<!-- TODO: nghiên cứu tài liệu, xây dựng mô hình và thực nghiệm có đối chứng. -->

### Bố cục báo cáo

<!-- TODO: mô tả nội dung năm chương. -->

## Chương 1. Tổng quan

### 1.1. Dữ liệu biểu hiện gen (Gene Expression Data)

<!-- TODO: loại dữ liệu, ma trận, định danh và đặc điểm tiền xử lý. -->

### 1.2. Bài toán biclustering và sự chuyển dịch từ clustering

<!-- TODO: định nghĩa bài toán, đầu vào, đầu ra và ví dụ có nguồn. -->

### 1.3. Các thuật toán biclustering tiêu biểu

<!-- TODO: bảng so sánh phương pháp, giả định và giới hạn có dẫn nguồn. -->

### 1.4. Giới thiệu GA, BA và nghịch lý của các thuật toán cơ sở

<!-- TODO: định nghĩa rõ 'nghịch lý' trong đề tài và bằng chứng hỗ trợ. -->

### 1.5. Tình hình nghiên cứu liên quan và khoảng trống nghiên cứu

<!-- TODO: tổng hợp tài liệu đã kiểm chứng; phân biệt khoảng trống và giả thuyết. -->

## Chương 2. Cơ sở lý thuyết

### 2.1. Các độ đo đánh giá biclustering (FMI, SC, DBI, ARI)

<!-- TODO: công thức, hướng tốt hơn, giả định, nhãn và xử lý chồng lấp. -->

### 2.2. Genetic Algorithm (GA) và các cơ chế cơ bản

<!-- TODO: biểu diễn, lựa chọn, lai ghép, đột biến và thay thế. -->

### 2.3. Bat Algorithm (BA) và các cơ chế cơ bản

<!-- TODO: phương trình và cách áp dụng cho không gian biểu diễn đã chọn. -->

### 2.4. Các kỹ thuật cải tiến (IGA và IBA)

<!-- TODO: liệt kê cải tiến cụ thể, nguồn, tham số và giả thuyết cần kiểm chứng. -->

### 2.5. Ý tưởng về kiến trúc lai IGA–IBA

<!-- TODO: vai trò mỗi thành phần; chưa khẳng định hiệu quả khi chưa thực nghiệm. -->

## Chương 3. Kiến trúc lai IGA–IBA đề xuất

### 3.1. Quy trình mã hóa cấu trúc (Từ ma trận 2D đến chuỗi nhị phân 1D)

<!-- TODO: ví dụ ma trận nhỏ, quy tắc mã hóa/giải mã, chiều dài và ràng buộc. -->

Mã liên quan: `src/iga_iba/encoding.py` (mã hóa và ràng buộc).

### 3.2. Hàm mục tiêu kép (Tỷ lệ vàng M1/M2)

<!-- TODO: xác định M1, M2 và vai trò 'tỷ lệ vàng'; chưa có công thức thống nhất. -->

Mã liên quan: `src/iga_iba/objectives.py`.

### 3.3. Kiến trúc dòng chảy dữ liệu đa tầng (IGA–IBA)

<!-- TODO: thứ tự tầng, trạng thái, điều kiện chuyển giao và ngân sách chung. -->

Mã liên quan: `src/iga_iba/algorithms/hybrid.py`.

### 3.4. Sơ đồ khối và mã giả (Pseudocode)

<!-- TODO: thêm sau khi chốt cơ chế ở 3.1–3.3; khớp với mã thực thi. -->

Luồng dự kiến: dữ liệu → mã hóa và mục tiêu → thuật toán → đánh giá → hình và bảng.

## Chương 4. Thực nghiệm và đánh giá

### 4.1. Môi trường và dữ liệu thực nghiệm

<!-- TODO: phần cứng, hệ điều hành, phiên bản thư viện, nguồn dữ liệu, tiền xử lý. -->
<!-- TODO: ngân sách, tham số, seed, số lần lặp, tuning và điều kiện dừng. -->

### 4.2. Đánh giá hiệu năng hội tụ

<!-- TODO: đọc lịch sử thực; ghi rõ trục đánh giá/thời gian, objective và biến thiên. -->

### 4.3. So sánh các chỉ số đo lường (FMI, SC, DBI, ARI)

<!-- TODO: báo cáo kết quả từng seed, tổng hợp và lý do metric không khả dụng. -->

### 4.4. Hiệu năng tính toán và khả năng mở rộng

<!-- TODO: thời gian, bộ nhớ, số lần đánh giá và kích thước ma trận. -->
<!-- TODO: bổ sung ablation để phân tích đóng góp của các cải tiến và cơ chế lai. -->

### 4.5. Ý nghĩa y sinh (Phân tích KEGG Pathways)

Dùng 16 bicluster từ GSE28 và GSE13097, với 256 gen nền trên mỗi ma trận.
Trong 416 kiểm định KEGG, không có con đường nào đạt ngưỡng sau hiệu chỉnh
Benjamini–Yekutieli. [Bản thảo 4.5](kegg_enrichment_results.md) trình bày
phương pháp, độ phủ chú giải và các tín hiệu trước hiệu chỉnh.

## Chương 5. Kết luận và hướng phát triển

### 5.1. Kết luận

<!-- TODO: đối chiếu từng mục tiêu với bằng chứng ở Chương 4. -->

### 5.2. Hạn chế

<!-- TODO: dữ liệu, biểu diễn, hàm mục tiêu, độ đo, chi phí và diễn giải y sinh. -->

### 5.3. Hướng phát triển

<!-- TODO: đề xuất dựa trên hạn chế đã quan sát; phân biệt với kết quả đã đạt. -->

## Tài liệu tham khảo

Bổ sung nguồn đã kiểm chứng trong `docs/references.bib`.

## Phụ lục

### A. Mã nguồn

<!-- TODO: phiên bản mã nguồn, lệnh tái lập, cấu hình và phần mã cần trích dẫn. -->

Mã nguồn nằm trong `src/iga_iba/`; cấu hình khởi tạo tại `config.toml`.

### B. Bảng kết quả chi tiết

<!-- TODO: chèn bảng theo dataset, thuật toán và seed từ results/. -->

### C. Hình ảnh heatmap và biểu đồ hội tụ

<!-- TODO: chèn hình thực từ results/ với chú thích và nguồn lần chạy. -->
