# Dữ liệu

Đặt dữ liệu đầu vào tại đây. Ghi nguồn, accession, ngày tải, loài, gene ID,
định dạng và tiền xử lý. Giữ bản gốc; dùng tên khác cho bản đã xử lý.
Tệp dữ liệu được bỏ qua bởi `.gitignore`.

## Bộ dữ liệu thử nghiệm Spellman CDC15

Nguồn là bản CDC15 đã xử lý dữ liệu thiếu được nhóm MINE công bố. Tải tệp
`Spellman.csv` ngày 2026-11-15 và lưu nguyên bản dưới tên
`spellman_cdc15_source.csv`. [Trang dữ liệu MINE](https://www.exploredata.net/Downloads/Gene-Expression-Data-Set)

Tệp gốc có 4.381 dòng dữ liệu và 23 thời điểm từ phút 40 đến 260, cách nhau
10 phút. Giữ các dòng có ID ORF khớp `Y[A-P][LR]\d{3}[WC](?:-[A-Z])?`, đủ
23 giá trị hữu hạn và có biến thiên theo thời gian. Kiểm tra ID duy nhất, sắp
xếp 4.367 dòng hợp lệ theo ID và chọn 256 dòng bằng
`random.Random(22140).sample(rows, 256)`. Sắp xếp lại theo ID rồi ghi CSV với
header `gene_id,min_40,...,min_260` và dấu xuống dòng LF. Giữ nguyên các giá
trị biểu hiện trong nguồn và lưu kết quả vào `spellman_cdc15_orf256.csv`.
`spellman_cdc15_orf256.provenance.json` ghi nguồn, quy trình lấy mẫu và mã SHA-256.

Đây là thử nghiệm trên một phần bộ dữ liệu để đánh giá chi phí và tính kết hợp
của bicluster. Không có nhãn tham chiếu cho các ô thuộc bicluster.

## Dữ liệu sinh học dành cho đánh giá cuối

Hai nghiên cứu được chọn trước khi sàng lọc thuật toán. Tải tệp series matrix
gốc ngày 2026-11-16. GSE4987 theo dõi chu kỳ tế bào nấm men sau đồng bộ hóa
bằng alpha factor. GSE15147 đo đáp ứng sốc nhiệt ở nấm men.
[GSE4987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987),
[GSE15147](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15147)

| Tệp xử lý | Mẫu được chọn | Số dòng hợp lệ trước lấy mẫu | Kích thước |
| --- | --- | ---: | ---: |
| gse4987_orf256.csv | 25 thời điểm 0–120 phút, nhóm tệp tháng 8/2001 | 5.905 | 256 × 25 |
| gse15147_orf256.csv | DBY8268, lần đo đầu, 5/15/30/45/60/120 phút sau sốc nhiệt 25°C → 37°C | 4.794 | 256 × 6 |

Chỉ giữ ID ORF duy nhất khớp cùng biểu thức với CDC15, đủ giá trị hữu hạn
ở mọi thời điểm đã chọn và có khoảng giá trị lớn hơn 1e-12. Giữ nguyên
log-ratio đã chuẩn hóa do nhóm tác giả công bố. Không nội suy. Sắp xếp các
dòng theo SHA-256 của accession|gene_id, chọn 256 dòng có mã nhỏ nhất rồi
sắp lại theo ID khi ghi CSV. Điều kiện giữ tên GSM gốc.

Các tệp *.provenance.json ghi URL nguồn, SHA-256 của tệp nén và CSV, tên
mẫu, quy tắc lọc và fingerprint dùng khi so sánh kết quả. Mã tái tạo ở
scripts/prepare_geo_holdout.py đọc hai tệp GSE*_series_matrix.txt.gz đã tải.
Hai bộ này được dành cho đánh giá cuối, tách khỏi các ca dùng để chọn cấu hình.
## Fresh GEO validation matrices

- GSE28 is the seven-sample diauxic-shift time course, ordered from 0 to
  20.5 hours. It uses the GPL57 platform. [Series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28) · [Platform](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL57)
- GSE13097 contributes the seven samples from replicate 1 of the W303-1a
  0.4 M NaCl time course, ordered from 0 to 15 minutes. It uses the GPL4565
  platform. [Series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13097) · [Platform](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL4565)

The series matrix and platform SOFT files were downloaded on 2026-11-16.
To reproduce the preparation, download them into this directory using
the commands below. The preparation script joins exact probe IDs to the GEO
platform's ORF column, rejects ambiguous, missing, and constant rows, and
selects 256 genes by SHA-256 rank. It keeps submitted expression values
and writes ordered sample IDs, selected probe mappings, and file hashes to
the provenance JSON. Each prepared CSV's 256 ORFs define the genes eligible
for selection and the background for subsequent enrichment.

```powershell
curl.exe --fail --location --output data/GSE28_series_matrix.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE28/matrix/GSE28_series_matrix.txt.gz
curl.exe --fail --location --output data/GPL57_family.soft.gz https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL57/soft/GPL57_family.soft.gz
curl.exe --fail --location --output data/GSE13097_series_matrix.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13097/matrix/GSE13097_series_matrix.txt.gz
curl.exe --fail --location --output data/GPL4565_family.soft.gz https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4565/soft/GPL4565_family.soft.gz
.\.venv\Scripts\python.exe -m scripts.prepare_geo_validation
```

## KEGG annotation snapshot

The pathway analysis uses a local copy of the yeast `sce` gene catalog,
pathway list, and gene-pathway links downloaded on 2026-11-16. KEGG PATHWAY
reported an update date of 2026-11-09. Save the responses in
`data/kegg_sce_20261116/` with the names below for the local analysis.
[KEGG API](https://www.kegg.jp/kegg/rest/) · [Yeast organism record](https://www.kegg.jp/kegg-bin/show_organism?org=sce)

| Filename | Endpoint |
| --- | --- |
| genes.tsv | [list/sce](https://rest.kegg.jp/list/sce) |
| pathways.tsv | [list/pathway/sce](https://rest.kegg.jp/list/pathway/sce) |
| links.tsv | [link/pathway/sce](https://rest.kegg.jp/link/pathway/sce) |
| release.txt | [info/pathway](https://rest.kegg.jp/info/pathway) |

The analysis writes SHA-256 hashes and the retrieval date to its protocol
file. Run later downloads as a separate dated snapshot and use the matching
`--snapshot` and `--retrieved-on` values with a new output directory.
