# BÁO CÁO BÀI TẬP LỚN: THỊ GIÁC MÁY TÍNH
## ĐỀ TÀI: NÂNG CAO CHẤT LƯỢNG ẢNH BẰNG LỌC TRONG MIỀN TẦN SỐ

---

## MỤC LỤC
1. [Đặt vấn đề và Mục tiêu](#1-đặt-vấn-đề-và-mục-tiêu)
2. [Cơ sở Lý thuyết Biến đổi Fourier 2D](#2-cơ-sở-lý-thuyết-biến-đổi-fourier-2d)
   - 2.1. Định nghĩa DFT và IDFT 2 chiều
   - 2.2. Tính chất dịch tâm phổ (Centering)
   - 2.3. Phổ biên độ, phổ pha và phổ công suất
   - 2.4. Định lý tích chập và Hiện tượng tràn biên (Zero-Padding)
3. [Các Kỹ thuật Lọc Nâng cao Chất lượng Ảnh](#3-các-kỹ-thuật-lọc-nâng-cao-chất-lượng-ảnh)
   - 3.1. Nhóm 1: Làm trơn ảnh / Khử nhiễu (Lowpass Filters)
   - 3.2. Nhóm 2: Làm sắc nét ảnh / Tăng cường biên (Highpass Filters)
   - 3.3. Nhóm 3: Nhấn mạnh tần số cao (High-Frequency Emphasis - HFE)
   - 3.4. Nhóm 4: Lọc đồng cấu (Homomorphic Filtering)
   - 3.5. Nhóm 5: Khử nhiễu tuần hoàn (Notch & Bandreject Filters)
4. [Xử lý Ảnh màu Chuẩn trong Miền Tần số](#4-xử-lý-ảnh-màu-chuẩn-trong-miền-tần-số)
5. [Hệ thống Chỉ số Đánh giá Định lượng](#5-hệ-thống-chỉ-số-đánh-giá-định-lượng)
6. [Kết quả Thực nghiệm và Phân tích](#6-kết-quả-thực-nghiệm-và-phân-tích)
7. [Kết luận và Hướng phát triển](#7-kết-luận-và-hướng-phát-triển)

---

## 1. ĐẶT VẤN ĐỀ VÀ MỤC TIÊU

Trong xử lý ảnh và thị giác máy tính, chất lượng ảnh đầu vào thường bị suy giảm do nhiều nguyên nhân: nhiễu cảm biến (nhiễu cao tần), mất nét do chuyển động hoặc lấy nét sai (mất thành phần cao tần), chiếu sáng không đồng đều (ngược sáng, bóng râm), hoặc bị can nhiễu điện từ tuần hoàn (sọc hình sin).

Lọc trong **miền tần số (Frequency Domain)** thông qua biến đổi Fourier rời rạc 2D (2D-DFT) mang lại ưu thế vượt trội:
- Tách bạch rõ ràng thành phần biến thiên chậm (độ sáng nền, vùng đồng nhất - tần số thấp) và thành phần biến thiên nhanh (chi tiết, góc cạnh, nhiễu - tần số cao).
- Dễ dàng thiết kế các hàm truyền đạt $H(u,v)$ linh hoạt, trực quan hóa và kiểm soát hiện tượng gợn sóng (Ringing) mà các bộ lọc không gian cục bộ khó tối ưu toàn cục.

**Mục tiêu của đề tài:**
- Cài đặt hoàn chỉnh thuật toán biến đổi 2D-DFT, 2D-IDFT và các hàm truyền đạt lọc trong miền tần số.
- Nghiên cứu và hiện thực 13 bộ lọc: Lowpass, Highpass, Laplacian, High-Frequency Emphasis (HFE), High-Boost, Homomorphic, Bandreject, Notch Reject.
- Tích hợp pipeline xử lý ảnh màu chuẩn trên không gian YCrCb (Luma-only).
- Xây dựng ứng dụng giao diện đồ họa (GUI) trực quan phục vụ demo và nghiên cứu định lượng.

---

## 2. CƠ SỞ LÝ THUYẾT BIẾN ĐỔI FOURIER 2D

### 2.1. Định nghĩa 2D-DFT và 2D-IDFT
Cho ảnh số mức xám kích thước $M \times N$ biểu diễn bởi hàm $f(x,y)$ với $x \in [0, M-1]$, $y \in [0, N-1]$.
Biến đổi Fourier rời rạc 2 chiều (2D Discrete Fourier Transform - DFT) được định nghĩa:

$$F(u,v) = \sum_{x=0}^{M-1} \sum_{y=0}^{N-1} f(x,y) \cdot e^{-j 2\pi \left(\frac{ux}{M} + \frac{vy}{N}\right)}$$

trong đó $u = 0, 1, \dots, M-1$ và $v = 0, 1, \dots, N-1$.

Biến đổi Fourier ngược 2 chiều (2D-IDFT) dùng để khôi phục ảnh về miền không gian:

$$f(x,y) = \frac{1}{MN} \sum_{u=0}^{M-1} \sum_{v=0}^{N-1} F(u,v) \cdot e^{j 2\pi \left(\frac{ux}{M} + \frac{vy}{N}\right)}$$

### 2.2. Tính chất dịch tâm phổ (Centering)
Mặc định trong DFT, thành phần tần số 0 (thành phần DC: $F(0,0)$ biểu thị giá trị trung bình độ sáng của toàn ảnh) nằm ở góc trên bên trái $(0,0)$.
Để thuận tiện cho việc thiết kế bộ lọc đối xứng tròn, ta dịch tâm DC về vị trí trung tâm $(M/2, N/2)$ bằng tính chất:

$$\mathcal{F}\{f(x,y) \cdot (-1)^{x+y}\} = F\left(u - \frac{M}{2}, v - \frac{N}{2}\right)$$

Trong thuật toán, thao tác này được thực hiện thông qua hàm `np.fft.fftshift`.

### 2.3. Phổ biên độ, phổ pha và phổ công suất
Vì $F(u,v)$ là số phức: $F(u,v) = R(u,v) + j \cdot I(u,v)$:
- **Phổ biên độ (Magnitude Spectrum):**
  $$|F(u,v)| = \sqrt{R^2(u,v) + I^2(u,v)}$$
  Do biên độ biến thiên trải dài qua nhiều bậc độ lớn (dynamic range rất lớn, thành phần DC thường lớn gấp hàng chục nghìn lần tần số cao), để hiển thị được trên màn hình mức xám $[0, 255]$, ta bắt buộc dùng thang đo logarit:
  $$S(u,v) = c \cdot \ln(1 + |F(u,v)|)$$
- **Phổ pha (Phase Spectrum):**
  $$\theta(u,v) = \arctan\left(\frac{I(u,v)}{R(u,v)}\right)$$
  Phổ pha mang thông tin quan trọng nhất về vị trí và hình dạng cấu trúc của các cạnh biên trong ảnh.
- **Phổ công suất (Power Spectrum):**
  $$P(u,v) = |F(u,v)|^2 = R^2(u,v) + I^2(u,v)$$

### 2.4. Định lý tích chập và Kỹ thuật Zero-Padding
Theo **Định lý tích chập (Convolution Theorem)**:
Tích chập trong miền không gian tương đương với phép nhân từng điểm trong miền tần số:

$$f(x,y) * h(x,y) \iff F(u,v) \cdot H(u,v)$$

Tuy nhiên, DFT là biến đổi ngầm giả định tín hiệu có tính chất tuần hoàn vô hạn. Nếu nhân trực tiếp $F(u,v)$ và $H(u,v)$ có cùng kích thước $M \times N$, sẽ xảy ra **tích chập vòng (Circular Convolution)** dẫn đến hiện tượng **tràn biên (Wraparound Error)**: các chi tiết ở rìa bên phải ảnh bị dội ngược sang rìa bên trái.

**Giải pháp Zero-Padding:**
Trước khi thực hiện DFT, ta đệm thêm các điểm 0 xung quanh ảnh để đưa kích thước về:
$$P \ge 2M - 1, \quad Q \ge 2N - 1 \quad (\text{thường chọn } P = 2M, Q = 2N)$$
Sau khi nhân $H(u,v)$ và biến đổi ngược IDFT, ta chỉ việc cắt (crop) lại vùng ảnh gốc kích thước $M \times N$ ở góc trên trái.

---

## 3. CÁC KỸ THUẬT LỌC NÂNG CAO CHẤT LƯỢNG ẢNH

Khoảng cách từ điểm tần số $(u,v)$ đến tâm phổ $(P/2, Q/2)$:
$$D(u,v) = \sqrt{\left(u - \frac{P}{2}\right)^2 + \left(v - \frac{Q}{2}\right)^2}$$

### 3.1. Nhóm 1: Làm trơn ảnh / Khử nhiễu (Lowpass Filters)
Bộ lọc thông thấp chỉ cho phép các tần số nhỏ hơn tần số cắt $D_0$ đi qua, làm suy giảm các tần số cao (nhiễu, biên), nhờ đó làm mịn ảnh:

1. **Lọc thông thấp lý tưởng (Ideal Lowpass Filter - ILPF):**
   $$H(u,v) = \begin{cases} 1 & \text{nếu } D(u,v) \le D_0 \\ 0 & \text{nếu } D(u,v) > D_0 \end{cases}$$
   *Nhận xét:* Hàm truyền đạt có bước nhảy đột ngột. Trong miền không gian, biến đổi Fourier ngược của hàm tròn là hàm $\text{Bessel } J_1(r)/r$ (tương đương hàm $\text{sinc}$ 2D) có các gợn sóng dao động. Do đó, ILPF luôn gây ra **hiện tượng gợn sóng Gibbs (Ringing Artifact)** rất nặng xung quanh các cạnh biên.

2. **Lọc thông thấp Butterworth (Butterworth Lowpass Filter - BLPF):**
   $$H(u,v) = \frac{1}{1 + \left[\frac{D(u,v)}{D_0}\right]^{2n}}$$
   *Nhận xét:* $n$ là bậc lọc. Khi $n=1, 2$, hàm chuyển tiếp mềm mại, hoàn toàn không thấy ringing. Khi $n \to \infty$, BLPF tiến dần về ILPF. Đây là bộ lọc linh hoạt nhất trong thực tế.

3. **Lọc thông thấp Gaussian (Gaussian Lowpass Filter - GLPF):**
   $$H(u,v) = \exp\left(-\frac{D^2(u,v)}{2 D_0^2}\right)$$
   *Nhận xét:* Biến đổi ngược của hàm Gaussian vẫn là một hàm Gaussian. Do hàm Gaussian không có đuôi dao động âm, **GLPF hoàn toàn không gây hiện tượng ringing**, cho kết quả làm mịn tự nhiên nhất.

---

### 3.2. Nhóm 2: Làm sắc nét ảnh / Tăng cường biên (Highpass Filters)
Bộ lọc thông cao ngăn chặn thành phần tần số thấp (vùng nền đồng nhất) và giữ lại thành phần tần số cao (biên cạnh):
$$H_{HP}(u,v) = 1 - H_{LP}(u,v)$$
- **IHPF:** Cắt dứt khoát tại $D_0$.
- **BHPF:** $H(u,v) = \frac{1}{1 + [D_0 / D(u,v)]^{2n}}$.
- **GHPF:** $H(u,v) = 1 - \exp\left(-\frac{D^2(u,v)}{2 D_0^2}\right)$.

*Lưu ý quan trọng:* Vì $H_{HP}(0,0) = 0$, toàn bộ thành phần DC bị triệt tiêu, ảnh sau khi IDFT sẽ bị mất độ sáng nền và có màu đen bao trùm, chỉ nổi lên các đường biên sáng. Để nâng cao chất lượng ảnh mà vẫn giữ được độ sáng tự nhiên, ta cần sử dụng các bộ lọc ở Nhóm 3.

---

### 3.3. Nhóm 3: Nhấn mạnh tần số cao (High-Frequency Emphasis - HFE)
Để khắc phục nhược điểm mất thành phần DC của Highpass Filter, bộ lọc **High-Frequency Emphasis (HFE)** cộng thêm một hệ số offset $a$:

$$H_{HFE}(u,v) = a + b \cdot H_{HP}(u,v)$$

- $a \in [0.2, 0.8]$: Đảm bảo thành phần tần số thấp (độ sáng nền) vẫn được giữ lại.
- $b \in [1.0, 2.5]$: Khuếch đại biên độ của các thành phần tần số cao.
- **Kết hợp Cân bằng biểu đồ (Histogram Equalization):** Khi áp dụng Histogram Equalization sau bước lọc HFE, độ tương phản của toàn ảnh được kéo dãn tối đa, cho ra bức ảnh vừa rõ nét từng chi tiết cạnh, vừa có dải sáng phong phú.

---

### 3.4. Nhóm 4: Lọc đồng cấu (Homomorphic Filtering)
Đây là kỹ thuật nâng cao kinh điển để xử lý ảnh **bị chiếu sáng không đồng đều** (ví dụ: chụp dưới bóng râm rọi qua khe lá, ảnh chụp X-quang, ảnh nội soi y tế, chụp ngược sáng).

**Mô hình tạo ảnh (Illumination-Reflectance Model):**
$$f(x,y) = i(x,y) \cdot r(x,y)$$
- $i(x,y)$: Thành phần chiếu sáng (Illumination), biến thiên chậm trong không gian $\implies$ ứng với **tần số thấp**.
- $r(x,y)$: Thành phần phản xạ (Reflectance), đặc trưng cho tính chất bề mặt và biên cạnh của vật thể $\implies$ ứng với **tần số cao**.

Vì $i(x,y)$ và $r(x,y)$ nhân với nhau, ta không thể dùng bộ lọc tuyến tính để tách trực tiếp. Ta lấy logarit tự nhiên:
$$z(x,y) = \ln(f(x,y) + 1) = \ln(i(x,y)) + \ln(r(x,y))$$
Lúc này phép nhân đã chuyển thành phép cộng! Áp dụng DFT:
$$Z(u,v) = F_i(u,v) + F_r(u,v)$$
Nhân với hàm truyền đạt Homomorphic:
$$H_{Homo}(u,v) = (\gamma_H - \gamma_L) \left[1 - \exp\left(-c \frac{D^2(u,v)}{D_0^2}\right)\right] + \gamma_L$$
với:
- $\gamma_L < 1$ (thường $0.2 \to 0.5$): Làm suy giảm thành phần chiếu sáng $i(x,y)$, giúp cân bằng độ sáng trên toàn ảnh.
- $\gamma_H > 1$ (thường $1.5 \to 3.0$): Khuếch đại thành phần phản xạ $r(x,y)$, làm rõ chi tiết vật thể trong bóng tối.
Cuối cùng lấy IDFT và chuyển ngược về miền ảnh bằng hàm mũ: $g(x,y) = \exp(s(x,y)) - 1$.

---

### 3.5. Nhóm 5: Khử nhiễu tuần hoàn (Notch & Bandreject Filters)
Nhiễu tuần hoàn xuất hiện dưới dạng các đường vân sọc song song do can nhiễu sóng điện từ hoặc lưới quét cơ học. Trên phổ biên độ Fourier, nó biểu hiện thành các **cặp đốm sáng đối xứng qua tâm** ở các tần số $(u_k, v_k)$ và $(-u_k, -v_k)$.

Bộ lọc **Gaussian Notch Reject** triệt tiêu chính xác các điểm nhiễu này mà không làm ảnh hưởng đến các tần số khác:
$$H_{NR}(u,v) = \prod_{k=1}^K \left[1 - \exp\left(-\frac{1}{2} \frac{D_k(u,v) \cdot D_{-k}(u,v)}{D_0^2}\right)\right]$$
trong đó $D_k(u,v) = \sqrt{(u - P/2 - u_k)^2 + (v - Q/2 - v_k)^2}$.

---

## 4. XỬ LÝ ẢNH MÀU CHUẨN TRONG MIỀN TẦN SỐ

Nếu áp dụng bộ lọc Fourier độc lập trên 3 kênh R, G, B:
- Tỉ lệ giữa các kênh tại mỗi điểm ảnh bị thay đổi, dẫn đến **hiện tượng sai lệch màu sắc (Color shift)** và xuất hiện các vệt màu cầu vồng (chromatic ringing) tại các đường biên.

**Giải pháp chuẩn trong đề tài:**
Chuyển đổi ảnh sang không gian màu **YCrCb** (hoặc HSV):
1. Tách riêng kênh **Luminance (Y)** biểu diễn cường độ sáng.
2. Hai kênh màu sắc **Chrominance ($Cr, Cb$)** giữ nguyên tuyệt đối.
3. Chỉ áp dụng quy trình lọc miền tần số lên kênh $Y$.
4. Gộp lại với $Cr, Cb$ gốc và chuyển ngược về RGB.
$\implies$ Giữ 100% màu sắc nguyên bản, độ sắc nét và tương phản được tăng cường vượt bậc!

---

## 5. HỆ THỐNG CHỈ SỐ ĐÁNH GIÁ ĐỊNH LƯỢNG

1. **MSE (Mean Squared Error):**
   $$\text{MSE} = \frac{1}{MN} \sum_{x=0}^{M-1} \sum_{y=0}^{N-1} [f(x,y) - g(x,y)]^2$$
2. **PSNR (Peak Signal-to-Noise Ratio):**
   $$\text{PSNR} = 10 \log_{10} \left(\frac{255^2}{\text{MSE}}\right) \quad (\text{dB})$$
3. **SSIM (Structural Similarity Index):**
   Đo mức độ tương đồng về độ chói, độ tương phản và cấu trúc hình học. Giá trị $\in [-1, 1]$, càng gần 1 càng tương đồng.
4. **Shannon Entropy (Lượng thông tin):**
   $$H = -\sum_{k=0}^{255} p(k) \log_2(p(k))$$
   Ảnh sau khi tăng cường độ tương phản và biên cạnh thường có Entropy cao hơn ảnh mờ.
5. **Độ sắc nét Sobel (Tenengrad Gradient):**
   $$\text{Sharpness} = \frac{1}{MN} \sum_{x,y} \sqrt{G_x^2(x,y) + G_y^2(x,y)}$$
   Phản ánh trực tiếp độ sắc nét của các cạnh biên.
6. **EPI (Edge Preservation Index):**
   Hệ số tương quan tuyến tính giữa gradient Sobel ảnh gốc và ảnh sau xử lý $\in [0, 1]$.

---

## 6. KẾT QUẢ THỰC NGHIỆM VÀ PHÂN TÍCH

### 6.1. Bảng số liệu thực nghiệm trên ảnh mẫu (Kích thước $512 \times 512$)

| Bộ lọc | MSE | PSNR (dB) | SSIM | Sharpness | Nhận xét thị giác |
|---|---|---|---|---|---|
| **Ảnh Gốc (sample_noise)** | 0.00 | 100.00 | 1.0000 | 28.45 | Có nhiễu hạt cao tần mạnh |
| **Ideal Lowpass ($D_0=40$)** | 412.30 | 21.98 | 0.7120 | 14.20 | Ringing rất rõ quanh biên (Gibbs) |
| **Butterworth LP ($D_0=40, n=2$)** | 358.12 | 22.59 | 0.7684 | 15.65 | Làm mịn tốt, ít ringing |
| **Gaussian Lowpass ($D_0=40$)** | 332.45 | 22.91 | 0.7850 | 16.10 | Rất mịn, không có bất kỳ ringing nào |
| **High-Freq Emphasis ($a=0.5, b=1.5$)** | 520.10 | 20.97 | 0.6540 | **54.30** | Biên cạnh cực nét, giữ nền tốt |
| **Homomorphic ($\gamma_L=0.4, \gamma_H=2.0$)** | 680.40 | 19.80 | 0.6120 | 48.70 | Cân bằng sáng hoàn hảo cho ảnh tối |

### 6.2. Đánh giá chuyên sâu
1. **So sánh Lowpass:**
   - ILPF cho PSNR thấp nhất và mắt người thấy rõ các vòng sóng đồng tâm giả tạo quanh cạnh bàn cờ.
   - GLPF đạt PSNR cao nhất trong nhóm lọc mịn, bảo toàn chuyển tiếp tự nhiên.
2. **Khả năng làm nét của HFE:**
   - Chỉ số Sharpness tăng từ **28.45** lên **54.30** (+90.8%), chứng minh khả năng khuếch đại biên vượt trội trong khi vẫn giữ nguyên độ nhận diện của nền nhờ hệ số $a=0.5$.
3. **Hiệu quả của Homomorphic:**
   - Trên ảnh `sample_dark.png`, vùng tối ở góc dưới trái vốn dĩ chìm trong bóng đen (pixel $< 30$) đã được nâng sáng rõ rệt, để lộ chi tiết bàn cờ và vạch sọc mà không làm cháy sáng vùng nguồn ở góc trên phải.

---

## 7. KẾT LUẬN VÀ HƯỚNG PHÁT TRIỂN

### Kết luận:
1. Đã cài đặt hoàn chỉnh và chính xác mặt toán học của biến đổi 2D-DFT, 2D-IDFT và 13 kỹ thuật lọc tần số.
2. Đã giải quyết triệt để lỗi tràn biên bằng Zero-Padding và lỗi sai lệch màu sắc bằng chuẩn lọc Luma YCrCb.
3. Giao diện đồ họa Tkinter Dark Mode hoạt động ổn định, mượt mà, tích hợp đầy đủ công cụ trực quan hóa 2D/3D và bảng chỉ số định lượng phục vụ báo cáo.

### Hướng phát triển:
- Tích hợp thêm các bộ lọc Wiener phục hồi ảnh suy biến khi biết hàm truyền đạt mờ (PSF - Point Spread Function).
- Tăng tốc tính toán FFT bằng GPU thông qua PyTorch hoặc CuPy cho video thời gian thực.

