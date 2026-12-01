clc; clear; close all;

%% ===== 1. THÔNG SỐ MÔ PHỎNG =====
N_bit = 8;              % số bit
L     = 2^N_bit;        % số mức lượng tử = 256
fs    = 8000;           % tần số lấy mẫu PCM (Hz)
Fsim  = 64000;          % tần số mô phỏng "tương tự" (Hz), là bội số nguyên của fs
M     = Fsim/fs;        % hệ số = 8
T     = 0.1;            % thời gian mô phỏng (s)
t     = 0:1/Fsim:T-1/Fsim;

f1 = 300;  A1 = 1;      % thành phần 1
f2 = 1000; A2 = 0.5;    % thành phần 2
them_nhieu = true;      % true: thêm thành phần 6 kHz (> fs/2) để thấy tác dụng lọc chống chồng phổ
f_int = 6000; A_int = 0.3;

Vmax  = A1 + A2;        % biên độ tối đa của tín hiệu
delta = 2*Vmax/L;       % bước lượng tử

%% ===== 2. TẠO TÍN HIỆU ĐẦU VÀO =====
x_sach = A1*sin(2*pi*f1*t) + A2*sin(2*pi*f2*t);
x = x_sach;
if them_nhieu
    x = x + A_int*sin(2*pi*f_int*t);
end

%% ===== 3. LỌC THÔNG THẤP CHỐNG CHỒNG PHỔ =====
Wp = 3400/(Fsim/2);        % biên dải thông (đã chuẩn hóa)
Ws = 4600/(Fsim/2);        % biên dải chặn (đã chuẩn hóa)
Gp = 3;                    % suy hao tối đa trong dải thông (dB)
Gs = 40;                   % suy hao tối thiểu trong dải chặn (dB)
[n, Wc] = buttord(Wp, Ws, Gp, Gs);   % tính bậc n và tần số cắt Wc 
[b, a] = butter(n, Wc);              % thiết kế bộ lọc
x_f = filtfilt(b,a,x);                       % lọc pha 0 (không trễ)

%% ===== 4. LẤY MẪU =====
n  = 1:M:length(t);
ts = t(n);
xs = x_f(n);

%% ===== 5. LƯỢNG TỬ HÓA ĐỀU (mid-rise) =====
idx = floor((xs + Vmax)/delta);
idx = min(max(idx,0), L-1);                  % mức 0..255
xq  = -Vmax + (idx + 0.5)*delta;             % giá trị sau lượng tử
eq  = xs - xq;                               % sai số lượng tử

%% ===== 6. MÃ HÓA NHỊ PHÂN 8-BIT =====
bits_mat  = dec2bin(idx, N_bit) - '0';       % Ns x 8
bitstream = reshape(bits_mat.', 1, []);      % chuỗi bit nối tiếp (MSB trước)

%% ===== 7. GIẢI MÃ (PHÍA THU) =====
rx_mat = reshape(bitstream, N_bit, []).';
idx_rx = rx_mat * (2.^(N_bit-1:-1:0)).';
xq_rx  = -Vmax + (idx_rx + 0.5)*delta;

%% ===== 8. KHÔI PHỤC TÍN HIỆU (ZOH + LỌC TÁI TẠO) =====
x_up = zeros(1, length(t));
x_up(1:M:end) = xq_rx;                       % chèn 0 giữa các mẫu
x_zoh = filter(ones(1,M), 1, x_up);          % bộ giữ bậc 0 ZOH (độ lợi = 1, không nhân M)
x_rec = filtfilt(b,a,x_zoh);                 % lọc tái tạo thông thấp làm mịn bậc thang

%% ===== 9. TÍNH SNR =====
P_sig    = mean(xs.^2);
SNR_q    = 10*log10(P_sig / mean(eq.^2));            % đo thực tế
SNR_lt   = 10*log10(P_sig / (delta^2/12));           % lý thuyết cho tín hiệu này
mid      = 200:length(t)-200;                        % bỏ hiệu ứng biên của bộ lọc
x_ref   = A1*sin(2*pi*f1*(t-3.5/Fsim)) + ...
    A2*sin(2*pi*f2*(t-3.5/Fsim));
SNR_end = 10*log10(mean(x_ref(mid).^2) / ...
    mean((x_ref(mid)-x_rec(mid)).^2));
fprintf('Buoc luong tu delta     = %.5f V\n', delta);
fprintf('So mau PCM              = %d, so bit = %d\n', length(idx), length(bitstream));
fprintf('Toc do bit              = %d bit/s\n', fs*N_bit);
fprintf('SNR luong tu (do)       = %.2f dB\n', SNR_q);
fprintf('SNR luong tu (ly thuyet)= %.2f dB\n', SNR_lt);
fprintf('SNR dau-cuoi (goc vs khoi phuc) = %.2f dB\n', SNR_end);

%% ===== 10. VẼ HÌNH =====
tw = 0.01;   % cửa sổ hiển thị 10 ms
iw = t <= tw;  is = ts <= tw;

figure(1)   % 4.4a
subplot(2,1,1); plot(t(iw)*1e3, x(iw)); grid on
title('Tín hiệu tương tự đầu vào'); xlabel('t (ms)'); ylabel('Biên độ (V)');
subplot(2,1,2); plot(t(iw)*1e3, x_f(iw)); hold on
stem(ts(is)*1e3, xs(is), 'filled'); grid on
title('Sau lọc chống chồng phổ và lấy mẫu (f_s = 8 kHz)');
xlabel('t (ms)'); ylabel('Biên độ (V)'); legend('Sau lọc','Các mẫu');

figure(2)   % 4.4b
plot(ts(is)*1e3, xs(is), 'o-'); hold on
stairs(ts(is)*1e3, xq(is), 'r', 'LineWidth', 1.2); grid on
title('Tín hiệu sau lượng tử hóa 8-bit'); xlabel('t (ms)'); ylabel('Biên độ (V)');
legend('Mẫu trước lượng tử','Sau lượng tử');

figure(3)   % 4.4c
nb = 8;
stem(1:nb, idx(1:nb), 'filled'); grid on
text(1:nb, idx(1:nb)+4, num2str(idx(1:nb).'), 'HorizontalAlignment', 'center');
xlim([0.5 nb+0.5]); ylim([0 255]);
title('Mã mức lượng tử của 8 mẫu đầu'); xlabel('Mẫu thứ'); ylabel('Mức (0..255)');
disp('8 mẫu đầu - mã nhị phân:'); disp(dec2bin(idx(1:8), N_bit));

figure(4)   % 4.4d
plot(t(iw)*1e3, x_sach(iw), 'b'); hold on
plot(t(iw)*1e3, x_rec(iw), 'r--'); grid on
title('Tín hiệu gốc và tín hiệu khôi phục'); xlabel('t (ms)'); ylabel('Biên độ (V)');
legend('Gốc (không nhiễu)','Khôi phục');

figure(5)   % 4.5a
subplot(2,1,1); plot(ts(is)*1e3, eq(is)); grid on
title('Sai số lượng tử'); xlabel('t (ms)'); ylabel('e_q (V)');
yline(delta/2,'r--'); yline(-delta/2,'r--');
subplot(2,1,2); histogram(eq, 30); grid on
title('Phân bố sai số lượng tử (kỳ vọng xấp xỉ đều trong ±\Delta/2)');

figure(6)   % phổ, minh họa chống chồng phổ
Nf = length(t); f = (0:Nf-1)*Fsim/Nf; h = 1:Nf/2;
X1 = abs(fft(x))/Nf*2;  X2 = abs(fft(x_f))/Nf*2;
subplot(2,1,1); plot(f(h)/1e3, X1(h)); grid on; title('Phổ trước lọc'); xlabel('f (kHz)');
subplot(2,1,2); plot(f(h)/1e3, X2(h)); grid on; title('Phổ sau lọc'); xlabel('f (kHz)');
xline(fs/2/1e3,'r--','f_s/2');