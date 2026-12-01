fid = fopen('pcm_code.bin','rb'); code_kit = fread(fid, Inf, 'uint8');  fclose(fid);
fid = fopen('sampled.bin','rb');  xs_kit   = fread(fid, Inf, 'double'); fclose(fid);
fid = fopen('decoded.bin','rb');  xd_kit   = fread(fid, Inf, 'double'); fclose(fid);
fid = fopen('recon.bin','rb');    xr_kit   = fread(fid, Inf, 'double'); fclose(fid);

D = 2*Vmax/L;                                       % buoc luong tu = 3/256
xf       = filtfilt(sos, g, x);                     % tham chieu MATLAB
xs_ref   = xf(1:M:end);
code_ref = min(floor((min(max(xs_ref,-Vmax),Vmax) + Vmax) / D), L-1);

nb  = 100;                                          % so mau PCM bo di moi dau
idx = (nb+1) : (numel(xs_ref) - nb);

loc_max  = max(abs(xs_kit(idx) - xs_ref(idx)));     % (a) kiem tra bo loc
n_lech   = sum(code_kit(idx) ~= code_ref(idx));     % (b) doi chieu ma PCM
lech_max = max(abs(code_kit(idx) - code_ref(idx)));
eq       = xs_kit(idx) - xd_kit(idx);               % (c) sai so luong tu
eq_max   = max(abs(eq));
SNRq     = 10*log10(sum(xs_kit(idx).^2) / sum(eq.^2));
SNRlt    = 10*log10(mean(xs_kit(idx).^2) / (D^2/12));

xsach = (A1*sin(2*pi*f1*t) + A2*sin(2*pi*f2*t)).';                       % de ve hinh (khong bu tre, giong Hinh 3.7)
xref  = (A1*sin(2*pi*f1*(t-3.5/Fsim)) + A2*sin(2*pi*f2*(t-3.5/Fsim))).'; % de tinh SNR (da bu tre 3.5 mau)
mid     = 200 : numel(t)-200;
SNR_end = 10*log10(mean(xref(mid).^2) / mean((xref(mid) - xr_kit(mid)).^2));

% --- (e) Ve do thi (cua so 10 ms o giua, tranh doan bien) ---
tc  = t(:);                                  % thoi gian, vector cot
ts  = tc(1:M:end);                           % thoi diem lay mau PCM
tw1 = 0.025;  tw2 = 0.035;
is  = (ts >= tw1) & (ts <= tw2);             % mau PCM trong cua so
iw  = (tc >= tw1) & (tc <= tw2);             % diem f_sim trong cua so
eq_all = xs_kit - xd_kit;                    % sai so luong tu tren toan bo mau

% Hinh 5.1: mau truoc luong tu va sau giai ma
figure(1)
plot(ts(is)*1e3, xs_kit(is), 'o-'); hold on
stairs(ts(is)*1e3, xd_kit(is), 'r', 'LineWidth', 1.2); grid on
title('Mẫu trước lượng tử và sau giải mã (kit)');
xlabel('t (ms)'); ylabel('Biên độ (V)');
legend('Trước lượng tử', 'Sau giải mã');

% Hinh 5.2: sai so luong tu theo chi so mau
figure(2)
plot(eq_all); hold on; grid on
yline(D/2, 'r--');  yline(-D/2, 'r--');
xline(nb, 'k:');    xline(numel(eq_all)-nb, 'k:');   % ranh gioi doan bo bien
title('Sai số lượng tử (kit)');
xlabel('Chỉ số mẫu'); ylabel('e_q (V)');

% Hinh 5.3: tin hieu goc va tin hieu khoi phuc
figure(3); clf
plot(tc(iw)*1e3, xsach(iw), 'b'); hold on
plot(tc(iw)*1e3, xr_kit(iw), 'r--'); grid on
title('Tín hiệu gốc và tín hiệu khôi phục (kit)');
xlabel('t (ms)'); ylabel('Biên độ (V)');
legend('Gốc (không nhiễu)', 'Khôi phục');

% Luu hinh cho bao cao
exportgraphics(figure(1), 'hinh5_1.png', 'Resolution', 300);
exportgraphics(figure(2), 'hinh5_2.png', 'Resolution', 300);
exportgraphics(figure(3), 'hinh5_3.png', 'Resolution', 300);

% Bang 5.8: 8 mau dau tien sau doan bo bien (mau nb+1 ... nb+8)
fprintf('%4s %9s %5s %10s %9s %10s %6s\n', 'k', 'xs', 'q', 'bits', 'xd', 'eq', 'q_ref');
for k = nb+1 : nb+8
    fprintf('%4d %9.4f %5d %10s %9.4f %+10.5f %6d\n', k, xs_kit(k), code_kit(k), ...
        dec2bin(code_kit(k), 8), xd_kit(k), eq_all(k), code_ref(k));
end

% --- In ket qua tong hop cho bao cao ---
nxet = numel(idx);
fprintf('\n===== KET QUA DOI CHIEU KIT - MATLAB =====\n');
fprintf('So mau xet            = %d\n', nxet);
fprintf('n_lech                = %d (%.2f %%)\n', n_lech, 100*n_lech/nxet);
fprintf('lech_max (muc)        = %d\n', lech_max);
fprintf('loc_max (V)           = %.3e\n', loc_max);
fprintf('eq_max (V)            = %.5f   (D/2 = %.5f)\n', eq_max, D/2);
fprintf('SNRq (dB)             = %.2f\n', SNRq);
fprintf('SNRlt (dB)            = %.2f\n', SNRlt);
fprintf('SNR_end (dB)          = %.2f\n', SNR_end);