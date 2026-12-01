% --- Buoc 1: tao du lieu cho kit (thong so lay tu Chuong 4) ---
clc; clear; close all;

N_bit = 8;  L = 2^N_bit;
fs    = 8000;  Fsim = 64000;  M = Fsim/fs;      % M = 8
T     = 0.1;
t     = 0 : 1/Fsim : T-1/Fsim;                  % 6400 diem
f1 = 300;   A1 = 1;
f2 = 1000;  A2 = 0.5;
f_int = 6000;  A_int = 0.3;                     % nhieu ngoai bang
Vmax  = A1 + A2;                                % = 1.5, phai trung VMAX trong pcm8.c

x = A1*sin(2*pi*f1*t) + A2*sin(2*pi*f2*t) + A_int*sin(2*pi*f_int*t);
x = x(:);                                       % vector cot

Wp = 3400/(Fsim/2);  Ws = 4600/(Fsim/2);
Gp = 3;  Gs = 40;
[n, Wc]   = buttord(Wp, Ws, Gp, Gs);
[z, p, k] = butter(n, Wc);
[sos, g]  = zp2sos(z, p, k);                    % dang SOS cho chuong trinh C

fid = fopen('input.bin', 'wb');  fwrite(fid, x, 'double');  fclose(fid);
fid = fopen('sos.bin', 'wb');
fwrite(fid, [size(sos,1); g; reshape(sos.', [], 1)], 'double');
fclose(fid);

fprintf('n = %d, so phan SOS = %d, g = %.6g\n', n, size(sos,1), g);
fprintf('N = %d diem, dinh |x| = %.4f V\n', numel(x), max(abs(x)));