clear; clc; close all;

%% 1. THONG SO LUOI MO PHONG & HINH HOC
% Luoi mo phong dung chung cho ca 2 case (cung cua so, cung pixel) de so sanh cong bang.
%   - dx   phai du nho de Nyquist (1/(2dx)) >= tan so can phan giai
%   - W    (= N*dx) quyet dinh NA kha dung: tan(theta_max) ~ W/(2*z_med)
dx    = 0.25e-6;             % Pixel pitch mo phong (0.5 um) -> Nyquist = 1.0 1/um
N     = 2048;               % So pixel moi chieu (2^k cho FFT nhanh)
W_sim = N * dx;             % Cua so mo phong (~2.048 mm)

% Hinh hoc tam kinh (Cover slip)
t_glass    = 100e-6;        % Tong chieu day cover slip (100 um)
z_in_glass = 30e-6;         % Do sau cua vat tinh tu mat kinh phia sensor (30 um)
                            % (Neu tinh 30 um tu mat tren thi doi thanh t_glass - 30e-6)
z_med      = 3e-3;          % Khoang cach tu mat ngoai cover slip toi sensor (5 mm)
assert(z_in_glass <= t_glass, 'z_in_glass phai nho hon chieu day cover slip');

% Buoc song & chiet suat (co tan sac)
lam1 = 639e-9;              % Case 1: khong khi
lam2 = lam1/1.515;              % Case 2: dau nhung
n_air    = 1.0;
n_glass1 = n_bk7(lam1);     % BK7 @ 532 nm ~ 1.5195
n_glass2 = n_bk7(lam2);     % BK7 @ 355 nm ~ 1.5382
n_oil2   = n_glass2;        % Dau index-matched voi kinh TAI 355 nm (ly tuong hoa)

% Luoi toa do: lech nua pixel de doi xung qua x = 0 va canh vach khong
% roi dung vao tam pixel (tranh sai so lam tron o bien)
x = ((-N/2 : N/2 - 1) + 0.5) * dx;

%% 2. VAT GIA CONG BEN TRONG KINH (2 VACH)
w = 2e-6;                   % Be rong moi vach (2.0 um)
h = 5 * w;                  % Chieu cao vach (10.0 um)

mx = (abs(x + w) <= w/2) | (abs(x - w) <= w/2);   % 1 x N
my = (abs(x) <= h/2);                             % 1 x N
obj = double(my(:) & mx);                         % N x N (hang = y, cot = x)

% Ham truyen qua phuc t(x,y): suy giam bien do nhe + lech pha
alpha = 0.15 * obj;
dphi  = 0.5 * pi * obj;     % Co the giam xuong (vd 0.1*pi) de bot artefact |dU|^2 / twin image
t_xy  = (1 - alpha) .* exp(1i * dphi);

%% 3. KIEM TRA THIET KE (cutoff tan so vs Nyquist)
fprintf('--- Kiem tra thiet ke: dx = %.2f um, W = %.3f mm, z = %.1f mm ---\n', ...
        dx*1e6, W_sim*1e3, z_med*1e3);
design_report('532 nm, Glass->Air', lam1, n_air,  z_med, W_sim, dx);
design_report('355 nm, Glass->Oil', lam2, n_oil2, z_med, W_sim, dx);
fprintf('Vat: cap vach pitch %.1f um -> f co ban = %.3f 1/um\n\n', 2*w*1e6, 1/(2*w*1e6));

%% 4. CASE 1: TRONG KHONG KHI (lam0 = 532 nm, Glass -> Air)
U_in_glass1 = asm_prop(t_xy,        z_in_glass, lam1, n_glass1, dx);
U_sensor1   = asm_prop(U_in_glass1, z_med,      lam1, n_air,    dx);
I_holo1     = abs(U_sensor1).^2 - 1;              % Contrast hologram

% Tai tao nguoc (dung thu tu nguoc: moi truong truoc, kinh sau)
U_back_med1 = asm_prop(I_holo1,     -z_med,      lam1, n_air,    dx);
U_rec1      = asm_prop(U_back_med1, -z_in_glass, lam1, n_glass1, dx);
amp_rec1    = abs(U_rec1);

%% 5. CASE 2: NHUNG DAU (lam0 = 355 nm, Glass -> Immersion Oil)
U_in_glass2 = asm_prop(t_xy,        z_in_glass, lam2, n_glass2, dx);
U_sensor2   = asm_prop(U_in_glass2, z_med,      lam2, n_oil2,   dx);
I_holo2     = abs(U_sensor2).^2 - 1;              % Contrast hologram

U_back_med2 = asm_prop(I_holo2,     -z_med,      lam2, n_oil2,   dx);
U_rec2      = asm_prop(U_back_med2, -z_in_glass, lam2, n_glass2, dx);
amp_rec2    = abs(U_rec2);

%% 6. CAT VUNG TRUNG TAM, TINH CHI SO DINH LUONG
sel  = abs(x) <= 15e-6;
x_um = x(sel) * 1e6;
gt_prof = obj(N/2, sel);                          % hang y = -0.25 um (nam trong vach)

img1 = amp_rec1(sel, sel); img1 = img1 / max(img1(:));
prof1 = img1(ceil(end/2), :);

img2 = amp_rec2(sel, sel); img2 = img2 / max(img2(:));
prof2 = img2(ceil(end/2), :);

% Vung tam 2 vach (|x| ~ w) va vung giua khe (|x| < w/4)
bar_c = abs(abs(x_um) - w*1e6) <= 0.25 * w*1e6;
gap_c = abs(x_um) <= 0.25 * w*1e6;

vis1  = 1 - mean(prof1(gap_c)) / mean(prof1(bar_c));   % do tuong phan o khe (1 = tach hoan toan)
vis2  = 1 - mean(prof2(gap_c)) / mean(prof2(bar_c));
rmse1 = sqrt(mean((prof1 - gt_prof).^2));
rmse2 = sqrt(mean((prof2 - gt_prof).^2));

fprintf('532 nm Air : gap visibility = %.3f, RMSE vs ground truth = %.3f\n', vis1, rmse1);
fprintf('355 nm Oil : gap visibility = %.3f, RMSE vs ground truth = %.3f\n', vis2, rmse2);

%% 7. VE DO THI
figure('Name', 'Contrast holograms', 'Color', 'w', 'Position', [60, 60, 1000, 450]);
subplot(1,2,1);
imagesc(x*1e3, x*1e3, I_holo1); axis image xy; colormap(gca, 'gray');
title('Contrast Hologram: 639 nm (Glass \rightarrow Air)');
xlabel('x (mm)'); ylabel('y (mm)');
subplot(1,2,2);
imagesc(x*1e3, x*1e3, I_holo2); axis image xy; colormap(gca, 'gray');
title('Contrast Hologram: 421 nm (Glass \rightarrow Oil)');
xlabel('x (mm)'); ylabel('y (mm)');

figure('Color', 'w', 'Position', [100, 100, 950, 720]);
subplot(2,2,1);
plot(x_um, gt_prof, 'r--', x_um, prof1, 'k-', 'LineWidth', 1.5);
title(sprintf('532 nm in Air - 1D Profile (V = %.2f)', vis1));
xlabel('x (\mum)'); ylabel('Normalized Amplitude'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,2);
imagesc(x_um, x_um, img1); axis image xy; colormap(gca, 'gray');
title('639 nm in Air - 2D Reconstructed');
xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,3);
plot(x_um, gt_prof, 'r--', x_um, prof2, 'k-', 'LineWidth', 1.5);
title(sprintf('421 nm in Oil - 1D Profile (V = %.2f)', vis2));
xlabel('x (\mum)'); ylabel('Normalized Amplitude'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,4);
imagesc(x_um, x_um, img2); axis image xy; colormap(gca, 'gray');
title('639 nm in Oil - 2D Reconstructed');
xlabel('x (\mum)'); ylabel('y (\mum)');


figure('Name', 'Sample in Glass', 'Color', 'w', 'Position', [120, 120, 950, 720]);

subplot(2,2,1);
imagesc(x_um, x_um, abs(t_xy(sel, sel))); axis image xy; colormap(gca, 'gray'); colorbar;
title('Mau goc trong kinh: Bien do |t(x,y)| (z = 0)');
xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,2);
imagesc(x_um, x_um, angle(t_xy(sel, sel))/pi); axis image xy; colormap(gca, 'parula'); colorbar;
title('Mau goc trong kinh: Pha \angle t(x,y) / \pi (z = 0)');
xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,3);
imagesc(x_um, x_um, abs(U_in_glass1(sel, sel))); axis image xy; colormap(gca, 'gray'); colorbar;
title(sprintf('Mat day kinh (z = 30 \\mum): |U_{in\\_glass1}| (%.0f nm)', lam1*1e9));
xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,4);
imagesc(x_um, x_um, abs(U_in_glass2(sel, sel))); axis image xy; colormap(gca, 'gray'); colorbar;
title(sprintf('Mat day kinh (z = 30 \\mum): |U_{in\\_glass2}| (%.1f nm)', lam2*1e9));
xlabel('x (\mum)'); ylabel('y (\mum)');
%% ================== HAM CUC BO ==================

% Band-limited ASM co chiet suat moi truong n (khong zero-padding: cua so = Lx x Ly)
function U_out = asm_prop(U_in, z, lam0, n, dx)
    [Ny, Nx] = size(U_in);
    Lx = Nx * dx;
    Ly = Ny * dx;

    lam_eff = lam0 / n;                          % Buoc song hieu dung trong moi truong n

    fx = ifftshift((-Nx/2 : Nx/2 - 1) / Lx);     % 1 x Nx
    fy = ifftshift((-Ny/2 : Ny/2 - 1) / Ly).';   % Ny x 1 (implicit expansion, khong can meshgrid)

    % Dieu kien song lan truyen (tu loc thanh phan evanescent / TIR)
    kz_sq = (1 / lam_eff)^2 - fx.^2 - fy.^2;
    prop  = kz_sq > 0;

    % Gioi han Band-Limited ASM (Matsushima): chong wrap-around o bien cua so
    % Khong pad nen buoc tan so la 1/L  ->  (2*z/L)^2
    f_lim_x = 1 / (lam_eff * sqrt((2 * abs(z) / Lx)^2 + 1));
    f_lim_y = 1 / (lam_eff * sqrt((2 * abs(z) / Ly)^2 + 1));
    bl = (abs(fx) <= f_lim_x) & (abs(fy) <= f_lim_y) & prop;

    H = zeros(Ny, Nx);
    H(bl) = exp(1i * 2 * pi * z * sqrt(kz_sq(bl)));
    U_out = ifft2(fft2(U_in) .* H);
end

% Chiet suat BK7 theo Sellmeier (lam0 tinh bang m)
function n = n_bk7(lam0)
    l2 = (lam0 * 1e6)^2;                         % um^2
    n = sqrt(1 + 1.03961212  * l2 / (l2 - 0.00600069867) ...
               + 0.231792344 * l2 / (l2 - 0.0200179144)  ...
               + 1.01046945  * l2 / (l2 - 103.560653));
end

% In ra cutoff thuc su va yeu to nao dang gioi han
function design_report(name, lam0, n_med, z, W, dx)
    lam_eff = lam0 / n_med;
    f_k   = 1 / lam_eff;                                   % song lan truyen (TIR)
    f_win = 1 / (lam_eff * sqrt((2 * z / W)^2 + 1));       % cua so W
    f_nyq = 1 / (2 * dx);                                  % Nyquist
    [f_eff, idx] = min([f_k, f_win, f_nyq]);
    lim = {'song lan truyen (TIR)', 'cua so W', 'Nyquist dx'};
    fprintf('%s: f_eff = %.3f 1/um (NA ~ %.2f, chu ky nho nhat ~ %.2f um) | gioi han boi: %s\n', ...
            name, f_eff * 1e-6, f_eff * lam0, 1e6 / f_eff, lim{idx});
    fprintf('    [1/lam_eff = %.2f | cua so = %.3f | Nyquist = %.2f] (1/um)\n', ...
            f_k * 1e-6, f_win * 1e-6, f_nyq * 1e-6);
end