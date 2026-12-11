clear; clc; close all;

%% 1. THONG SO HE THONG & TAM KINH (COVER SLIP)
N     = 1024;               % So pixel mo phong
dx    = 1.5e-6;             % Pixel pitch mo phong (0.2 um)
W_sim = dx * N;             % Kich thuoc cua so mo phong (~409.6 um)

% Thong so hinh hoc tam kinh (Cover slip)
t_glass   = 100e-6;         % Tong chieu day cover slip (100 um)
z_in_glass = 30e-6;         % Do sau cua vat tinh tu mat kinh phia sensor (30 um)
                            % (Neu tinh 30 um tu mat tren thi doi thanh t_glass - 30e-6 = 70e-6)
z_med     = 5e-3;           % Khoang cach tu mat ngoai cover slip toi sensor (5 mm)

% Chiet suat cac moi truong
n_glass   = 1.515;          % Chiet suat thuy tinh (BK7 / Borosilicate ~ 1.515)
n_air     = 1.000;          % Chiet suat khong khi
n_oil     = 1.515;          % Chiet suat dau nhung (index-matched voi kinh)

x = (-N/2 : N/2 - 1) * dx;
[X, Y] = meshgrid(x, x);

%% 2. TAO VAT GIA CONG BEN TRONG KINH (2 VACH)
w = 2e-6;                   % Be rong moi vach (2.0 um)
h = 5 * w;                  % Chieu cao vach (10.0 um)

obj = zeros(N, N);
obj(abs(X + w) <= w/2 & abs(Y) <= h/2) = 1;
obj(abs(X - w) <= w/2 & abs(Y) <= h/2) = 1;

% Ham truyen qua phuc t(x,y) cua cau truc gia cong laser ben trong kinh:
% Cau truc ben trong kinh thuong gay suy giam bien do nhe (tan xa) + lech pha
alpha = 0.15 * obj;         % Do suy giam bien do
dphi  = 0.5 * pi * obj;     % Do lech pha do thay doi chiet suat vung gia cong (rad)
t_xy  = (1 - alpha) .* exp(1i * dphi);

%% 3. CASE 1: TRONG KHONG KHI (lam0 = 532 nm, Glass -> Air)
lam1 = 532e-9;
% Truyen thuan: 30 um trong kinh (n=1.515) -> 5 mm trong khong khi (n=1.0)
U_in_glass1 = asm_prop(t_xy,        z_in_glass, lam1, n_glass, dx);
U_sensor1   = asm_prop(U_in_glass1, z_med,      lam1, n_air,   dx);

I_holo1     = abs(U_sensor1).^2 - 1;    % Contrast hologram

% Tai tao nguoc (Back-propagation qua dung 2 lop moi truong)
U_back_med1 = asm_prop(I_holo1,     -z_med,      lam1, n_air,   dx);
U_rec1      = asm_prop(U_back_med1, -z_in_glass, lam1, n_glass, dx);
amp_rec1    = abs(U_rec1);

figure('Name', 'Hologram - Air');
imagesc(I_holo1); colormap(gray); axis image;
title('Contrast Hologram 1: 532 nm (Glass -> Air)');

%% 4. CASE 2: NHUNG DAU (lam0 = 355 nm, Glass -> Immersion Oil)
lam2 = 355e-9;
% Truyen thuan: 30 um trong kinh (n=1.515) -> 5 mm trong dau (n=1.515)
U_in_glass2 = asm_prop(t_xy,        z_in_glass, lam2, n_glass, dx);
U_sensor2   = asm_prop(U_in_glass2, z_med,      lam2, n_oil,   dx);

I_holo2     = abs(U_sensor2).^2 - 1;    % Contrast hologram

% Tai tao nguoc (Back-propagation qua dung 2 lop moi truong)
U_back_med2 = asm_prop(I_holo2,     -z_med,      lam2, n_oil,   dx);
U_rec2      = asm_prop(U_back_med2, -z_in_glass, lam2, n_glass, dx);
amp_rec2    = abs(U_rec2);

%% 5. CAT VUNG TRUNG TAM VA VE DO THI SO SANH
sel = abs(x) <= 15e-6;
x_um = x(sel) * 1e6;
gt_prof = obj(N/2 + 1, sel);

img1 = amp_rec1(sel, sel); img1 = img1 / max(img1(:));
prof1 = img1(ceil(end/2), :);

img2 = amp_rec2(sel, sel); img2 = img2 / max(img2(:));
prof2 = img2(ceil(end/2), :);

figure('Color', 'w', 'Position', [100, 100, 950, 720]);
subplot(2,2,1);
plot(x_um, gt_prof, 'r--', x_um, prof1, 'k-', 'LineWidth', 1.5);
title('532 nm in Air (Glass \rightarrow Air) - 1D Profile');
xlabel('x (\mum)'); ylabel('Normalized Amplitude'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,2);
imagesc(x_um, x_um, img1); axis image xy; colormap(gca, 'gray');
title('532 nm in Air - 2D Reconstructed');
xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,3);
plot(x_um, gt_prof, 'r--', x_um, prof2, 'k-', 'LineWidth', 1.5);
title('355 nm in Oil (Glass \rightarrow Oil) - 1D Profile');
xlabel('x (\mum)'); ylabel('Normalized Amplitude'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,4);
imagesc(x_um, x_um, img2); axis image xy; colormap(gca, 'gray');
title('355 nm in Oil - 2D Reconstructed');
xlabel('x (\mum)'); ylabel('y (\mum)');

%% HAM BAND-LIMITED ASM CO CHET SUAT MOI TRUONG n
function U_out = asm_prop(U_in, z, lam0, n, dx)
    [Ny, Nx] = size(U_in);
    Lx = Nx * dx;
    Ly = Ny * dx;
    
    % Buoc song hieu dung ben trong moi truong chiet suat n
    lam_eff = lam0 / n;
    
    fx = ifftshift((-Nx/2 : Nx/2 - 1) / Lx);
    fy = ifftshift((-Ny/2 : Ny/2 - 1) / Ly);
    [FX, FY] = meshgrid(fx, fy);

    % Dieu kien song lan truyen (tu dong loc bo cac thanh phan bi phan xa toan phan TIR)
    kz_sq = (1 / lam_eff)^2 - FX.^2 - FY.^2;
    prop = kz_sq > 0;

    % Gioi han tan so Band-Limited ASM theo khoang cach z va lam_eff
    f_lim_x = 1 / (lam_eff * sqrt((2 * abs(z) / (2 * Lx))^2 + 1));
    f_lim_y = 1 / (lam_eff * sqrt((2 * abs(z) / (2 * Ly))^2 + 1));
    bl = (abs(FX) <= f_lim_x) & (abs(FY) <= f_lim_y) & prop;

    H = zeros(Ny, Nx);
    H(bl) = exp(1i * 2 * pi * z * sqrt(kz_sq(bl)));
    U_out = ifft2(fft2(U_in) .* H);
end