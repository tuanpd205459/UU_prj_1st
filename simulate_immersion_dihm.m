clear; clc; close all;

%% 1. Thong so
z = 5e-3;           % Khoang cach vat - sensor (5 mm)
N = 2048;           % So pixel
dx = 0.2e-6;     % Pixel pitch (~0.488 um)
W_sim = dx*N;       % Kich thuoc cua so mo phong (1 mm)

x = (-N/2 : N/2 - 1) * dx;
[X, Y] = meshgrid(x, x);

%% 2. Tao vat & ham truyen qua t(x,y): 3 vach hap thu yeu be rong w, khoang cach w
w = 2e-6;           % Be rong vach & khe ho (1.0 um)
h = 5*w;         % Chieu cao vach

obj = zeros(N, N);
% obj(abs(X + 2*w) <= w/2 & abs(Y) <= h/2) = 1;
% obj(abs(X)       <= w/2 & abs(Y) <= h/2) = 1;
% obj(abs(X - 2*w) <= w/2 & abs(Y) <= h/2) = 1;
obj(abs(X + w) <= w/2 & abs(Y) <= h/2) = 1;
obj(abs(X - w) <= w/2 & abs(Y) <= h/2) = 1;
alpha = 0.15 * obj;         % Do hap thu bien do yeu
t_xy  = 1 - alpha;          % Ham truyen qua: nen = 1, vat = 1 - alpha (hoac exp(-alpha))

%% 3. Mo phong truong hop khong khi (532 nm)
lam1 = 532e-9;
U_sensor1 = asm_prop(t_xy, z, lam1, dx);
I_holo1   = abs(U_sensor1).^2 - 1;       % Contrast hologram (tru nen |U_ref|^2 = 1)
U_rec1    = asm_prop(I_holo1, -z, lam1, dx);
amp_rec1    = abs(U_rec1);
figure;
imagesc(I_holo1);
title('anh hologram 1');
%% 4. Mo phong truong hop nhung dau (355 nm)
lam2 = 355e-9;
U_sensor2 = asm_prop(t_xy, z, lam2, dx);
I_holo2   = abs(U_sensor2).^2 - 1;
U_rec2    = asm_prop(I_holo2, -z, lam2, dx);
amp_rec2    = abs(U_rec2);

%% 5. Cat vung trung tam va ve do thi
% sel = abs(x) <= W_sim;
sel = abs(x) <= 15e-6;

x_um = x(sel) * 1e6;
gt_prof = obj(N/2 + 1, sel);

img1 = amp_rec1(sel, sel); img1 = img1 / max(img1(:));
prof1 = img1(ceil(end/2), :);

img2 = amp_rec2(sel, sel); img2 = img2 / max(img2(:));
prof2 = img2(ceil(end/2), :);

figure('Color', 'w');
subplot(2,2,1);
plot(x_um, gt_prof, 'r--', x_um, prof1, 'k-', 'LineWidth', 1.5);
title('532 nm - 1D Profile'); xlabel('x (\mum)'); ylabel('Normalized Intensity'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,2);
imagesc(x_um, x_um, img1); axis image xy; colormap(gca, 'gray');
title('532 nm - 2D'); xlabel('x (\mum)'); ylabel('y (\mum)');

subplot(2,2,3);
plot(x_um, gt_prof, 'r--', x_um, prof2, 'k-', 'LineWidth', 1.5);
title('355 nm - 1D Profile'); xlabel('x (\mum)'); ylabel('Normalized Intensity'); grid on;
legend('Ground truth', 'Reconstructed', 'Location', 'northeast', 'Box', 'off');

subplot(2,2,4);
imagesc(x_um, x_um, img2); axis image xy; colormap(gca, 'gray');
title('355 nm - 2D'); xlabel('x (\mum)'); ylabel('y (\mum)');

%% Ham ASM duy nhat (truyen thuan z > 0, truyen nguoc z < 0)
function U_out = asm_prop(U_in, z, lam, dx)
    [Ny, Nx] = size(U_in);
    Lx = Nx * dx;
    Ly = Ny * dx;
    fx = ifftshift((-Nx/2 : Nx/2 - 1) / Lx);
    fy = ifftshift((-Ny/2 : Ny/2 - 1) / Ly);
    [FX, FY] = meshgrid(fx, fy);

    kz_sq = (1/lam)^2 - FX.^2 - FY.^2;
    prop = kz_sq > 0;

    f_lim_x = 1 / (lam * sqrt((2*abs(z)/(2*Lx))^2 + 1));
    f_lim_y = 1 / (lam * sqrt((2*abs(z)/(2*Ly))^2 + 1));
    bl = (abs(FX) <= f_lim_x) & (abs(FY) <= f_lim_y) & prop;

    H = zeros(Ny, Nx);
    H(bl) = exp(1i * 2 * pi * z * sqrt(kz_sq(bl)));
    U_out = ifft2(fft2(U_in) .* H);
end
