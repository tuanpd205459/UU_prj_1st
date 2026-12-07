clc; clear; close all;
tic

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda = 633e-9;        % Wavelength (m) - HeNe Laser
z1 = 4000e-6;           % Distance to Plane 1 (m)
z2 = 5100e-6;           % Distance to Plane 2 (m)
dz = z2 - z1;

% Grid & Pixel parameters
N = 1024;               % Grid size (N x N)
Nx = N; Ny = N;
dx = 2e-6;              % Pixel size (2 um -> FOV = 2048 um)
dy = dx;
area = dx * Nx;         % Field of View (FOV)

%% 2. TẠO VẬT MẪU (4 viền hình chữ nhật khắc laser)
um = 1e-6;
x = ((1:N) - N/2 - 1) * dx;
[X, Y] = meshgrid(x);

x_um = x * 1e6;
y_um = x * 1e6;

% --- Thông số vật lý của kính Cover Glass & Laser Ablation ---
n_glass    = 1.515;     % Chiết suất kính cover glass tại 633 nm
n_med      = 1.000;     % Chiết suất môi trường (1.000 = Air, 1.333 = Water)
etch_depth = 300e-9;    % Độ sâu rãnh khắc: 300 nm

% Tạo mặt nạ viền 4 hình chữ nhật bằng SDF (Super-Gaussian đáy phẳng)
m_edge = zeros(N);
for xc = [-360, -120, 120, 360] * um
    d_rect = max(abs(X - xc) - 65*um, abs(Y) - 380*um);
    m_edge = max(m_edge, exp(-(d_rect / (12*um)).^6));
end

% Phân bố độ sâu bị lấy đi (m)
delta_h = m_edge * etch_depth;

% --- MÔ HÌNH QUANG HỌC CỦA VẬT THỂ ---
scattering_loss = 0.05; % Giảm biên độ nhẹ 5% do tán xạ mép rãnh
amplitude = max(1.0 - scattering_loss * m_edge, 0.05);
ph = (2 * pi / lambda) * (n_med - n_glass) * delta_h;

% Hàm truyền qua phức
T = amplitude .* exp(1i * ph);

%% 3. HOLOGRAM SIMULATION
prop_z1 = Propagator(N, lambda, area, z1);
prop_z2 = Propagator(N, lambda, area, z2);

field_z1_true = IFT2Dc(FT2Dc(T) .* prop_z1);
field_z2_true = IFT2Dc(FT2Dc(T) .* prop_z2);

% Cường độ (hologram) và biên độ đo được
hologram1 = abs(field_z1_true).^2; 
hologram2 = abs(field_z2_true).^2;

amp1_measured = sqrt(hologram1);
amp2_measured = sqrt(hologram2);

%% 4. VISUALIZATION (OBJECT & HOLOGRAMS)
figure('Name', 'Laser-Ablated Object and Measured Holograms', 'Color', 'w', 'Position', [80 80 1100 750]);

subplot(2,2,1);
imagesc(x_um, y_um, amplitude); axis image;
title('Object Amplitude'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
colorbar; clim([0 1.1]); colormap gray;

subplot(2,2,2);
imagesc(x_um, y_um, ph); axis image;
title(sprintf('Object Phase Shift ($\\Delta h = %d$ nm)', round(etch_depth*1e9))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
colorbar; colormap gray;

subplot(2,2,3); 
imagesc(x_um, y_um, hologram1); axis image;
title(sprintf('Hologram 1 ($z_1 = %d$ $\\mu$m)', round(z1*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

subplot(2,2,4); 
imagesc(x_um, y_um, hologram2); axis image;
title(sprintf('Hologram 2 ($z_2 = %d$ $\\mu$m)', round(z2*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

%% 5. PHASE RETRIEVAL WITH SIMPLE STOPPING CRITERION (E_I1 < epsilon)
max_iter = 300;         % Số vòng lặp tối đa (phòng trường hợp không đạt ngưỡng)
epsilon  = 1e-4;        % Ngưỡng sai số cho phép

prop_dz       = Propagator(N, lambda, area, dz);
prop_minus_dz = Propagator(N, lambda, area, -dz);
prop_minus_z1 = Propagator(N, lambda, area, -z1);

u1 = amp1_measured .* exp(1i * zeros(N, N));
I1_true = hologram1;
err_I1  = zeros(max_iter, 1);
actual_iter = max_iter;

for iter = 1:max_iter
    % 1. Lan truyền z1 -> z2 và ép biên độ đo tại z2
    u2_sim = IFT2Dc(FT2Dc(u1) .* prop_dz);
    u2 = amp2_measured .* exp(1i * angle(u2_sim)); 
    
    % 2. Lan truyền ngược z2 -> z1
    u1_sim = IFT2Dc(FT2Dc(u2) .* prop_minus_dz); 
    
    % 3. Tính sai số giữa I1 đo và I1' tái tạo (trước khi ép lại biên độ)
    I1_rec = abs(u1_sim).^2;
    err_I1(iter) = norm(I1_rec - I1_true, 'fro') / norm(I1_true, 'fro');
    
    % 4. Ép biên độ đo tại z1 cho vòng lặp kế tiếp
    u1 = amp1_measured .* exp(1i * angle(u1_sim));
    
    % 5. Điều kiện dừng đơn giản: sai lệch nhỏ hơn epsilon
    if err_I1(iter) < epsilon
        actual_iter = iter;
        fprintf('Hội tụ tại vòng lặp %d (E_I1 = %.4e < %.1e)\n', iter, err_I1(iter), epsilon);
        break;
    end
end

% Cắt bỏ phần tử thừa nếu dừng sớm
err_I1 = err_I1(1:actual_iter);

% Tái tạo mặt phẳng vật sau khi dừng
u_obj_rec = IFT2Dc(FT2Dc(u1) .* prop_minus_z1);
phase_rec = angle(u_obj_rec);
bg_phase = median(phase_rec(:));
% phase_rec_shifted = angle(exp(1i * (phase_rec - bg_phase)));
phase_rec_shifted = angle(exp(1i * (phase_rec)));

fprintf('Final Intensity Error at Plane 1: %.4e (sau %d iterations)\n', err_I1(end), actual_iter);

% Vẽ đường hội tụ theo thang logarit và đường ngưỡng epsilon
figure('Name', 'Convergence Curve (Log Scale)', 'Color', 'w', 'Position', [200, 200, 600, 420]);
semilogy(1:actual_iter, err_I1, 'Color', '#0072BD', 'LineWidth', 1.6); hold on;
yline(epsilon, '--', 'Color', '#D95319', 'LineWidth', 1.4);
plot(actual_iter, err_I1(end), 'o', 'MarkerSize', 7, 'MarkerFaceColor', '#D95319', 'Color', '#D95319');
grid on;
xlabel('Iteration');
ylabel('Relative Intensity Error $\|I_1'''' - I_1\|_F / \|I_1\|_F$');
legend('Error Curve', sprintf('Threshold $\\epsilon = %.1e$', epsilon), ...
       sprintf('Stop at Iter %d', actual_iter), 'Location', 'northeast');
title('GS Convergence at Plane 1 (Log Scale)');
toc

%% 6. CROSS-SECTION EVALUATION (PHASE & ETCH DEPTH)
fig = figure('Color','w', 'Name','Select Cross-section on Phase');
ax = axes(fig);
imagesc(ax, x_um, y_um, phase_rec_shifted); axis(ax,'image'); colormap(ax,gray); colorbar(ax);
xlabel(ax,'$x$ ($\mu$m)'); ylabel(ax,'$y$ ($\mu$m)');
title(ax,'Draw a line across the laser-ablated groove');

h = drawline(ax,'Color','r','LineWidth',1.5);
wait(h);

pos = h.Position;
x_click = pos(:,1)';
y_click = pos(:,2)';

num_points = 500;
x_line = linspace(x_click(1), x_click(2), num_points);
y_line = linspace(y_click(1), y_click(2), num_points);

[X_grid, Y_grid] = meshgrid(x_um, y_um);
profile_true_ph = interp2(X_grid, Y_grid, ph,                x_line, y_line, 'linear');
profile_rec_ph  = interp2(X_grid, Y_grid, phase_rec_shifted, x_line, y_line, 'linear');
distance = hypot(x_line - x_line(1), y_line - y_line(1));

% Quy đổi ngược sang độ sâu khắc (nm)
scale_to_nm = lambda / (2 * pi * (n_med - n_glass)) * 1e9;
depth_true_nm = profile_true_ph * scale_to_nm;
depth_rec_nm  = profile_rec_ph  * scale_to_nm;

% Tính RMSE độ sâu khắc trên mặt cắt
rmse_depth = sqrt(mean((depth_rec_nm - depth_true_nm).^2));
fprintf('RMSE Etch Depth: %.2f nm\n', rmse_depth);

figure('Color','w', 'Position', [250, 250, 950, 420]);
subplot(1,2,1);
plot(distance, profile_true_ph, 'Color', '#0072BD', 'LineWidth', 1.6); hold on;
plot(distance, profile_rec_ph,  'Color', '#D95319', 'LineWidth', 1.6);
grid on;
xlabel('Distance ($\mu$m)'); ylabel('Phase Shift (rad)');
legend('Ground Truth', 'Reconstruction', 'Location', 'best');
title('Phase Cross-section');

subplot(1,2,2);
plot(distance, depth_true_nm, 'Color', '#0072BD', 'LineWidth', 1.6); hold on;
plot(distance, depth_rec_nm,  'Color', '#D95319', 'LineWidth', 1.6);
grid on;
xlabel('Distance ($\mu$m)'); ylabel('Ablation Depth (nm)');
legend('Ground Truth', sprintf('Reconstruction (RMSE = %.1f nm)', rmse_depth), 'Location', 'best');
title('Reconstructed Etch Depth Profile');

%% =========================================================================
%                               FUNCTIONS
% =========================================================================
function p = Propagator(N, lambda, area, z)
    [X, Y] = meshgrid(1:N, 1:N);
    alpha = lambda * (Y - N/2 - 1) / area;
    beta  = lambda * (X - N/2 - 1) / area;
    mask = (alpha.^2 + beta.^2) <= 1;
    
    p = zeros(N, N);
    p(mask) = exp(2 * pi * 1i * z * sqrt(1 - alpha(mask).^2 - beta(mask).^2) / lambda);
end

function out = FT2Dc(in)
    [Nx, Ny] = size(in);
    vx = (-1).^(1:Nx).'; 
    vy = (-1).^(1:Ny);   
    f1 = vx * vy;        
    out = f1 .* fft2(f1 .* in);
end

function out = IFT2Dc(in)
    [Nx, Ny] = size(in);
    vx = (-1).^(1:Nx).'; 
    vy = (-1).^(1:Ny);   
    f1 = vx * vy;        
    out = f1 .* ifft2(f1 .* in);
end