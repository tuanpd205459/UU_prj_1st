clc; clear; close all;
tic

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda = 639e-9;        % Wavelength (m)
% Danh sách đa chiều cao (Multi-height) với khoảng cách tăng dần để phủ cả tần số cao & thấp
z_planes = [2000, 3500, 5500, 8500, 13000, 19000] * 1e-6; % (m)
num_planes = length(z_planes);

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
n_glass    = 1.515;     % Chiết suất kính cover glass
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
scattering_loss = 0.3; 
amplitude = max(1.0 - scattering_loss * m_edge, 0.05);
ph = (2 * pi / lambda) * (n_med - n_glass) * delta_h;

% Hàm truyền qua phức
T = amplitude .* exp(1i * ph);

%% 3. MULTI-HEIGHT HOLOGRAM SIMULATION
holograms     = zeros(N, N, num_planes);
amp_measured  = zeros(N, N, num_planes);
props_forward = zeros(N, N, num_planes);
props_back    = zeros(N, N, num_planes);

T_spec = FT2Dc(T);
for k = 1:num_planes
    props_forward(:,:,k) = Propagator(N, lambda, area,  z_planes(k));
    props_back(:,:,k)    = Propagator(N, lambda, area, -z_planes(k));
    
    field_z = IFT2Dc(T_spec .* props_forward(:,:,k));
    holograms(:,:,k)    = abs(field_z).^2;
    amp_measured(:,:,k) = sqrt(holograms(:,:,k));
end

%% 4. VISUALIZATION (OBJECT & REPRESENTATIVE HOLOGRAMS)
figure('Name', 'Laser-Ablated Object and Multi-Height Holograms', 'Color', 'w', 'Position', [80 80 1100 750]);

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
imagesc(x_um, y_um, holograms(:,:,1)); axis image;
title(sprintf('Hologram 1 ($z_1 = %d$ $\\mu$m)', round(z_planes(1)*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

subplot(2,2,4); 
imagesc(x_um, y_um, holograms(:,:,end)); axis image;
title(sprintf('Hologram %d ($z_%d = %d$ $\\mu$m)', num_planes, num_planes, round(z_planes(end)*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

%% 5. MULTI-HEIGHT PHASE RETRIEVAL (SEQUENTIAL / PARALLEL-AVERAGED GS)
max_iter = 300;         % Số vòng lặp tối đa
epsilon  = 1e-4;        % Ngưỡng sai số tương đối (0.01%)

% Khởi tạo trường sóng tại mặt phẳng vật z = 0 bằng cách truyền ngược trung bình
u_obj = zeros(N, N);
for k = 1:num_planes
    u_obj = u_obj + IFT2Dc(FT2Dc(amp_measured(:,:,k)) .* props_back(:,:,k)) / num_planes;
end

err_I_total = zeros(max_iter, 1);
actual_iter = max_iter;

for iter = 1:max_iter
    % Cập nhật tuần tự qua tất cả các mặt phẳng chiều cao
    for k = 1:num_planes
        % 1. Lan truyền từ vật (z=0) tới mặt phẳng z_k
        u_zk_sim = IFT2Dc(FT2Dc(u_obj) .* props_forward(:,:,k));
        
        % 2. Ép biên độ đo được tại z_k, giữ nguyên pha ước lượng
        u_zk = amp_measured(:,:,k) .* exp(1i * angle(u_zk_sim));
        
        % 3. Lan truyền ngược từ z_k về mặt phẳng vật (z=0)
        u_obj = IFT2Dc(FT2Dc(u_zk) .* props_back(:,:,k));
        
        % 4. Ràng buộc vật lý tại mặt phẳng vật (tùy chọn nhưng giảm gợn & bệ pha rất mạnh):
        % Biên độ truyền qua không thể lớn hơn 1 (không có nguồn phát thêm ánh sáng)
        amp_est = min(abs(u_obj), 1.0);
        u_obj = amp_est .* exp(1i * angle(u_obj));
    end
    
    % Tính sai số cường độ tương đối trung bình trên toàn bộ các mặt phẳng
    u_obj_spec = FT2Dc(u_obj);
    err_sum = 0;
    for k = 1:num_planes
        I_rec_k = abs(IFT2Dc(u_obj_spec .* props_forward(:,:,k))).^2;
        err_sum = err_sum + norm(I_rec_k - holograms(:,:,k), 'fro') / norm(holograms(:,:,k), 'fro');
    end
    err_I_total(iter) = err_sum / num_planes;
    
    % Điều kiện dừng
    if err_I_total(iter) < epsilon
        actual_iter = iter;
        fprintf('Hội tụ tại vòng lặp %d (Mean E_I = %.4e < %.1e)\n', iter, err_I_total(iter), epsilon);
        break;
    end
end

err_I_total = err_I_total(1:actual_iter);

% Tách pha tái tạo và hiệu chỉnh pha nền về 0
phase_rec = angle(u_obj);
bg_phase = median(phase_rec(:));
phase_rec_shifted = angle(exp(1i * (phase_rec - bg_phase)));

fprintf('Final Mean Relative Intensity Error: %.4e (sau %d iterations)\n', err_I_total(end), actual_iter);

% Vẽ đường hội tụ theo thang logarit
figure('Name', 'Multi-Height Convergence Curve', 'Color', 'w', 'Position', [200, 200, 600, 420]);
semilogy(1:actual_iter, err_I_total, 'Color', '#0072BD', 'LineWidth', 1.6); hold on;
yline(epsilon, '--', 'Color', '#D95319', 'LineWidth', 1.4);
plot(actual_iter, err_I_total(end), 'o', 'MarkerSize', 7, 'MarkerFaceColor', '#D95319', 'Color', '#D95319');
grid on;
xlabel('Iteration');
ylabel('Mean Relative Intensity Error $\frac{1}{M}\sum \|I_k'''' - I_k\|_F / \|I_k\|_F$');
legend('Error Curve', sprintf('Threshold $\\epsilon = %.1e$', epsilon), ...
       sprintf('Stop at Iter %d', actual_iter), 'Location', 'northeast');
title(sprintf('Multi-Height GS Convergence (%d Planes)', num_planes));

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
    alpha = lambda * (X - N/2 - 1) / area;
    beta  = lambda * (Y - N/2 - 1) / area;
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