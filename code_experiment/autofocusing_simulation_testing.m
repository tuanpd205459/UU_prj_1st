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
size_edge = 30; % Tăng vừa phải để nét rõ hơn nhưng vẫn giữ được lòng rỗng

m_edge = zeros(N);
for xc = [-540, -180, 180, 540] * um
    d_rect = max(abs(X - xc) - 100*um, abs(Y) - 550*um);
    m_edge = max(m_edge, exp(-(d_rect / (size_edge*um)).^10));
end

% Phân bố độ sâu bị lấy đi (m)
delta_h = m_edge * etch_depth;

% --- MÔ HÌNH QUANG HỌC CỦA VẬT THỂ ---
scattering_loss = 0.15;  % Đặt 0.05 - 0.1 nếu muốn giả lập tán xạ nhẹ ở mép rãnh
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
figure('Name', 'Laser-Ablated Object and Measured Holograms', 'Color', 'w', 'Position', [100 100 1200 800]);

% Object amplitude
subplot(2,2,1);
imagesc(x_um, y_um, amplitude); axis image;
title('Object Amplitude'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
colorbar; clim([0 1.1]); colormap gray;

% Object phase
subplot(2,2,2);
imagesc(x_um, y_um, ph); axis image;
title(sprintf('Object Phase Shift ($\\Delta h = %d$ nm)', round(etch_depth*1e9))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
colorbar; colormap gray;

% Hologram 1
subplot(2,2,3); 
imagesc(x_um, y_um, hologram1); axis image;
title(sprintf('Hologram 1 ($z_1 = %d$ $\\mu$m)', round(z1*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

% Hologram 2
subplot(2,2,4); 
imagesc(x_um, y_um, hologram2); axis image;
title(sprintf('Hologram 2 ($z_2 = %d$ $\\mu$m)', round(z2*1e6))); 
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)'); colorbar; colormap gray;

%% 5. PHASE RETRIEVAL (Plane-to-Plane / Gerchberg-Saxton)
Iterations = 100;
prop_dz = Propagator(N, lambda, area, dz);
prop_minus_dz = Propagator(N, lambda, area, -dz);
prop_minus_z1 = Propagator(N, lambda, area, -z1);

u1 = amp1_measured .* exp(1i * zeros(N, N));

fprintf('Đang chạy vòng lặp phục hồi pha (Phase Retrieval) %d iterations...\n', Iterations);
figure('Name', 'Reconstruction Progress', 'Color', 'w', 'Position', [200, 200, 1000, 450]);

for iter = 1:Iterations
    % Lan truyền z1 -> z2
    u2_sim = IFT2Dc(FT2Dc(u1) .* prop_dz);
    u2 = amp2_measured .* exp(1i * angle(u2_sim)); 
    
    % Lan truyền ngược z2 -> z1
    u1_sim = IFT2Dc(FT2Dc(u2) .* prop_minus_dz); 
    u1 = amp1_measured .* exp(1i * angle(u1_sim));
    
    % Hiển thị tiến trình
    if mod(iter, 10) == 0 || iter == 1 || iter == Iterations
        u_obj_rec = IFT2Dc(FT2Dc(u1) .* prop_minus_z1);
        
        % Hiệu chỉnh pha nền về 0 để dễ so sánh với Ground Truth
        phase_rec = angle(u_obj_rec);
        bg_phase = median(phase_rec(:)); % Pha nền của vùng kính không bị khắc
        phase_rec_shifted = angle(exp(1i * (phase_rec - bg_phase)));
        
        subplot(1,2,1); imagesc(x_um, y_um, abs(u_obj_rec)); axis image; colormap gray;
        title(sprintf('Rec. Amplitude (Iter: %d)', iter)); colorbar; clim([0 1.2]);
        xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
        
        subplot(1,2,2); imagesc(x_um, y_um, phase_rec_shifted); axis image; colormap gray;
        title(sprintf('Rec. Phase (Iter: %d)', iter)); colorbar;
        xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
        drawnow;
    end
end
fprintf('Hoàn thành phục hồi!\n');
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
profile_rec_ph  = interp2(X_grid, Y_grid, phase_rec_shifted, x_line, y_line, 'linear');
profile_true_ph = interp2(X_grid, Y_grid, ph, x_line, y_line, 'linear');
distance = hypot(x_line - x_line(1), y_line - y_line(1));

% Quy đổi ngược từ pha phục hồi sang độ sâu khắc (nm)
depth_rec_nm  = profile_rec_ph * lambda / (2 * pi * (n_med - n_glass)) * 1e9;
depth_true_nm = profile_true_ph * lambda / (2 * pi * (n_med - n_glass)) * 1e9;

figure('Color','w', 'Position', [250, 250, 900, 400]);
subplot(1,2,1);
plot(distance, profile_true_ph, 'Color', '#0072BD', 'LineWidth', 1.5); hold on;
plot(distance, profile_rec_ph, 'Color', '#D95319', 'LineWidth', 1.5);
grid on;
xlabel('Distance ($\mu$m)'); ylabel('Phase Shift (rad)');
legend('Ground Truth', 'Reconstruction', 'Location', 'best');
title('Phase Cross-section');

subplot(1,2,2);
plot(distance, depth_true_nm, 'Color', '#0072BD', 'LineWidth', 1.5); hold on;
plot(distance, depth_rec_nm, 'Color', '#D95319', 'LineWidth', 1.5);
grid on;
xlabel('Distance ($\mu$m)'); ylabel('Ablation Depth (nm)');
legend('Ground Truth', 'Reconstruction', 'Location', 'best');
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