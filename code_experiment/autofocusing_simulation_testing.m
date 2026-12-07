clc; clear; close all;
tic

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda = 633e-9;        % Wavelength (m) - HeNe Laser
z1 = 4000e-6;            % Distance to Plane 1 (m)
z2 = 5100e-6;           % Distance to Plane 2 (m)
dz = z2 - z1;

% Grid & Pixel parameters (Tự định nghĩa kích thước lưới thay cho ảnh USAF)
N = 1024;               % Grid size (N x N)
Nx = N; Ny = N;
dx = 2e-6;            % Pixel size (104 nm)
dy = dx;
area = dx * Nx;         % Field of View (FOV)

%% 2. COORDINATE GRID & LASER-ABLATED COVER GLASS OBJECT
x = ((0:Nx-1) - (Nx-1)/2) * dx;
y = ((0:Ny-1) - (Ny-1)/2) * dy;
[X, Y] = meshgrid(x, y);

x_um = x * 1e6;
y_um = y * 1e6;
FOV_x = Nx * dx;
FOV_y = Ny * dy;

% --- Thông số vật lý của kính Cover Glass & Laser Ablation ---
n_glass = 1.515;        % Chiết suất kính borosilicate (BK7 / cover glass) tại 633 nm
n_air   = 1.000;        % Chiết suất không khí
etch_depth = 300e-9;    % Độ sâu bị laser đánh bay: 300 nm (0.3 um)

% Tạo mặt nạ hình học vùng bị laser khắc (Ví dụ: hệ thống vi kênh / vi mạch / lỗ tròn)
ablation_mask = zeros(Ny, Nx);

% 1. Ba thanh chữ nhật song song (mô phỏng rãnh khắc vi lưu / cách tử)
ablation_mask(abs(Y + 18e-6) < 3e-6 & abs(X) < 25e-6) = 1;
ablation_mask(abs(Y)         < 3e-6 & abs(X) < 25e-6) = 1;
ablation_mask(abs(Y - 18e-6) < 3e-6 & abs(X) < 25e-6) = 1;

% 2. Vòng tròn đồng tâm (mô phỏng vi thấu kính / hố khoan laser)
R = sqrt((X + 12e-6).^2 + (Y - 32e-6).^2);
ablation_mask(R < 6e-6) = 1;

% 3. Dấu cộng định vị (Alignment cross)
ablation_mask((abs(X - 18e-6) < 1.5e-6 & abs(Y - 32e-6) < 7e-6) | ...
              (abs(Y - 32e-6) < 1.5e-6 & abs(X - 18e-6) < 7e-6)) = 1;

% Làm mượt biên vết khắc để mô phỏng kích thước spot size của chùm laser (~0.5 um)
laser_spot_sigma = 0.4e-6 / dx; % Độ rộng bờ chuyển tiếp tính theo pixel
ablation_profile = imgaussfilt(ablation_mask, laser_spot_sigma);

% Phân bố độ sâu h(x,y) bị lấy đi (m)
delta_h = ablation_profile * etch_depth;

% --- MÔ HÌNH QUANG HỌC CỦA VẬT THỂ ---
% Trường hợp chuẩn: Pure Phase Object (biên độ truyền qua = 1 trên toàn bộ FOV)
% (Nếu vết khắc nhám gây tán xạ nhẹ, đổi scattering_loss thành 0.05 - 0.15)
scattering_loss = 0.0;  
amplitude = 1.0 - scattering_loss * ablation_profile;

% Độ lệch pha: vùng bị khắc mất kính nên pha trễ ít hơn -> giá trị pha âm
% Với delta_h = 300 nm, n_glass = 1.515 => delta_phi ≈ -1.53 rad
ph = (2 * pi / lambda) * (n_air - n_glass) * delta_h;

% Hàm truyền qua phức (Complex Transmission Function)
T = amplitude .* exp(1i * ph);

fprintf('\n========== SIMULATION PARAMETERS ==========\n');
fprintf('Object mode    : Laser-Ablated Cover Glass (Pure Phase)\n');
fprintf('Refractive idx : n_glass = %.3f, n_air = %.3f\n', n_glass, n_air);
fprintf('Etch depth     : %.1f nm\n', etch_depth*1e9);
fprintf('Max Phase shift: %.3f rad\n', min(ph(:)));
fprintf('Grid size      : %d x %d pixels\n', Nx, Ny);
fprintf('Pixel size     : %.2f nm\n', dx*1e9);
fprintf('FOV            : %.3f x %.3f um\n', FOV_x*1e6, FOV_y*1e6);
fprintf('Wavelength     : %.1f nm\n', lambda*1e9);
fprintf('Plane z1       : %.3f um\n', z1*1e6);
fprintf('Plane z2       : %.3f um\n', z2*1e6);
fprintf('Distance dz    : %.3f um\n', dz*1e6);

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
title('Object Amplitude (Uniform = 1)'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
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
Iterations = 300;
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
depth_rec_nm  = profile_rec_ph * lambda / (2 * pi * (n_air - n_glass)) * 1e9;
depth_true_nm = profile_true_ph * lambda / (2 * pi * (n_air - n_glass)) * 1e9;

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