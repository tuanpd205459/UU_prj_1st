clc; clear; close all;
tic

%% 0. PATH
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261128');
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda0  = 635e-9;       % Wavelength in vacuum/air (m)
n_medium = 1.0;          % Refractive index of medium (1.0 = air, ~1.333 = water, etc.)
lambda   = lambda0 / n_medium;

% z1 = 0.006;              % unit: m
% z2 = 0.0075;              % unit: m
% dz = z2 - z1;     
% dx = 2e-6;               % Effective pixel size at hologram/sample plane (m)
% dy = dx;
% 
% %% 2. READ & PREPROCESS EXPERIMENTAL HOLOGRAMS
% I_obj1 = imread('sample_5.5mm_Image__2026-11-28__18-10-00.bmp');
% I_obj2 = imread('sample_7.5mm_Image__2026-11-28__18-11-39.bmp');
% I_bg   = imread('bg_4.5mm_Image__2026-11-28__18-06-28.bmp');
%%
ima_list = {
    'sample_4.5mm_Image__2026-11-28__18-08-00.bmp';   %  1:  4.5 mm
    'sample_5mm_Image__2026-11-28__18-09-35.bmp';     %  2:  5.0 mm
    'sample_5.5mm_Image__2026-11-28__18-10-00.bmp';   %  3:  5.5 mm
    'sample_6mm_Image__2026-11-28__18-10-29.bmp';     %  4:  6.0 mm
    'sample_6.5mm_Image__2026-11-28__18-10-54.bmp';   %  5:  6.5 mm
    'sample_7mm_Image__2026-11-28__18-11-17.bmp';     %  6:  7.0 mm
    'sample_7.5mm_Image__2026-11-28__18-11-39.bmp';   %  7:  7.5 mm
    'sample_8mm_Image__2026-11-28__18-12-08.bmp';     %  8:  8.0 mm
    'sample_8.5mm_Image__2026-11-28__18-12-28.bmp';   %  9:  8.5 mm
    'sample_9mm_Image__2026-11-28__18-12-48.bmp';     % 10:  9.0 mm
    'sample_9.5mm_Image__2026-11-28__18-13-14.bmp';   % 11:  9.5 mm
    'sample_10mm_Image__2026-11-28__18-13-36.bmp';    % 12: 10.0 mm
    'sample_10.5mm_Image__2026-11-28__18-14-06.bmp';  % 13: 10.5 mm
    'sample_11mm_Image__2026-11-28__18-14-32.bmp';    % 14: 11.0 mm
    'sample_11.5mm_Image__2026-11-28__18-15-01.bmp';  % 15: 11.5 mm
    'sample_12mm_Image__2026-11-28__18-15-28.bmp';    % 16: 12.0 mm
    'sample_12.5mm_Image__2026-11-28__18-15-48.bmp';  % 17: 12.5 mm
    'sample_13mm_Image__2026-11-28__18-16-15.bmp';    % 18: 13.0 mm
};
z_list = (4.5 : 0.5 : 13) * 1e-3;   % Tương ứng 1..18 (đơn vị: m)
bg_file = 'bg_4.5mm_Image__2026-11-28__18-06-28.bmp';

idx1 = 7;   % Ví dụ: 3 -> 5.5 mm
idx2 = 12;   % Ví dụ: 7 -> 7.5 mm

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda0  = 635e-9;       % Wavelength in vacuum/air (m)
n_medium = 1.0;          % Refractive index of medium
lambda   = lambda0 / n_medium;

z1 = z_list(idx1);       % unit: m
z2 = z_list(idx2);       % unit: m
dz = z2 - z1;
dx = 2e-6;               % Effective pixel size at hologram/sample plane (m)
dy = dx;

% 2. READ & PREPROCESS EXPERIMENTAL HOLOGRAMS
fprintf('Plane 1 [%d]: %.1f mm -> %s\n', idx1, z1*1e3, ima_list{idx1});
fprintf('Plane 2 [%d]: %.1f mm -> %s\n', idx2, z2*1e3, ima_list{idx2});

I_obj1 = imread(ima_list{idx1});
I_obj2 = imread(ima_list{idx2});
I_bg   = imread(bg_file);

%%
[Ny, Nx] = size(I_obj1);
roi_size = min([1024, Ny, Nx]);
r_start = floor((Ny - roi_size)/2) + 1;
c_start = floor((Nx - roi_size)/2) + 1;
I_obj1 = I_obj1(r_start : r_start + roi_size - 1, ...
                     c_start : c_start + roi_size - 1);
I_obj2 = I_obj2(r_start : r_start + roi_size - 1, ...
                     c_start : c_start + roi_size - 1);
I_bg = I_bg(r_start : r_start + roi_size - 1, ...
                     c_start : c_start + roi_size - 1);

%%
% Convert RGB to grayscale
if size(I_obj1, 3) == 3, I_obj1 = rgb2gray(I_obj1); end
if size(I_obj2, 3) == 3, I_obj2 = rgb2gray(I_obj2); end
if size(I_bg, 3)   == 3, I_bg   = rgb2gray(I_bg);   end

I_obj1 = double(I_obj1);
I_obj2 = double(I_obj2);
I_bg   = double(I_bg);

%% IMAGE DIMENSIONS (NO CROPPING)
assert(isequal(size(I_obj1), size(I_obj2)), ...
    'Two holograms must have the same dimensions.');
assert(isequal(size(I_obj1), size(I_bg)), ...
    'Background and holograms must have the same dimensions.');

% Nếu muốn chia nền để khử vân sọc ngang, bỏ comment 3 dòng dưới:
% epsilon = 1e-6;
% I_obj1 = I_obj1 ./ (I_bg + epsilon);
% I_obj2 = I_obj2 ./ (I_bg + epsilon);

hologram1 = I_obj1;
hologram2 = I_obj2;

[Ny, Nx] = size(hologram1);

FOV_x = Nx * dx;
FOV_y = Ny * dy;

fprintf('Image size: %d x %d pixels\n', Ny, Nx);
fprintf('FOV X: %.3f mm\n', FOV_x*1e3);
fprintf('FOV Y: %.3f mm\n', FOV_y*1e3);

area_x = FOV_x;
area_y = FOV_y;

% Coordinate axes in micrometers for plotting
x_um = ((1:Nx) - floor(Nx/2) - 1) * dx * 1e6;
y_um = ((1:Ny) - floor(Ny/2) - 1) * dy * 1e6;

% Ensure non-negative & normalize mean intensity between the two planes
hologram1 = max(hologram1, 0);
hologram2 = max(hologram2, 0);

hologram1 = hologram1 / mean(hologram1(:));
hologram2 = hologram2 / mean(hologram2(:));

amp1_measured = sqrt(hologram1);
amp2_measured = sqrt(hologram2);

%% 3. PHASE RETRIEVAL (Plane-to-Plane)
Iterations = 100;
prop_dz       = Propagator(Ny, Nx, lambda, area_y, area_x, dz);
prop_minus_dz = Propagator(Ny, Nx, lambda, area_y, area_x, -dz);
prop_minus_z1 = Propagator(Ny, Nx, lambda, area_y, area_x, -z1);

u1 = amp1_measured .* exp(1i * zeros(Ny, Nx));

fprintf('Đang chạy vòng lặp phục hồi pha (Phase Retrieval) %d iterations...\n', Iterations);
figure('Name', 'Reconstruction Progress', 'Position', [200, 200, 1000, 450]);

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
        
        subplot(1,2,1);
        imagesc(x_um, y_um, abs(u_obj_rec));
        axis image; colormap gray; colorbar;
        title(sprintf('Rec. Amplitude (Iter: %d)', iter));
        xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
        
        subplot(1,2,2);
        imagesc(x_um, y_um, angle(u_obj_rec));
        axis image; colormap gray; colorbar;
        title(sprintf('Rec. Phase (Iter: %d)', iter));
        xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
        drawnow;
    end
end

%% 3b. MULTI-PLANE PROPAGATION (Z-SCAN: z1 - dz -> z1 + dz)

d_scan = 0.001;                          % unit: m
step_z = 0.0001;                         % Bước quét gốc (0.1 mm)
z_scan = (z1 - d_scan) : step_z : (z1 + d_scan);

n_show = 10;                             % Chỉ chọn 10 mặt phẳng chia đều để hiển thị
idx_show = unique(round(linspace(1, length(z_scan), n_show)));

FT_u1 = FT2Dc(u1); % Tính FFT của u1 một lần để chạy nhanh

fig_amp = figure('Name', 'Multi-plane Amplitude', 'Color', 'w', 'Position', [100, 100, 1400, 500]);
t_amp = tiledlayout(fig_amp, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

fig_pha = figure('Name', 'Multi-plane Phase', 'Color', 'w', 'Position', [100, 100, 1400, 500]);
t_pha = tiledlayout(fig_pha, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = idx_show
    z_curr = z_scan(k);
    
    % Truyền ngược từ mặt phẳng u1 về khoảng cách z_curr nên dùng dấu âm (-z_curr)
    prop_back = Propagator(Ny, Nx, lambda, area_y, area_x, -z_curr);
    u_z = IFT2Dc(FT_u1 .* prop_back);
    
    % Hiển thị Amplitude
    ax1 = nexttile(t_amp);
    imagesc(ax1, x_um, y_um, abs(u_z));
    axis(ax1, 'image', 'off'); colormap(ax1, gray);
    title(ax1, sprintf('$z = %.2f$ mm', z_curr * 1e3));
    
    % Hiển thị Phase
    ax2 = nexttile(t_pha);
    imagesc(ax2, x_um, y_um, angle(u_z));
    axis(ax2, 'image', 'off'); colormap(ax2, gray);
    title(ax2, sprintf('$z = %.2f$ mm', z_curr * 1e3));
end%%
fprintf('Hoàn thành phục hồi!\n');
toc
%% 3c. ĐÁNH GIÁ FOCUS POINT / FOCUS DISTANCE BẰNG DARKFOCUS
% Đảm bảo đã addpath tới thư mục chứa DarkFocus và DarkFocusGUI_single
% addpath('duong_dan_toi_thu_muc_DarkFocus');

opts.dist      = z1 * 1e3;                   % Khoảng cách tâm cần quét (mm) -> 9 mm
opts.distRange = [-d_scan, d_scan] * 1e6;    % Dải quét quanh z1 (um) -> [-400, 400] um
opts.distStep  = 10;                         % Bước quét (um) - nên để 5~10 um để bắt đỉnh nét chính xác
opts.lambda    = lambda * 1e6;               % Bước sóng trong môi trường (um) -> 0.635 um
opts.pixSize   = dx * 1e6;                   % Kích thước pixel hiệu dụng (um) -> 2 um
opts.mag       = 1;                          % Đặt = 1 vì dx đã quy đổi về mặt phẳng mẫu/hologram

adv = [];
adv.ROI          = 0;
adv.showProgress = 1;
adv.otherMethods = 0;
roi_size = min([1024, Ny, Nx]);
r_start = floor((Ny - roi_size)/2) + 1;
c_start = floor((Nx - roi_size)/2) + 1;
holo_roi = hologram1(r_start : r_start + roi_size - 1, ...
                     c_start : c_start + roi_size - 1);

[z_focus, fC, DarkVolume] = DarkFocus(holo_roi, opts, adv);
% Chạy DarkFocus trên hologram1 (ảnh cường độ đã chuẩn hóa)
% [z_focus, fC, DarkVolume] = DarkFocus(hologram1, opts, adv);
fprintf('Khoảng cách focus tối ưu (DarkFocus): %.4f mm (lệch %.1f um so với z1 = %.2f mm)\n', ...
    z_focus, (z_focus - opts.dist)*1e3, opts.dist);

% Mở GUI xem đường cong focus và chọn mặt phẳng nếu muốn tinh chỉnh thêm
DarkFocusGUI_single(fC, opts, DarkVolume);

% Tái tạo lại bằng trường phức u1 (đã khử twin-image từ mục 3) tại đúng z_focus
z_focus_m  = z_focus * 1e-3; % Đổi về mét
prop_focus = Propagator(Ny, Nx, lambda, area_y, area_x, -z_focus_m);
u_obj_rec  = IFT2Dc(FT2Dc(u1) .* prop_focus); % Cập nhật luôn u_obj_rec để mục 4 cắt cross-section tại điểm nét nhất

figure('Name', 'Focused Reconstruction (Phase Retrieval)', 'Color', 'w');
subplot(1,2,1);
imagesc(x_um, y_um, abs(u_obj_rec));
axis image; colormap gray; colorbar;
title(sprintf('Focused Amplitude ($z = %.3f$ mm)', z_focus));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

subplot(1,2,2);
imagesc(x_um, y_um, angle(u_obj_rec));
axis image; colormap gray; colorbar;
title(sprintf('Focused Phase ($z = %.3f$ mm)', z_focus));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

%%
% %% 4. CROSS-SECTION EVALUATION
% amp_rec = abs(u_obj_rec);
% 
% fig = figure('Color', 'w', 'Name', 'Select Cross-section');
% ax = axes(fig);
% imagesc(ax, x_um, y_um, amp_rec);
% axis(ax, 'image'); colormap(ax, gray); colorbar(ax);
% xlabel(ax, '$x$ ($\mu$m)'); ylabel(ax, '$y$ ($\mu$m)');
% title(ax, 'Draw a line between TWO points');
% 
% h = drawline(ax, 'Color', 'r', 'LineWidth', 1.5);
% wait(h);
% 
% pos = h.Position;
% x_click = pos(:,1)';
% y_click = pos(:,2)';
% 
% num_points = 500;
% x_line = linspace(x_click(1), x_click(2), num_points);
% y_line = linspace(y_click(1), y_click(2), num_points);
% 
% [X_grid, Y_grid] = meshgrid(x_um, y_um);
% profile_rec = interp2(X_grid, Y_grid, amp_rec, x_line, y_line, 'linear');
% distance = hypot(x_line - x_line(1), y_line - y_line(1));
% 
% figure('Color', 'w');
% plot(distance, profile_rec, 'Color', '#D95319', 'LineWidth', 1.5);
% grid on;
% xlabel('Distance ($\mu$m)'); ylabel('Amplitude');
% legend('Reconstruction');
% title('Amplitude Cross-section');

%% =========================================================================
%                               FUNCTIONS
% =========================================================================
function p = Propagator(Ny, Nx, lambda, area_y, area_x, z)
    [X, Y] = meshgrid(1:Nx, 1:Ny);
    alpha = lambda * (X - floor(Nx/2) - 1) / area_x;
    beta  = lambda * (Y - floor(Ny/2) - 1) / area_y;
    mask = (alpha.^2 + beta.^2) <= 1;
    
    p = zeros(Ny, Nx);
    p(mask) = exp(2 * pi * 1i * z * sqrt(1 - alpha(mask).^2 - beta(mask).^2) / lambda);
end

function out = FT2Dc(in)
    [Ny, Nx] = size(in);
    vy = (-1).^(1:Ny).';
    vx = (-1).^(1:Nx);
    f1 = vy * vx;
    out = f1 .* fft2(f1 .* in);
end

function out = IFT2Dc(in)
    [Ny, Nx] = size(in);
    vy = (-1).^(1:Ny).';
    vx = (-1).^(1:Nx);
    f1 = vy * vx;
    out = f1 .* ifft2(f1 .* in);
end