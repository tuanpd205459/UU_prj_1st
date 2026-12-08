clc; clear; close all;
tic

%% 0. PATH
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261128');
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261208');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\DarkFocus-main\DarkFocus-main');
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261208');

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda0  = 639e-9;       % Wavelength in vacuum/air (m)
n_medium = 1.0;          % Refractive index of medium (1.0 = air, ~1.333 = water, etc.)
lambda   = lambda0 / n_medium;

% Chọn 8 ảnh liền kề nhau (5.00 mm -> 5.35 mm, bước 0.05 mm)
ima_list = {
    's5.00.bmp';   % 1: 5.00 mm
    's5.05.bmp';   % 2: 5.05 mm
    's5.10.bmp';   % 3: 5.10 mm
    's5.15.bmp';   % 4: 5.15 mm
    's5.20.bmp';   % 5: 5.20 mm
    's5.25.bmp';   % 6: 5.25 mm
    's5.30.bmp';   % 7: 5.30 mm
    's5.35.bmp'    % 8: 5.35 mm
};
z_planes = (5.00 : 0.05 : 5.35) * 1e-3;   % Tương ứng 8 mặt phẳng (đơn vị: m)
N_planes = numel(ima_list);
assert(N_planes == numel(z_planes), 'Số lượng ảnh và số lượng z_planes phải bằng nhau.');

bg_file = 'bg_4.5mm_Image__2026-11-28__18-06-28.bmp';

z_ref = z_planes(1);     % Mặt phẳng tham chiếu (mặt phẳng đầu tiên: 5.00 mm)
dx = 2e-6;               % Effective pixel size at hologram/sample plane (m)
dy = dx;

%% 2. READ & PREPROCESS EXPERIMENTAL HOLOGRAMS (MULTI-HEIGHT)
% Đọc ảnh đầu tiên để xác định kích thước ROI center-crop tối đa 1024 x 1024
I_first = imread(ima_list{1});
if size(I_first, 3) == 3, I_first = rgb2gray(I_first); end
[Ny_raw, Nx_raw] = size(I_first);

roi_size = min([1024, Ny_raw, Nx_raw]);
r_start  = floor((Ny_raw - roi_size)/2) + 1;
c_start  = floor((Nx_raw - roi_size)/2) + 1;
r_idx    = r_start : (r_start + roi_size - 1);
c_idx    = c_start : (c_start + roi_size - 1);

% Đọc background (nếu dùng chia nền)
% I_bg = imread(bg_file);
% if size(I_bg, 3) == 3, I_bg = rgb2gray(I_bg); end
% I_bg = double(I_bg(r_idx, c_idx));
% epsilon = 1e-6;

holograms = zeros(roi_size, roi_size, N_planes);

for k = 1:N_planes
    fprintf('Plane [%d/%d]: %.2f mm -> %s\n', k, N_planes, z_planes(k)*1e3, ima_list{k});
    I_curr = imread(ima_list{k});
    if size(I_curr, 3) == 3
        I_curr = rgb2gray(I_curr);
    end
    assert(isequal(size(I_curr), [Ny_raw, Nx_raw]), ...
        'Ảnh %s không cùng kích thước với ảnh đầu tiên.', ima_list{k});

    I_curr = double(I_curr(r_idx, c_idx));

    % Nếu muốn chia nền để khử vân sọc ngang, bỏ comment dòng dưới (và phần đọc I_bg ở trên):
    % I_curr = I_curr ./ (I_bg + epsilon);

    % Đảm bảo không âm & chuẩn hóa cường độ trung bình từng mặt phẳng
    I_curr = max(I_curr, 0);
    holograms(:,:,k) = I_curr / mean(I_curr(:));
end

[Ny, Nx, ~] = size(holograms);
FOV_x = Nx * dx;
FOV_y = Ny * dy;

fprintf('Image size: %d x %d pixels | Number of heights: %d\n', Ny, Nx, N_planes);
fprintf('FOV X: %.3f mm | FOV Y: %.3f mm\n', FOV_x*1e3, FOV_y*1e3);

area_x = FOV_x;
area_y = FOV_y;

% Coordinate axes in micrometers for plotting
x_um = ((1:Nx) - floor(Nx/2) - 1) * dx * 1e6;
y_um = ((1:Ny) - floor(Ny/2) - 1) * dy * 1e6;

amp_measured = sqrt(holograms);

%% 3. PHASE RETRIEVAL (Multi-Height Sequential GS)
Iterations = 100;

% Tính sẵn các propagator giữa các mặt phẳng liền kề (tiến & lùi)
prop_fwd = zeros(Ny, Nx, N_planes - 1);
prop_bwd = zeros(Ny, Nx, N_planes - 1);
for k = 1:(N_planes - 1)
    dz_k = z_planes(k+1) - z_planes(k);
    prop_fwd(:,:,k) = Propagator(Ny, Nx, lambda, area_y, area_x,  dz_k);
    prop_bwd(:,:,k) = Propagator(Ny, Nx, lambda, area_y, area_x, -dz_k);
end

% Propagator từ mặt phẳng tham chiếu z_ref về mặt phẳng vật (z = 0)
prop_to_obj = Propagator(Ny, Nx, lambda, area_y, area_x, -z_ref);

% Khởi tạo trường phức tại mặt phẳng 1 (pha ban đầu = 0)
u_curr = amp_measured(:,:,1) .* exp(1i * zeros(Ny, Nx));

fprintf('Đang chạy Multi-Height Phase Retrieval (%d planes, %d iterations)...\n', N_planes, Iterations);
figure('Name', 'Multi-Height Reconstruction Progress', 'Position', [200, 200, 1000, 450]);

for iter = 1:Iterations
    % 1) Quét tiến: Plane 1 -> 2 -> ... -> N_planes
    for k = 1:(N_planes - 1)
        u_prop = IFT2Dc(FT2Dc(u_curr) .* prop_fwd(:,:,k));
        u_curr = amp_measured(:,:,k+1) .* exp(1i * angle(u_prop));
    end

    % 2) Quét lùi: Plane N_planes -> N_planes-1 -> ... -> 1
    for k = N_planes:-1:2
        u_prop = IFT2Dc(FT2Dc(u_curr) .* prop_bwd(:,:,k-1));
        u_curr = amp_measured(:,:,k-1) .* exp(1i * angle(u_prop));
    end

    % Hiển thị tiến trình tại mặt phẳng vật
    if mod(iter, 10) == 0 || iter == 1 || iter == Iterations
        u_obj_rec = IFT2Dc(FT2Dc(u_curr) .* prop_to_obj);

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

u_ref = u_curr; % Trường phức đã phục hồi pha tại mặt phẳng tham chiếu z_ref

%% 3b. MULTI-PLANE PROPAGATION (Z-SCAN: z_ref - d_scan -> z_ref + d_scan)
d_scan = 0.0015;                          % unit: m (3 mm)
step_z = 0.0001;                         % Bước quét gốc (0.1 mm)
z_scan = (z_ref - d_scan) : step_z : (z_ref + d_scan);

n_show   = 10;                           % Chọn 10 mặt phẳng chia đều để hiển thị
idx_show = unique(round(linspace(1, length(z_scan), n_show)));

FT_u_ref = FT2Dc(u_ref);                 % Tính FFT của u_ref một lần để chạy nhanh

fig_amp = figure('Name', 'Multi-plane Amplitude', 'Color', 'w', 'Position', [100, 100, 1400, 500]);
t_amp = tiledlayout(fig_amp, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

fig_pha = figure('Name', 'Multi-plane Phase', 'Color', 'w', 'Position', [100, 100, 1400, 500]);
t_pha = tiledlayout(fig_pha, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = idx_show
    z_curr = z_scan(k);

    % Truyền ngược từ mặt phẳng u_ref về khoảng cách z_curr nên dùng dấu âm (-z_curr)
    prop_back = Propagator(Ny, Nx, lambda, area_y, area_x, -z_curr);
    u_z = IFT2Dc(FT_u_ref .* prop_back);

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
end

fprintf('Hoàn thành phục hồi!\n');
toc

%% 3c. ĐÁNH GIÁ FOCUS POINT / FOCUS DISTANCE BẰNG DARKFOCUS
opts.dist      = z_ref * 1e3;                % Khoảng cách tâm cần quét (mm)
opts.distRange = [-d_scan, d_scan] * 1e6;    % Dải quét quanh z_ref (um) -> [-3000, 3000] um
opts.distStep  = 10;                         % Bước quét (um) - nên để 5~10 um để bắt đỉnh nét chính xác
opts.lambda    = lambda * 1e6;               % Bước sóng trong môi trường (um) -> 0.639 um
opts.pixSize   = dx * 1e6;                   % Kích thước pixel hiệu dụng (um) -> 2 um
opts.mag       = 1;                          % Đặt = 1 vì dx đã quy đổi về mặt phẳng mẫu/hologram

adv = [];
adv.ROI          = 0;
adv.showProgress = 1;
adv.otherMethods = 0;

% Truyền ảnh hologram tại mặt phẳng tham chiếu (holograms(:,:,1)) vào DarkFocus
[z_focus, fC, DarkVolume] = DarkFocus(holograms(:,:,1), opts, adv);
fprintf('Khoảng cách focus tối ưu (DarkFocus): %.4f mm (lệch %.1f um so với z_ref = %.2f mm)\n', ...
    z_focus, (z_focus - opts.dist)*1e3, opts.dist);

% Mở GUI xem đường cong focus và chọn mặt phẳng nếu muốn tinh chỉnh thêm
DarkFocusGUI_single(fC, opts, DarkVolume);

% Tái tạo lại bằng trường phức u_ref (đã khử twin-image từ mục 3) tại đúng z_focus
z_focus_m  = z_focus * 1e-3; % Đổi về mét
prop_focus = Propagator(Ny, Nx, lambda, area_y, area_x, -z_focus_m);
u_obj_rec  = IFT2Dc(FT_u_ref .* prop_focus); % Cập nhật u_obj_rec cho mục 4

figure('Name', 'Focused Reconstruction (Multi-Height)', 'Color', 'w');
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

%% 4. CROSS-SECTION EVALUATION
%% 4. CROSS-SECTION EVALUATION

amp_rec = abs(u_obj_rec);



fig = figure('Color', 'w', 'Name', 'Select Cross-section');

ax = axes(fig);

imagesc(ax, x_um, y_um, amp_rec);

axis(ax, 'image'); colormap(ax, gray); colorbar(ax);

xlabel(ax, '$x$ ($\mu$m)'); ylabel(ax, '$y$ ($\mu$m)');

title(ax, 'Draw a line between TWO points');



h = drawline(ax, 'Color', 'r', 'LineWidth', 1.5);

wait(h);



pos = h.Position;

x_click = pos(:,1)';

y_click = pos(:,2)';



num_points = 500;

x_line = linspace(x_click(1), x_click(2), num_points);

y_line = linspace(y_click(1), y_click(2), num_points);



[X_grid, Y_grid] = meshgrid(x_um, y_um);

profile_rec = interp2(X_grid, Y_grid, amp_rec, x_line, y_line, 'linear');

distance = hypot(x_line - x_line(1), y_line - y_line(1));



figure('Color', 'w');

plot(distance, profile_rec, 'Color', '#D95319', 'LineWidth', 1.5);

grid on;

xlabel('Distance ($\mu$m)'); ylabel('Amplitude');

legend('Reconstruction');

title('Amplitude Cross-section');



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