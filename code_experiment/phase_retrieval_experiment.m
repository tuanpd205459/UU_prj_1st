clc; clear; close all;
tic

%% 0. PATH
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\data_experiment\data_20261128');

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda0  = 635e-9;       % Wavelength in vacuum/air (m)
n_medium = 1.0;          % Refractive index of medium (1.0 = air, ~1.333 = water, etc.)
lambda   = lambda0 / n_medium;

z1 = 0.006;       % 1.5 cm
z2 = 0.0075;      % 1.65 cm
dz = z2 - z1;     % 0.0015 m = 1.5 mm

dx = 2e-6;               % Effective pixel size at hologram/sample plane (m)
dy = dx;

%% 2. READ & PREPROCESS EXPERIMENTAL HOLOGRAMS

%% 2. READ & PREPROCESS EXPERIMENTAL HOLOGRAMS
I_obj1 = imread('sample_6mm_Image__2026-11-28__18-10-29.bmp');
I_obj2 = imread('sample_7.5mm_Image__2026-11-28__18-11-39.bmp');
I_bg   = imread('bg_4.5mm_Image__2026-11-28__18-06-28.bmp');

% Convert RGB to grayscale (trước khi ép kiểu double để tránh mất dữ liệu nếu ảnh > 8-bit)
if size(I_obj1, 3) == 3, I_obj1 = rgb2gray(I_obj1); end
if size(I_obj2, 3) == 3, I_obj2 = rgb2gray(I_obj2); end
if size(I_bg, 3)   == 3, I_bg   = rgb2gray(I_bg);   end

I_obj1 = double(I_obj1);
I_obj2 = double(I_obj2);
I_bg   = double(I_bg);

% Check image dimensions
assert(isequal(size(I_obj1), size(I_bg)) && isequal(size(I_obj2), size(I_bg)), ...
    'Sample 1, Sample 2, and background images must have the same dimensions.');

% Background normalization (Division: I_obj / I_bg)
epsilon = 1e-6;
I_norm1 = I_obj1 ./ (I_bg + epsilon);
I_norm2 = I_obj2 ./ (I_bg + epsilon);

% Crop both images to the same square size N x N (center crop)
sz = min([size(I_norm1, 1), size(I_norm1, 2), size(I_norm2, 1), size(I_norm2, 2)]);
hologram1 = centerCropSquare(I_norm1, sz);
hologram2 = centerCropSquare(I_norm2, sz);

N = sz;
area = dx * N; % Field of View (m)

% Coordinate axes in micrometers for plotting
x_um = ((1:N) - N/2 - 1) * dx * 1e6;
y_um = x_um;

% Ensure non-negative & normalize mean intensity between the two planes
hologram1 = max(hologram1, 0);
hologram2 = max(hologram2, 0);

hologram1 = hologram1 / mean(hologram1(:));
hologram2 = hologram2 / mean(hologram2(:));

amp1_measured = sqrt(hologram1);
amp2_measured = sqrt(hologram2);


%% 3. PHASE RETRIEVAL (Plane-to-Plane)
Iterations = 300;
prop_dz       = Propagator(N, lambda, area, dz);
prop_minus_dz = Propagator(N, lambda, area, -dz);
prop_minus_z1 = Propagator(N, lambda, area, -z1);

u1 = amp1_measured .* exp(1i * zeros(N, N));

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
fprintf('Hoàn thành phục hồi!\n');
toc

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
function out = centerCropSquare(in, sz)
    [H, W] = size(in);
    r0 = floor((H - sz)/2) + 1;
    c0 = floor((W - sz)/2) + 1;
    out = in(r0:r0+sz-1, c0:c0+sz-1);
end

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
