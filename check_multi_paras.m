clear; clc; close all;

%% 1. SYSTEM PARAMETERS SETUP (REALISTIC CMOS DIHM HARDWARE)
z1 = 5000e-6;                    % Realistic min distance z1 (500 um, limited by sensor cover glass)
dz = 1000e-6;                    % Plane spacing z2 - z1 (100 um)
z2 = z1 + dz;

% Define sweep configurations: [lambda_0 (m), refractive_index]
configs = [
    405e-9, 1.000;              % Case 1: 405 nm UV-Violet laser/LED in air
    405e-9, 1.515               % Case 2: 405 nm in immersion oil / glycerin (n = 1.515)
];
short_labels = {'405nm in Air (n=1)', '405nm in Oil (n=1.515)'};

dx = 1.12e-6;                   % Realistic small-pixel CMOS pitch (1.12 um, e.g., Sony IMX)
N  = 1024;                      % Sensor active crop (2048 x 2048 pixels for fast 2D FFT)
area = N * dx;                  % Effective FOV (~2.29 mm)
dy = dx;

% Geometric NA depends only on FOV and z (independent of lambda)
NA_geo_z1_val = 1 / sqrt(1 + (2 * z1 / area)^2);
NA_geo_z2_val = 1 / sqrt(1 + (2 * z2 / area)^2);

% Define spatial coordinates
x = (-N/2 : N/2 - 1) * dx;
y = (-N/2 : N/2 - 1) * dy;
x_um = x * 1e6;
y_um = y * 1e6;
[~, mid_y] = min(abs(y));

% ROI settings for cross-section evaluation at y = 0
x_roi_um = 40.0;                % Zoomed half-width (+/- 40 um) around center
idx_roi  = abs(x_um) <= x_roi_um;
x_cut    = x_um(idx_roi);

%% 2. CREATE DOUBLE-SLIT OBJECT (SCALED TO REALISTIC SENSOR)
object_width_um    = 2.5;       % Width of each slit (2.5 um)
object_length_um   = 40.0;      % Length of each slit (40 um)
center_distance_um = 5.0;       % Center-to-center distance (5.0 um -> 2.5 um gap)

% Convert dimensions to meters
w_m = object_width_um * 1e-6;
l_m = object_length_um * 1e-6;
d_m = center_distance_um * 1e-6;

% Create 2D spatial grid and object transmission mask (1 = transparent, 0 = opaque)
[X, Y] = meshgrid(x, y);
slit1 = (abs(X + d_m/2) <= w_m/2) & (abs(Y) <= l_m/2);
slit2 = (abs(X - d_m/2) <= w_m/2) & (abs(Y) <= l_m/2);
object_mask = double(slit1 | slit2);

% Print theoretical resolution limits to Command Window
fprintf('=== THEORETICAL RESOLUTION LIMITS (REALISTIC HARDWARE) ===\n');
fprintf('Sensor FOV:                  %.2f mm x %.2f mm (%d x %d px)\n', area*1e3, area*1e3, N, N);
fprintf('Geometric NA at z1 (500 um): %.4f\n', NA_geo_z1_val);
fprintf('Geometric NA at z2 (600 um): %.4f\n', NA_geo_z2_val);
fprintf('Nyquist Limit (2*dx):        %.2f um (%.0f nm)\n', 2 * dx * 1e6, 2 * dx * 1e9);
for i = 1:size(configs, 1)
    lam_eff = configs(i,1) / configs(i,2);
    res_z1  = lam_eff / (2 * NA_geo_z1_val);
    fprintf('Case %d [%s]: Diffraction limit at z1 = %.1f nm | System limit = %.2f um\n', ...
        i, short_labels{i}, res_z1*1e9, max(res_z1, 2*dx)*1e6);
end

%% 3. CALCULATE & PLOT PARAMETER EFFECTS ON THEORETICAL RESOLUTION
% Baseline reference parameters
lambda0_ref = configs(1,1);     % 405 nm
n_ref       = configs(1,2);     % 1.000 (Air)
z_ref       = z1;               % 500 um
fov_ref     = area;             % ~2293.8 um
dx_ref      = dx;               % 1.12 um

% Function for geometric diffraction-limited resolution: delta_diff = (lambda0 / n) / (2 * NA_geo)
calc_res_diff = @(lam, n, z, fov) (lam ./ n) ./ (2 .* (1 ./ sqrt(1 + (2 .* z ./ fov).^2)));

% Realistic hardware parameter sweep ranges
dx_range     = linspace(0.5e-6, 5.0e-6, 200);   % Pixel size: 0.5 um -> 5.0 um
fov_range    = linspace(0.5e-3, 10.0e-3, 200);  % FOV: 0.5 mm -> 10.0 mm
lambda_range = linspace(350e-9, 850e-9, 200);   % Wavelength: 350 nm (UV) -> 850 nm (NIR)
z_range      = linspace(100e-6, 10000e-6, 200); % Distance z: 100 um -> 10 mm

% Calculate exact crossover distance where diffraction limit = Nyquist limit
NA_req_cross = lambda0_ref / (2 * (2 * dx_ref));
z_cross_um   = (fov_ref / 2) * sqrt((1 / NA_req_cross^2) - 1) * 1e6;

% Initialize figure window
figure('Name', 'Realistic Parametric Resolution Analysis', 'Color', 'w', 'Position', [80, 80, 1180, 800]);

% --- Subplot 1: Effect of Pixel Size (dx) ---
subplot(2, 2, 1);
res_diff_const = calc_res_diff(lambda0_ref, n_ref, z_ref, fov_ref) * ones(size(dx_range));
res_nyquist    = 2 * dx_range;
res_total_1    = max(res_diff_const, res_nyquist);

plot(dx_range*1e6, res_diff_const*1e6, '--b', 'LineWidth', 1.5); hold on;
plot(dx_range*1e6, res_nyquist*1e6, '--r', 'LineWidth', 1.5);
plot(dx_range*1e6, res_total_1*1e6, 'k', 'LineWidth', 2.2);
xline(dx_ref*1e6, ':g', 'LineWidth', 1.8);
grid on;
title('1. Effect of CMOS Pixel Size (\Delta x)');
xlabel('Pixel size \Delta x (\mum)');
ylabel('Theoretical resolution \delta (\mum)');
legend('Geometric NA diffraction limit', 'Nyquist limit (2\Delta x)', 'System resolution', ...
    sprintf('Current (%.2f \\mum)', dx_ref*1e6), 'Location', 'northwest');

% --- Subplot 2: Effect of Field of View (FOV) ---
subplot(2, 2, 2);
res_diff_fov  = calc_res_diff(lambda0_ref, n_ref, z_ref, fov_range);
res_nyq_const = 2 * dx_ref * ones(size(fov_range));
res_total_2   = max(res_diff_fov, res_nyq_const);

plot(fov_range*1e3, res_diff_fov*1e6, '--b', 'LineWidth', 1.5); hold on;
plot(fov_range*1e3, res_nyq_const*1e6, '--r', 'LineWidth', 1.5);
plot(fov_range*1e3, res_total_2*1e6, 'k', 'LineWidth', 2.2);
xline(fov_ref*1e3, ':g', 'LineWidth', 1.8);
grid on;
title('2. Effect of Sensor Active FOV');
xlabel('FOV (mm)');
ylabel('Theoretical resolution \delta (\mum)');
legend('Geometric NA diffraction limit', 'Nyquist limit (2\Delta x)', 'System resolution', ...
    sprintf('Current (%.2f mm)', fov_ref*1e3), 'Location', 'northeast');

% --- Subplot 3: Effect of Propagation Distance (z) ---
subplot(2, 2, 3);
res_diff_z  = calc_res_diff(lambda0_ref, n_ref, z_range, fov_ref);
res_nyq_z   = 2 * dx_ref * ones(size(z_range));
res_total_3 = max(res_diff_z, res_nyq_z);

plot(z_range*1e6, res_total_3*1e6, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 4.0); hold on;
plot(z_range*1e6, res_diff_z*1e6, '--b', 'LineWidth', 1.6);
plot(z_range*1e6, res_nyq_z*1e6, '--r', 'LineWidth', 1.6);
xline(z_ref*1e6, ':g', 'LineWidth', 1.8);

set(gca, 'XScale', 'log');
xlim([100, 10000]);
% xticks([100, 200, 500, 1000, round(z_cross_um), 5000, 10000]);
xticklabels({'100', '200', '500', '1000', sprintf('%.0f', z_cross_um), '5000', '10000'});

grid on;
title('3. Effect of Sample-to-Sensor Distance z (Log Scale)');
xlabel('Propagation distance z (\mum)');
ylabel('Theoretical resolution \delta (\mum)');
legend('System resolution', 'Geometric NA diffraction limit', 'Nyquist limit (2\Delta x)', ...
    sprintf('Current z_1 (%.0f \\mum)', z_ref*1e6), 'Location', 'northwest');

% --- Subplot 4: Effect of Wavelength (\lambda_0) & Refractive Index (n) ---
subplot(2, 2, 4);
res_diff_air  = calc_res_diff(lambda_range, 1.000, z_ref, fov_ref);
res_diff_oil  = calc_res_diff(lambda_range, 1.515, z_ref, fov_ref);
res_total_air = max(res_diff_air, 2 * dx_ref);
res_total_oil = max(res_diff_oil, 2 * dx_ref);

plot(lambda_range*1e9, res_diff_air*1e6, '--b', 'LineWidth', 1.3); hold on;
plot(lambda_range*1e9, res_diff_oil*1e6, '--c', 'LineWidth', 1.3);
plot(lambda_range*1e9, res_total_air*1e6, 'b', 'LineWidth', 2.2);
plot(lambda_range*1e9, res_total_oil*1e6, 'c', 'LineWidth', 2.2);
plot(lambda_range*1e9, 2*dx_ref*ones(size(lambda_range))*1e6, '--r', 'LineWidth', 1.5);
xline(lambda0_ref*1e9, ':g', 'LineWidth', 1.8);

grid on;
title('4. Effect of Wavelength \lambda_0 & Medium n');
xlabel('Vacuum wavelength \lambda_0 (nm)');
ylabel('Theoretical resolution \delta (\mum)');
legend('Diff. limit (Air)', 'Diff. limit (Oil)', 'System (Air, n=1.0)', ...
    'System (Oil, n=1.515)', 'Nyquist limit (2\Delta x)', 'Laser (405 nm)', 'Location', 'northwest');

sgtitle('Realistic DIHM Resolution Analysis (Pixel-Limited vs. Diffraction-Limited)', 'FontSize', 14, 'FontWeight', 'bold');

%% 4. VERIFY INITIALIZED OBJECT MASK IN ROI
figure('Name', 'Object Mask ROI', 'Color', 'w', 'Position', [150, 150, 520, 440]);
imagesc(x_cut, y_um(idx_roi), object_mask(idx_roi, idx_roi));
colormap(gray); axis image; colorbar;
title(sprintf('Double-Slit Object (Width = %.1f \\mum, Gap = %.1f \\mum)', object_width_um, center_distance_um - object_width_um));
xlabel('x (\mum)');
ylabel('y (\mum)');