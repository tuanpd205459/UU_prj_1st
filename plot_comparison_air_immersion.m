clear; clc; close all;

%% 1. SYSTEM PARAMETERS SETUP (REALISTIC CMOS DIHM HARDWARE)
z1 = 2000e-6;                   % Sample-to-sensor distance z1 (5000 um = 5 mm)
dx = 1e-6;                   % Realistic small-pixel CMOS pitch (1.12 um)
N  = 1024;                      % Sensor active crop (1024 x 1024 pixels)
area = N * dx;                  % Effective FOV (~1.15 mm)

% Sweep configurations: [lambda_0 (m), refractive_index]
configs = [
    405e-9, 1.000;              % Case 1: 405 nm in Air (n = 1.000)
    405e-9, 1.515               % Case 2: 405 nm in Immersion Oil (n = 1.515)
];
short_labels = {'405nm in Air (n=1)', '405nm in Oil (n=1.515)'};

% Geometric NA depends only on FOV and z
NA_geo_z1 = 1 / sqrt(1 + (2 * z1 / area)^2);

% Print theoretical resolution limits to Command Window
fprintf('=== RESOLUTION COMPARISON: AIR vs. IMMERSION OIL ===\n');
fprintf('Sensor FOV:                   %.2f mm x %.2f mm (%d x %d px)\n', area*1e3, area*1e3, N, N);
fprintf('Geometric NA at z1 (%.0f um): %.4f\n', z1*1e6, NA_geo_z1);
fprintf('Nyquist Limit (2*dx):         %.2f um (%.0f nm)\n', 2 * dx * 1e6, 2 * dx * 1e9);

for i = 1:size(configs, 1)
    lam_eff = configs(i,1) / configs(i,2);
    res_z1  = lam_eff / (2 * NA_geo_z1);
    fprintf('Case %d [%s]: Diffraction limit = %.2f um | System limit = %.2f um\n', ...
        i, short_labels{i}, res_z1*1e6, max(res_z1, 2*dx)*1e6);
end

%% 2. COMPARE EFFECT OF WAVELENGTH & MEDIUM (AIR vs. IMMERSION)
lambda_range = linspace(350e-9, 850e-9, 200);   % Wavelength sweep: 350 nm -> 850 nm

% Geometric diffraction-limited resolution: delta_diff = (lambda0 / n) / (2 * NA_geo)
calc_res_diff = @(lam, n, z, fov) (lam ./ n) ./ (2 .* (1 ./ sqrt(1 + (2 .* z ./ fov).^2)));

% Compute resolutions for Air (n = 1.000) and Immersion Oil (n = 1.515)
res_diff_air  = calc_res_diff(lambda_range, 1.000, z1, area);
res_diff_oil  = calc_res_diff(lambda_range, 1.515, z1, area);
res_total_air = max(res_diff_air, 2 * dx);
res_total_oil = max(res_diff_oil, 2 * dx);

% Plot single comparison figure
figure('Name', 'Air vs. Immersion Medium Resolution Comparison', 'Color', 'w', 'Position', [150, 150, 720, 520]);

plot(lambda_range*1e9, res_diff_air*1e6, '--b', 'LineWidth', 1.4); hold on;
plot(lambda_range*1e9, res_diff_oil*1e6, '--c', 'LineWidth', 1.4);
plot(lambda_range*1e9, res_total_air*1e6, 'b', 'LineWidth', 2.4);
plot(lambda_range*1e9, res_total_oil*1e6, 'c', 'LineWidth', 2.4);
plot(lambda_range*1e9, 2*dx*ones(size(lambda_range))*1e6, '--r', 'LineWidth', 1.6);

grid on;
title('Resolution Comparison: Air (n = 1.0) vs. Immersion Oil (n = 1.515)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Vacuum Wavelength \lambda_0 (nm)', 'FontSize', 11);
ylabel('Theoretical Resolution \delta (\mum)', 'FontSize', 11);
legend('Diff. limit (Air, n=1.0)', ...
       'Diff. limit (Oil, n=1.515)', ...
       'System limit (Air, n=1.0)', ...
       'System limit (Oil, n=1.515)', ...
       'Nyquist limit (2\Deltax)', ...
       'Location', 'northwest');