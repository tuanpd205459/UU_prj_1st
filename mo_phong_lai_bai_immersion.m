% -------------------------------------------------------------------------
% Simulation of Immersion DIHM (Figures 3 and 4)
% Exact parameters from Garcia-Sucerquia et al., Opt. Lett. 31(9), 1211 (2006)
% -------------------------------------------------------------------------
clear; clc; close all;

%% 1. Physical & Geometrical Parameters
L = 15.0e-3;        % Source-to-CCD distance: 15 mm
W = 12.3e-3;        % CCD active area width: 1.23 cm
z_obj = 400.0e-6;   % Source-to-beads distance: 400 um
d_beads = 1.09e-6;  % Latex bead diameter / dimer separation: 1.09 um
N_ccd = 1024;       % CCD sampling (paper uses 2048x2048; 1024x1024 is well above Nyquist)

% Reconstruction plane for Kirchhoff-Helmholtz far-field kernel Eq. (1):
% z_rec = z_obj + z_obj^2 / L (~410.7 - 411.2 um) compensates quadratic phase
z_rec = 411.2e-6;

% Screen coordinates
x_ccd = linspace(-W/2, W/2, N_ccd);
[X, Y] = meshgrid(x_ccd, x_ccd);
R_scr = sqrt(X.^2 + Y.^2 + L^2);
u_scr = X ./ R_scr;

% Smooth illumination envelope from the 0.5 um pinhole (suppresses square-edge ringing)
sigma_ill = W / 2.6;
env = exp(-(X.^2 + Y.^2) / (2 * sigma_ill^2));

%% 2. Run Simulation for Air (532 nm) and Oil Immersion (355 nm)
[len_3, prof_3, img_3] = simulate_dimer(532e-9, L, W, z_obj, z_rec, d_beads, x_ccd, X, Y, R_scr, u_scr, env);
[len_4, prof_4, img_4] = simulate_dimer(355e-9, L, W, z_obj, z_rec, d_beads, x_ccd, X, Y, R_scr, u_scr, env);

fprintf('Fig 3B center intensity: %.3f\n', prof_3(ceil(end/2)));
fprintf('Fig 4B center minimum:   %.3f\n', prof_4(ceil(end/2)));

%% 3. Plot Matching Fig. 3 (B, C) and Fig. 4 (B, C)
figure('Color', 'w', 'Position', [100, 100, 950, 750]);

% Fig 3B: 532 nm 1D profile
subplot(2, 2, 1);
plot(len_3, prof_3, 'k-', 'LineWidth', 2.0);
xlim([0, 4]); ylim([0, 1.05]);
xticks(0:1:4); yticks(0:0.2:1.0);
xlabel('Length (\mum)', 'FontSize', 11);
ylabel('Normalized Intensity', 'FontSize', 11);
title('Simulated Fig. 3B — Air (\lambda = 532 nm, Unresolved)', 'FontSize', 11.5);
grid on;
legend('Simulated (\lambda = 532 nm)', 'Location', 'northeast', 'Box', 'off');

% Fig 3C: 532 nm 2D reconstruction
subplot(2, 2, 2);
imagesc([0, 4], [0, 4], img_3, [0, 1]);
axis image xy;
colormap(gca, 'gray');
xlabel('x (\mum)', 'FontSize', 10);
ylabel('y (\mum)', 'FontSize', 10);
title('Simulated Fig. 3C (4 \times 4 \mum^2)', 'FontSize', 11.5);

% Fig 4B: 355 nm 1D profile
subplot(2, 2, 3);
plot(len_4, prof_4, 'k-', 'LineWidth', 2.0);
xlim([0, 4]); ylim([0, 1.05]);
xticks(0:1:4); yticks(0:0.2:1.0);
xlabel('Length (\mum)', 'FontSize', 11);
ylabel('Normalized Intensity', 'FontSize', 11);
title('Simulated Fig. 4B — Oil Immersion (\lambda_{eff} = 355 nm, Resolved)', 'FontSize', 11.5);
grid on;
legend('Simulated (\lambda_{eff} = 355 nm)', 'Location', 'northeast', 'Box', 'off');

% Fig 4C: 355 nm 2D reconstruction
subplot(2, 2, 4);
imagesc([0, 4], [0, 4], img_4, [0, 1]);
axis image xy;
colormap(gca, 'gray');
xlabel('x (\mum)', 'FontSize', 10);
ylabel('y (\mum)', 'FontSize', 10);
title('Simulated Fig. 4C (4 \times 4 \mum^2)', 'FontSize', 11.5);

%% ------------------------------------------------------------------------
function [length_um, I_line, I_2d] = simulate_dimer(lam, L, W, z_obj, z_rec, d_beads, x_ccd, X, Y, R_scr, u_scr, env)
    fov = 4.0e-6;
    N_rec = 161;
    k = 2 * pi / lam;

    % Reference wave from point source at origin
    U_ref = env .* exp(1i * k * R_scr) ./ R_scr;

    % Two point sources separated by d_beads along x at z = z_obj
    U_obj = zeros(size(U_ref));
    for xp = [-d_beads/2, d_beads/2]
        rp = sqrt(xp^2 + z_obj^2);
        dp = sqrt((X - xp).^2 + Y.^2 + (L - z_obj)^2);
        U_obj = U_obj + 1e-5 * (exp(1i * k * rp) / rp) .* exp(1i * k * dp) ./ dp;
    end

    % Contrast hologram: I_tilde = |U_ref + U_obj|^2 - |U_ref|^2
    I_tilde = abs(U_ref + U_obj).^2 - abs(U_ref).^2;

    % Kirchhoff-Helmholtz transform integrand (Eq. 1)
    integrand_base = I_tilde .* exp(1i * k * z_rec * L ./ R_scr);

    % 1. Exact 1D intensity profile along y = 0, length 0..4 um
    x_line = linspace(-fov/2, fov/2, 201);
    K_line = zeros(size(x_line));
    for idx = 1:numel(x_line)
        K_line(idx) = sum(integrand_base .* exp(1i * k * x_line(idx) * u_scr), 'all');
    end
    I_line = abs(K_line).^2;
    I_line = I_line / max(I_line);

    % 2. 2D holographic reconstruction |K(r)|^2 via uniform (u, v) resampling + 2D DFT
    u_max = (W/2) / sqrt((W/2)^2 + L^2);
    N_uv = 512;
    u_1d = linspace(-u_max, u_max, N_uv);
    [U_g, V_g] = meshgrid(u_1d, u_1d);
    denom2 = 1.0 - U_g.^2 - V_g.^2;
    valid = denom2 > 0.01;

    X_g = zeros(size(U_g));
    Y_g = zeros(size(V_g));
    X_g(valid) = L * U_g(valid) ./ sqrt(denom2(valid));
    Y_g(valid) = L * V_g(valid) ./ sqrt(denom2(valid));

    jac = zeros(size(U_g));
    jac(valid) = 1.0 ./ (denom2(valid).^2);

    F_uv = interp2(x_ccd, x_ccd, integrand_base, X_g, Y_g, 'linear', 0) .* jac;

    % 2D zoom DFT (rows = y, cols = x)
    xy_rec = linspace(-fov/2, fov/2, N_rec);
    Ey_left  = exp(1i * k * (xy_rec(:) * u_1d));   % N_rec x N_uv
    Ex_right = exp(1i * k * (u_1d(:) * xy_rec));   % N_uv x N_rec
    K_2d = Ey_left * F_uv * Ex_right;
    I_2d = abs(K_2d).^2;
    I_2d = I_2d / max(I_2d(:));

    % Shift x_line to [0, 4] um to match paper's axis convention
    length_um = (x_line + fov/2) * 1e6;
end