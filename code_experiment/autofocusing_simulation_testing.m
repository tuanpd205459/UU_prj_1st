%% Autofocusing Algorithm Testing - Laser-scribed Rectangular Contours
clc; clear; close all;
tic;

%% 0. PATH
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261128');
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261202');
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261128');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261202');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\DarkFocus-main\DarkFocus-main');

%% 1. THAM SỐ
lambda0 = 639e-9;  n_med = 1.0;  lambda = lambda0 / n_med;
dx = 2e-6;                     % pixel hiệu dụng (m)
N  = 512;                      % ROI (1024 x 1024 um)
Ns = 2048;                     % lưới mô phỏng (tránh wrap-around)
dz = 2e-3;                     % khoảng cách z2 - z1
z_true   = [3.5 5 6.5 8 9.5] * 1e-3;
show_idx = 2;

scan_off  = 0.3e-3;            % lệch tâm quét so với z1 thật
scan_hw   = 1.5e-3;            % nửa bề rộng dải quét
scan_step = 10e-6;             % bước quét chung

phase_peak  = 2.0;             % độ lệch pha tại rãnh khắc (rad), < pi để tránh wrap
absorb_edge = 0.45;            % độ suy giảm biên độ tại rãnh khắc (0 = thuần pha)
noise_rel   = 0.01;            % nhiễu Gauss tương đối
Iterations  = 400;             % số vòng lặp Phase Retrieval

method_name = 'SoG-ToG on u1 (after PR)';

%% 2. VẬT MẪU GIA CÔNG ĐƯỜNG BIÊN: Chỉ khắc viền 4 hình chữ nhật
um = 1e-6;
x = ((1:Ns) - Ns/2 - 1) * dx;
[X, Y] = meshgrid(x);

m_edge = zeros(Ns);            % bản đồ đường rãnh khắc laser (chỉ nằm trên đường biên)

rect_centers_x = [-360, -120, 120, 360] * um;
half_w = 65 * um;              % nửa chiều rộng hình chữ nhật
half_h = 380 * um;             % nửa chiều cao hình chữ nhật
wall_w = 6 * um;               % bề rộng vệt khắc laser

for k = 1:numel(rect_centers_x)
    xc = rect_centers_x(k);
    d_rect = max(abs(X - xc) - half_w, abs(Y) - half_h);
    groove = exp(-(d_rect / (wall_w/2)).^2);
    m_edge = max(m_edge, groove);
end

amp_obj   = max(1 - absorb_edge * m_edge, 0.05);
phase_obj = phase_peak * m_edge;
t = amp_obj .* exp(1i * phase_obj);

Fobj  = fft2(t);
c0    = (Ns - N)/2 + 1;
t_roi = t(c0:c0+N-1, c0:c0+N-1);
clear X Y d_rect groove m_edge amp_obj phase_obj

%% 3. HÀM TRUYỀN SÓNG
% (i) Mô phỏng hologram: Angular Spectrum band-limited (Matsushima) trên lưới Ns
fv = [0:Ns/2-1, -Ns/2:-1] / (Ns*dx);
[FX, FY] = meshgrid(fv);
arg_s = 1/lambda^2 - FX.^2 - FY.^2;
df    = 1 / (Ns*dx);
Hsim  = @(z) exp(2i*pi*z*sqrt(max(arg_s,0))) .* (arg_s > 0) ...
             .* (max(abs(FX), abs(FY)) <= 1/(lambda*sqrt((2*df*z)^2 + 1)));
clear FX FY arg_s

% (ii) Xử lý (Phase Retrieval, tái tạo): Angular Spectrum thường trên lưới NxN
fn = [0:N/2-1, -N/2:-1] / (N*dx);
[FXn, FYn] = meshgrid(fn);
arg_n = 1 - (lambda*FXn).^2 - (lambda*FYn).^2;
Hp = @(z) exp(2i*pi*z/lambda*sqrt(max(arg_n,0))) .* (arg_n > 0);

x_um = ((1:N) - N/2 - 1) * dx * 1e6;
mm   = @(v) (v - min(v)) ./ (max(v) - min(v) + eps);

%% 4. CHẠY TỪNG z1
nZ   = numel(z_true);
ERR  = nan(nZ, 1);             % sai số z_est - z_true (um)
EDGE = false(nZ, 1);           % đỉnh sát biên dải quét -> coi như thất bại

for iz = 1:nZ
    z1 = z_true(iz);

    % --- Hologram mô phỏng tại z1 và z2 = z1 + dz (nhiễu + lượng tử hoá 8 bit)
    holo = cell(1,2);
    for k = 1:2
        U = ifft2(Fobj .* Hsim(z1 + (k-1)*dz));
        I = abs(U(c0:c0+N-1, c0:c0+N-1)).^2;
        I = I / mean(I(:)) * 128;
        rng(k);  I = I + noise_rel*128*randn(N);
        I = round(min(max(I, 0), 255));
        holo{k} = I / mean(I(:));
    end
    amp1 = sqrt(holo{1});  amp2 = sqrt(holo{2});

    % --- Phase retrieval 2 mặt phẳng (Gerchberg-Saxton) + theo dõi hội tụ I1 vs I1'
    Hf = Hp(dz);  Hb = conj(Hf);
    u1 = amp1;

    if iz == show_idx
        err_I1 = zeros(1, Iterations);   % RMSE cường độ giữa I1 và I1' tại mặt 1
        err_I2 = zeros(1, Iterations);   % RMSE cường độ giữa I2 và I2' tại mặt 2
    end

    for it = 1:Iterations
        % 1. Truyền xuôi từ mặt 1 -> mặt 2
        u2_prop = ifft2(fft2(u1) .* Hf);
        if iz == show_idx
            I2_est = abs(u2_prop).^2;
            err_I2(it) = sqrt(mean((I2_est(:) - holo{2}(:)).^2));
        end
        u2 = amp2 .* exp(1i*angle(u2_prop));

        % 2. Truyền ngược từ mặt 2 -> mặt 1 (tính I1' trước khi áp lại biên độ amp1)
        u1_back = ifft2(fft2(u2) .* Hb);
        if iz == show_idx
            I1_est = abs(u1_back).^2;
            err_I1(it) = sqrt(mean((I1_est(:) - holo{1}(:)).^2));
        end
        u1 = amp1 .* exp(1i*angle(u1_back));
    end

    % --- Autofocus: chỉ dùng SoG-ToG trên trường sóng u1 sau GS
    zc = z1 + scan_off;
    zs = zc - scan_hw : scan_step : zc + scan_hw;
    [zB, sB] = sog_autofocus(u1, zs, lambda0, dx, n_med, 'tamura');

    ERR(iz)  = (zB - z1) * 1e6;
    EDGE(iz) = (zB - zs(1) < 2*scan_step) | (zs(end) - zB < 2*scan_step);
    fprintf('z1 = %.1f mm | err (um): %+7.1f | %.0f s\n', z1*1e3, ERR(iz), toc);

    % --- Vẽ chi tiết cho lần chạy show_idx
    if iz == show_idx
        u_holo = ifft2(fft2(amp1) .* Hp(-z1));
        u_PR   = ifft2(fft2(u1)   .* Hp(-z1));

        % Ảnh 2D (không có Phase, after PR)
        imgs = {angle(t_roi), abs(t_roi), holo{1}, angle(u_holo), abs(u_PR)};
        ttl  = {'True phase (rad)', 'True amplitude', 'Hologram 1', ...
                'Phase, hologram only', 'Amplitude, after PR'};
        figure('Color', 'w', 'Position', [80 80 1150 680]);
        for k = 1:5
            subplot(2,3,k); imagesc(x_um, x_um, imgs{k}); axis image; colormap(gca, gray); colorbar;
            title(ttl{k}); xlabel('x (\mu m)'); ylabel('y (\mu m)');
        end

        % Ảnh 3D: Pha tái tạo sau PR (bù pha nền về 0 rad để tránh nhảy bậc +-pi)
        phi_PR = angle(u_PR);
        phi_bg = angle(mean(exp(1i * phi_PR(:))));
        phi_PR_clean = angle(exp(1i * (phi_PR - phi_bg)));

        [X_um, Y_um] = meshgrid(x_um, x_um);
        figure('Color', 'w', 'Position', [120 100 850 620]);
        surf(X_um, Y_um, phi_PR_clean, 'EdgeColor', 'none');
        shading interp; colormap(turbo); colorbar;
        view(-35, 55); axis tight;
        xlabel('x (\mu m)'); ylabel('y (\mu m)'); zlabel('Phase (rad)');
        title(sprintf('3D Reconstructed Phase after PR (z_1 = %.1f mm)', z1*1e3));

        % Biểu đồ 1: Focus curve (SoG-ToG on u1)
        figure('Color', 'w'); hold on; grid on;
        plot(zs*1e3, mm(sB), 'Color', '#0072BD', 'LineWidth', 1.6);
        xline(z1*1e3, 'k--', 'truth', 'LineWidth', 1.2);
        xlabel('z (mm)'); ylabel('Focus metric (normalized)');
        title(sprintf('Focus Curve (z_1 = %.1f mm)', z1*1e3));
        legend({method_name, 'Ground truth'}, 'Location', 'best');

        % Biểu đồ 2: Sự hội tụ của Gerchberg-Saxton (I1 vs I1' và I2 vs I2')
        figure('Color', 'w', 'Position', [150 150 920 380]);
        subplot(1,2,1);
        semilogy(1:Iterations, err_I1, 'Color', '#0072BD', 'LineWidth', 1.6);
        grid on;
        xlabel('Iteration'); ylabel('Intensity RMSE: I_1 vs I_1''');
        title(sprintf('GS Convergence at Plane 1 (z_1 = %.1f mm)', z1*1e3));

        subplot(1,2,2);
        semilogy(1:Iterations, err_I2, 'Color', '#D95319', 'LineWidth', 1.6);
        grid on;
        xlabel('Iteration'); ylabel('Intensity RMSE: I_2 vs I_2''');
        title(sprintf('GS Convergence at Plane 2 (z_2 = %.1f mm)', (z1+dz)*1e3));
    end
end

%% 5. TỔNG KẾT
fprintf('\n%-28s %10s %8s\n', 'Method', 'mean|err|', 'EDGE');
fprintf('%-28s %10.1f %5d/%d\n', method_name, mean(abs(ERR)), sum(EDGE), nZ);

figure('Color', 'w'); hold on; grid on;
plot(z_true*1e3, ERR, 'o-', 'Color', '#0072BD', 'LineWidth', 1.5);
yline(0, 'k:');
xlabel('z_1 (mm)'); ylabel('z_{est} - z_{true} (\mu m)');
title('Autofocus Error across Distances');
legend({method_name}, 'Location', 'best');
toc;