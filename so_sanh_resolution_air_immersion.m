<<<<<<< Updated upstream
clc; clear; close all;
tic

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

% Cấu hình 2 bước sóng: lambda1 = 639 nm, lambda2 = lambda1 / 1.515
lambda1 = 639e-9;               % Wavelength 1 (m)
n_imm   = 1.515;                % Immersion refractive index factor
lambda2 = lambda1 / n_imm;      % Wavelength 2 (~421.8 nm)

lambdas = [lambda1, lambda2];
case_labels = {
    sprintf('$\\lambda_1 = %.1f$ nm', lambda1*1e9), ...
    sprintf('$\\lambda_2 = \\lambda_1/1.515 = %.1f$ nm', lambda2*1e9)
};

% Danh sách đa chiều cao (Multi-height)
z_planes = [2000, 3500, 5500, 8500, 13000, 19000] * 1e-6; % (m)
num_planes = length(z_planes);

% Grid & Pixel parameters
N = 1024;               % Grid size (N x N)
Nx = N; Ny = N;
dx = 2e-6;              % Pixel size (2 um -> FOV = 2048 um)
dy = dx;
area = dx * Nx;         % Field of View (FOV)

%% 2. TẠO VẬT MẪU (CÁC NHÓM VẠCH KHẮC THAY ĐỔI KÍCH THƯỚC & KHOẢNG CÁCH)
um = 1e-6;
x = ((1:N) - N/2 - 1) * dx;
[X, Y] = meshgrid(x);

x_um = x * 1e6;
y_um = x * 1e6;

% --- Thông số vật lý của kính Cover Glass & Laser Ablation ---
n_glass    = 1.515;     % Chiết suất kính cover glass
n_med      = 1.000;     % Chiết suất môi trường (1.000 = Air)
etch_depth = 300e-9;    % Độ sâu rãnh khắc: 300 nm

% === THAM SỐ TÙY CHỈNH KÍCH THƯỚC & KHOẢNG CÁCH VẠCH ===
line_widths_um = [16, 10, 4, 2];         % Độ rộng mỗi vạch của từng nhóm (um)
line_gaps_um   = [16, 10, 4, 2];         % Khoảng cách mép-đến-mép giữa các vạch (um)
bars_per_group = [3,  3,  4,  4];         % Số lượng vạch trong mỗi nhóm
group_centers  = [-520, -180, 140, 440]; % Tâm tọa độ X của từng nhóm (um)
bar_length_um  = 600;                    % Chiều dài mỗi vạch theo phương Y (um)
edge_sharpness = 2.0;                    % Độ dốc mép vạch (um)

% Tạo mặt nạ các nhóm vạch bằng SDF (Super-Gaussian đáy phẳng)
m_edge = zeros(N);
for g = 1:length(line_widths_um)
    w     = line_widths_um(g) * um;
    gap   = line_gaps_um(g) * um;
    pitch = w + gap;
    n_bar = bars_per_group(g);
    xc_g  = group_centers(g) * um;
    
    bar_offsets = ((1:n_bar) - (n_bar + 1)/2) * pitch;
    for b = 1:n_bar
        xc = xc_g + bar_offsets(b);
        d_rect = max(abs(X - xc) - w/2, abs(Y) - (bar_length_um/2)*um);
        m_edge = max(m_edge, exp(-(max(d_rect, 0) / (edge_sharpness*um)).^4));
    end
end

delta_h = m_edge * etch_depth;

% Biên độ truyền qua của vật thể (giữ nguyên cho cả 2 bước sóng)
scattering_loss = 0.3; 
amplitude = max(1.0 - scattering_loss * m_edge, 0.05);

%% 3. CHẠY MÔ PHỎNG & TÁI TẠO MULTI-HEIGHT GS CHO CẢ 2 BƯỚC SÓNG
max_iter = 300;         % Số vòng lặp tối đa
epsilon  = 1e-4;        % Ngưỡng sai số tương đối (0.01%)

% Lưu trữ kết quả của 2 bước sóng
ph_true_all     = zeros(N, N, 2);
holo_z1_all     = zeros(N, N, 2);
holo_zend_all   = zeros(N, N, 2);
amp_rec_all     = zeros(N, N, 2);
phase_rec_all   = zeros(N, N, 2);
err_curves      = cell(1, 2);
iters_done      = zeros(1, 2);

for c = 1:2
    lam = lambdas(c);
    fprintf('\n--- Đang chạy mô phỏng & tái tạo cho %s ---\n', case_labels{c});
    
    % Pha thật tương ứng với bước sóng lam
    ph_true = (2 * pi / lam) * (n_med - n_glass) * delta_h;
    ph_true_all(:,:,c) = ph_true;
    
    % Hàm truyền qua phức
    T = amplitude .* exp(1i * ph_true);
    T_spec = FT2Dc(T);
    
    % Tính toán trước bộ truyền sóng và tạo hologram đa độ cao
    holograms     = zeros(N, N, num_planes);
    amp_measured  = zeros(N, N, num_planes);
    props_forward = zeros(N, N, num_planes);
    props_back    = zeros(N, N, num_planes);
    
    for k = 1:num_planes
        props_forward(:,:,k) = Propagator(N, lam, area,  z_planes(k));
        props_back(:,:,k)    = Propagator(N, lam, area, -z_planes(k));
        
        field_z = IFT2Dc(T_spec .* props_forward(:,:,k));
        holograms(:,:,k)    = abs(field_z).^2;
        amp_measured(:,:,k) = sqrt(holograms(:,:,k));
    end
    
    holo_z1_all(:,:,c)   = holograms(:,:,1);
    holo_zend_all(:,:,c) = holograms(:,:,end);
    
    % Khởi tạo trường sóng tại z = 0 bằng truyền ngược trung bình
    u_obj = zeros(N, N);
    for k = 1:num_planes
        u_obj = u_obj + IFT2Dc(FT2Dc(amp_measured(:,:,k)) .* props_back(:,:,k)) / num_planes;
    end
    
    err_I_total = zeros(max_iter, 1);
    actual_iter = max_iter;
    
    for iter = 1:max_iter
        for k = 1:num_planes
            u_zk_sim = IFT2Dc(FT2Dc(u_obj) .* props_forward(:,:,k));
            u_zk     = amp_measured(:,:,k) .* exp(1i * angle(u_zk_sim));
            u_obj    = IFT2Dc(FT2Dc(u_zk) .* props_back(:,:,k));
            
            amp_est  = min(abs(u_obj), 1.0);
            u_obj    = amp_est .* exp(1i * angle(u_obj));
        end
        
        u_obj_spec = FT2Dc(u_obj);
        err_sum = 0;
        for k = 1:num_planes
            I_rec_k = abs(IFT2Dc(u_obj_spec .* props_forward(:,:,k))).^2;
            err_sum = err_sum + norm(I_rec_k - holograms(:,:,k), 'fro') / norm(holograms(:,:,k), 'fro');
        end
        err_I_total(iter) = err_sum / num_planes;
        
        if err_I_total(iter) < epsilon
            actual_iter = iter;
            fprintf('Hội tụ tại vòng lặp %d (Mean E_I = %.4e < %.1e)\n', iter, err_I_total(iter), epsilon);
            break;
        end
    end
    
    err_curves{c} = err_I_total(1:actual_iter);
    iters_done(c) = actual_iter;
    fprintf('Final Mean Relative Intensity Error: %.4e (sau %d iterations)\n', err_I_total(actual_iter), actual_iter);
    
    % Lưu biên độ & pha tái tạo (đã hiệu chỉnh pha nền về 0)
    amp_rec_all(:,:,c) = abs(u_obj);
    phase_rec = angle(u_obj);
    bg_phase  = median(phase_rec(:));
    phase_rec_all(:,:,c) = angle(exp(1i * (phase_rec - bg_phase)));
end

toc

%% 4. VISUALIZATION: SO SÁNH ẢNH TÁI TẠO CỦA 2 BƯỚC SÓNG
% --- Hình 1: So sánh toàn cảnh Biên độ & Pha tái tạo ---
figure('Name', 'Comparison of Reconstructed Amplitude & Phase', 'Color', 'w', 'Position', [60, 60, 1200, 820]);

% Hàng 1: Biên độ tái tạo
subplot(2,2,1);
imagesc(x_um, y_um, amp_rec_all(:,:,1)); axis image; colormap gray; colorbar; clim([0.5 1.05]);
title(sprintf('Reconstructed Amplitude (%s)', case_labels{1}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

subplot(2,2,2);
imagesc(x_um, y_um, amp_rec_all(:,:,2)); axis image; colormap gray; colorbar; clim([0.5 1.05]);
title(sprintf('Reconstructed Amplitude (%s)', case_labels{2}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

% Hàng 2: Pha tái tạo
subplot(2,2,3);
imagesc(x_um, y_um, phase_rec_all(:,:,1)); axis image; colormap gray; colorbar;
title(sprintf('Reconstructed Phase (%s)', case_labels{1}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

subplot(2,2,4);
imagesc(x_um, y_um, phase_rec_all(:,:,2)); axis image; colormap gray; colorbar;
title(sprintf('Reconstructed Phase (%s)', case_labels{2}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

sgtitle('Multi-Height Phase Retrieval Comparison: $\lambda_1$ vs. $\lambda_2$', 'FontSize', 14, 'FontWeight', 'bold');

% --- Hình 2: Phóng to vùng chi tiết mịn (Nhóm vạch 4 um & 2 um) ---
roi_x = (x_um >= 80) & (x_um <= 500);
roi_y = (y_um >= -350) & (y_um <= 350);

figure('Name', 'Zoomed-in Fine Bars Comparison (4 um & 2 um)', 'Color', 'w', 'Position', [120, 100, 1150, 520]);

subplot(1,3,1);
imagesc(x_um(roi_x), y_um(roi_y), amplitude(roi_y, roi_x)); axis image; colormap gray; colorbar; clim([0.5 1.05]);
title('Ground Truth (4 $\mu$m \& 2 $\mu$m bars)');
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

subplot(1,3,2);
imagesc(x_um(roi_x), y_um(roi_y), phase_rec_all(roi_y, roi_x, 1)); axis image; colormap gray; colorbar;
title(sprintf('Phase Rec (%s)', case_labels{1}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

subplot(1,3,3);
imagesc(x_um(roi_x), y_um(roi_y), phase_rec_all(roi_y, roi_x, 2)); axis image; colormap gray; colorbar;
title(sprintf('Phase Rec (%s)', case_labels{2}));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

sgtitle('High-Frequency Resolution Comparison (Zoomed ROI)', 'FontSize', 13, 'FontWeight', 'bold');

% --- Hình 3: So sánh tốc độ hội tụ ---
figure('Name', 'Convergence Comparison', 'Color', 'w', 'Position', [180, 150, 620, 420]);
semilogy(1:iters_done(1), err_curves{1}, 'Color', '#0072BD', 'LineWidth', 1.8); hold on;
semilogy(1:iters_done(2), err_curves{2}, 'Color', '#D95319', 'LineWidth', 1.8);
yline(epsilon, '--k', 'LineWidth', 1.2);
grid on;
xlabel('Iteration');
ylabel('Mean Relative Intensity Error');
legend(sprintf('%s (Stop: %d)', case_labels{1}, iters_done(1)), ...
       sprintf('%s (Stop: %d)', case_labels{2}, iters_done(2)), ...
       sprintf('Threshold $\\epsilon = %.1e$', epsilon), 'Location', 'northeast');
title('Convergence Curve Comparison');

%% 5. CROSS-SECTION EVALUATION (SO SÁNH MẶT CẮT BIÊN ĐỘ & PHA)
fig = figure('Color','w', 'Name','Select Cross-section on Reconstructed Phase');
ax = axes(fig);
imagesc(ax, x_um, y_um, phase_rec_all(:,:,2)); axis(ax,'image'); colormap(ax,gray); colorbar(ax);
xlabel(ax,'$x$ ($\mu$m)'); ylabel(ax,'$y$ ($\mu$m)');
title(ax,'Drag endpoints to adjust cross-section, then double-click line');

h = drawline(ax, 'Position', [-680, 0; 620, 0], 'Color', 'r', 'LineWidth', 1.5);
wait(h);

pos = h.Position;
x_click = pos(:,1)';
y_click = pos(:,2)';

num_points = 1200;
x_line = linspace(x_click(1), x_click(2), num_points);
y_line = linspace(y_click(1), y_click(2), num_points);
distance = hypot(x_line - x_line(1), y_line - y_line(1));

[X_grid, Y_grid] = meshgrid(x_um, y_um);

% Trích xuất mặt cắt biên độ
prof_amp_true = interp2(X_grid, Y_grid, amplitude,          x_line, y_line, 'linear');
prof_amp_rec1 = interp2(X_grid, Y_grid, amp_rec_all(:,:,1), x_line, y_line, 'linear');
prof_amp_rec2 = interp2(X_grid, Y_grid, amp_rec_all(:,:,2), x_line, y_line, 'linear');

% Trích xuất mặt cắt pha
prof_ph_true1 = interp2(X_grid, Y_grid, ph_true_all(:,:,1),   x_line, y_line, 'linear');
prof_ph_rec1  = interp2(X_grid, Y_grid, phase_rec_all(:,:,1), x_line, y_line, 'linear');

prof_ph_true2 = interp2(X_grid, Y_grid, ph_true_all(:,:,2),   x_line, y_line, 'linear');
prof_ph_rec2  = interp2(X_grid, Y_grid, phase_rec_all(:,:,2), x_line, y_line, 'linear');

% Vẽ biểu đồ so sánh mặt cắt
figure('Color', 'w', 'Name', 'Cross-Section Profiles Comparison', 'Position', [200, 120, 1050, 720]);

% 1. Mặt cắt biên độ (So sánh trực tiếp 2 bước sóng trên cùng 1 đồ thị)
subplot(3,1,1);
plot(distance, prof_amp_true, 'k--', 'LineWidth', 1.5); hold on;
plot(distance, prof_amp_rec1, 'Color', '#0072BD', 'LineWidth', 1.4);
plot(distance, prof_amp_rec2, 'Color', '#D95319', 'LineWidth', 1.4);
grid on;
ylabel('Amplitude');
title('Cross-section 1: Reconstructed Amplitude Comparison');
legend('Ground Truth', case_labels{1}, case_labels{2}, 'Location', 'best');

% 2. Mặt cắt pha của bước sóng 1 (639 nm)
subplot(3,1,2);
plot(distance, prof_ph_true1, 'k--', 'LineWidth', 1.5); hold on;
plot(distance, prof_ph_rec1,  'Color', '#0072BD', 'LineWidth', 1.5);
grid on;
ylabel('Phase (rad)');
title(sprintf('Cross-section 2: Phase Profile (%s)', case_labels{1}));
legend('Ground Truth Phase', 'Reconstructed Phase', 'Location', 'best');

% 3. Mặt cắt pha của bước sóng 2 (421.8 nm)
subplot(3,1,3);
plot(distance, prof_ph_true2, 'k--', 'LineWidth', 1.5); hold on;
plot(distance, prof_ph_rec2,  'Color', '#D95319', 'LineWidth', 1.5);
grid on;
xlabel('Distance along cross-section ($\mu$m)');
ylabel('Phase (rad)');
title(sprintf('Cross-section 3: Phase Profile (%s)', case_labels{2}));
legend('Ground Truth Phase', 'Reconstructed Phase', 'Location', 'best');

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
=======
%% immersion_sim.m
% So sanh lensless in-line holography: khong immersion (n = 1) vs immersion (n > 1)
% Hien thi day du Profile & Mat cat ngang x-z cho ca PHA (Phase) va BIEN DO (Amplitude)

clear; close all; clc;

%% 1. THAM SO ------------------------------------------------------------
lam0    = 639e-9;                % buoc song chan khong [m]
p       = 2e-6;                  % pixel hieu dung [m]
N       = 1024;                  % cam bien N x N
n_list  = [1 1.515];             % [khong immersion, immersion]

z1_list = [5 8.5 13 19]*1e-3;    % mat phang gan vat nhat (z1), quet theo bien nay
K       = 5;                     % so anh lien tiep
dz      = 0.5e-3;                % khoang cach giua cac anh [m]
nIter   = 30;                    % so vong GS

phi0    = 1.5;                   % do sau pha cua cot [rad]
absn    = 0.02;                  % hap thu (cuong do) trong vung cot
w_px    = [1 2 3 4];             % be rong cot = khe [pixel]  (1 px = 2 um)
Lc      = 50;                    % chieu dai cot [pixel]

%% 2. VONG LAP: be rong cot x z1 x n ---------------------------------------
CT      = nan(numel(w_px), numel(z1_list), numel(n_list));
prof_pt = cell(numel(w_px), 1);                              % ground truth PHA
prof_at = cell(numel(w_px), 1);                              % ground truth BIEN DO
prof_pr = cell(numel(w_px), numel(z1_list), numel(n_list));  % tai tao PHA
prof_ar = cell(numel(w_px), numel(z1_list), numel(n_list));  % tai tao BIEN DO
U_show  = cell(numel(w_px), numel(z1_list), numel(n_list));  % truong phuc tai mat phang vat

for iw = 1:numel(w_px)
    w = w_px(iw);

    % --- Vat: 3 cot dung (cot, khe, cot, khe, cot), pha phi0, hap thu nho ---
    c1 = N/2+1 - 3*w;   r1 = N/2+1 - floor(Lc/2);
    cols = c1 + [0:w-1, 2*w+(0:w-1), 4*w+(0:w-1)];
    mask = zeros(N);
    mask(r1:r1+Lc-1, cols) = 1;
    U0 = sqrt(1-absn*mask) .* exp(1i*phi0*mask);

    R = (r1+8):(r1+Lc-9);                    % ROI do: 3 chu ky cot-khe
    C = c1:(c1+6*w-1);
    
    % Ground truth Pha (da tru trung binh)
    pt = mean(angle(U0(R,C)),1);   pt = pt - mean(pt);
    Ft = abs(fft(pt));
    prof_pt{iw} = pt;
    
    % Ground truth Bien do (giu nguyen gia tri thuc, nen = 1, cot = sqrt(1-absn))
    at = mean(abs(U0(R,C)),1);
    prof_at{iw} = at;

    for iz = 1:numel(z1_list)
        z = z1_list(iz) + (0:K-1)*dz;

        for in = 1:numel(n_list)
            lam = lam0/n_list(in);

            % --- Thuan: vat -> bien do hologram tai z(k) ---
            amp = zeros(N,N,K);
            for k = 1:K
                amp(:,:,k) = abs(bl_asm(U0, z(k), p, lam));
            end

            % --- Multi-height GS, tham chieu z1 ---
            U = amp(:,:,1);
            for it = 1:nIter
                for k = 2:K
                    U = bl_asm(U,  dz, p, lam);
                    U = amp(:,:,k) .* exp(1i*angle(U));
                end
                for k = K-1:-1:1
                    U = bl_asm(U, -dz, p, lam);
                    U = amp(:,:,k) .* exp(1i*angle(U));
                end
            end

            % --- Back-propagate z1 -> mat phang vat ---
            Urec = bl_asm(U, -z(1), p, lam);
            Urec = Urec * exp(-1i*angle(sum(Urec(:).*conj(U0(:)))));
            
            phr  = angle(Urec);
            ampr = abs(Urec);

            % --- Do CT & Luu profile Pha + Bien do ---
            pr = mean(phr(R,C),1);   pr = pr - mean(pr);
            Fr = abs(fft(pr));
            CT(iw,iz,in)      = Fr(4)/Ft(4);
            
            prof_pr{iw,iz,in} = pr;
            prof_ar{iw,iz,in} = mean(ampr(R,C),1);
            U_show{iw,iz,in}  = Urec;
        end
        fprintf('xong: w = %d px, z1 = %.1f mm\n', w, z1_list(iz)*1e3);
    end
end

%% 3. KET QUA ------------------------------------------------------------
fprintf('\nCT = bien do thanh phan co ban (tai / ground truth); ~0.5 la gan gioi han phan giai\n');
for iz = 1:numel(z1_list)
    fprintf('\nz1 = %.1f mm (K = %d, dz = %.2f mm)\n  w[um]   CT(n=%.3f)   CT(n=%.3f)\n', ...
        z1_list(iz)*1e3, K, dz*1e3, n_list(1), n_list(2));
    fprintf('  %4g     %6.2f       %6.2f\n', [w_px*p*1e6; CT(:,iz,1)'; CT(:,iz,2)']);
end

% Bieu do 1: CT theo be rong cot
figure('Name','CT theo be rong cot');
for iz = 1:numel(z1_list)
    subplot(1,numel(z1_list),iz);
    plot(w_px*p*1e6, CT(:,iz,1), 'o-', w_px*p*1e6, CT(:,iz,2), 's-', 'LineWidth',1.5); hold on;
    plot([min(w_px) max(w_px)]*p*1e6, [0.5 0.5], 'k--');
    set(gca,'XDir','reverse'); ylim([0 1.3]); grid on;
    xlabel('be rong cot = khe [\mum]'); ylabel('CT');
    title(sprintf('z1 = %.1f mm', z1_list(iz)*1e3));
    legend(sprintf('n = %.3f',n_list(1)), sprintf('n = %.3f',n_list(2)), 'Location','southwest');
end

% Bieu do 2, 3, 4: Profile & Mat cat ngang x-z cho TAT CA w va z1
z_scan = linspace(-1.5e-3, 1.5e-3, 61);   % quet quanh z = 0 [m]
cx_xz  = N/2+1 + (-30:30);                % vung x quanh 3 cot [pixel]
x_um   = (cx_xz - (N/2+1)) * p * 1e6;

for iw = 1:numel(w_px)
    w = w_px(iw);
    w_um = w * p * 1e6;
    x = (0:6*w-1)*p*1e6;
    
    % --- 3a. Profile PHA (hang 1) & BIEN DO (hang 2) ---
    figure('Name', sprintf('Profile Pha & Bien do - w = %d px (%.0f um)', w, w_um));
    for iz = 1:numel(z1_list)
        % Hang 1: Profile Pha
        subplot(2, numel(z1_list), iz);
        plot(x, prof_pt{iw}, 'k-', x, prof_pr{iw,iz,1}, 'o-', x, prof_pr{iw,iz,2}, 's-', 'LineWidth',1.2); 
        grid on; ylim([-1.0 1.0]);
        xlabel('x [\mum]'); ylabel('Pha [rad]');
        title(sprintf('Pha | z1 = %.1f mm', z1_list(iz)*1e3));
        if iz == 1
            legend('ground truth', sprintf('n = %.3f',n_list(1)), sprintf('n = %.3f',n_list(2)), 'Location','south');
        end
        
        % Hang 2: Profile Bien do
        subplot(2, numel(z1_list), numel(z1_list) + iz);
        plot(x, prof_at{iw}, 'k-', x, prof_ar{iw,iz,1}, 'o-', x, prof_ar{iw,iz,2}, 's-', 'LineWidth',1.2); 
        grid on; ylim([0.8 1.2]);
        xlabel('x [\mum]'); ylabel('Bien do [a.u.]');
        title(sprintf('Bien do | z1 = %.1f mm', z1_list(iz)*1e3));
    end

    % --- Tinh truoc du lieu mat cat ngang x-z cho ca Pha va Bien do ---
    xz_pha_all = zeros(numel(z_scan), numel(cx_xz), numel(z1_list), numel(n_list));
    xz_amp_all = zeros(numel(z_scan), numel(cx_xz), numel(z1_list), numel(n_list));
    for in = 1:numel(n_list)
        lam = lam0 / n_list(in);
        for iz = 1:numel(z1_list)
            for k = 1:numel(z_scan)
                Uz = bl_asm(U_show{iw, iz, in}, z_scan(k), p, lam);
                xz_pha_all(k, :, iz, in) = angle(Uz(N/2+1, cx_xz));
                xz_amp_all(k, :, iz, in) = abs(Uz(N/2+1, cx_xz));
            end
        end
    end

    % --- 3b. Mat cat ngang x-z: PHA (Hang 1: n=1, Hang 2: n=1.515) ---
    figure('Name', sprintf('Mat cat x-z [PHA] - w = %d px (%.0f um)', w, w_um));
    for in = 1:numel(n_list)
        for iz = 1:numel(z1_list)
            subplot(numel(n_list), numel(z1_list), (in-1)*numel(z1_list) + iz);
            imagesc(x_um, z_scan*1e3, xz_pha_all(:,:,iz,in), [-0.5 phi0+0.5]);
            xlabel('x [\mum]'); 
            if iz == 1, ylabel(sprintf('n = %.3f\nz [mm]', n_list(in))); else, ylabel('z [mm]'); end
            title(sprintf('Pha | z1 = %.1f mm', z1_list(iz)*1e3));
            colormap gray; colorbar;
        end
    end

    % --- 3c. Mat cat ngang x-z: BIEN DO (Hang 1: n=1, Hang 2: n=1.515) ---
    figure('Name', sprintf('Mat cat x-z [BIEN DO] - w = %d px (%.0f um)', w, w_um));
    for in = 1:numel(n_list)
        for iz = 1:numel(z1_list)
            subplot(numel(n_list), numel(z1_list), (in-1)*numel(z1_list) + iz);
            imagesc(x_um, z_scan*1e3, xz_amp_all(:,:,iz,in), [0.8 1.2]);
            xlabel('x [\mum]'); 
            if iz == 1, ylabel(sprintf('n = %.3f\nz [mm]', n_list(in))); else, ylabel('z [mm]'); end
            title(sprintf('Bien do | z1 = %.1f mm', z1_list(iz)*1e3));
            colormap gray; colorbar;
        end
    end
end

%% 4. HAM BAND-LIMITED ASM -----------------------------------------------
function U_out = bl_asm(U_in, z, dx, lambda)
% Band-limited angular spectrum method (Matsushima & Shimobaba 2009)
    [Ny, Nx] = size(U_in);
    dfx = 1 / (Nx * dx);
    dfy = 1 / (Ny * dx);
    [FX, FY] = meshgrid((-Nx/2 : Nx/2 - 1) * dfx, (-Ny/2 : Ny/2 - 1) * dfy);
    W_bl = (abs(FX) <= 1 / (sqrt((2 * dfx * z)^2 + 1) * lambda)) & ...
           (abs(FY) <= 1 / (sqrt((2 * dfy * z)^2 + 1) * lambda));
    f_sq = FX.^2 + FY.^2;
    kz = 2 * pi * sqrt(max(0, 1 / lambda^2 - f_sq));
    H = exp(1i * kz * z) .* (f_sq <= 1 / lambda^2) .* W_bl;
    U_out = ifftshift(ifft2(fft2(fftshift(U_in)) .* fftshift(H)));
>>>>>>> Stashed changes
end