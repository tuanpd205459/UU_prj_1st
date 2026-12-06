%% autofocusing algorithm testing (ảnh thực): sog_autofocus (ToG) + sweep
% - Case đơn: cặp (idx1, idx2) -> phase retrieval -> sog_autofocus (ToG) trên u1,
%             tìm z theo thuật toán 5 bước của Zhang et al., Opt. Lett. 42, 3824 (2017):
%             quét thô -> vùng 40 um quanh đỉnh -> 4M+1 điểm + kiểm tra unimodal
%             (thu hẹp một nửa nếu chưa unimodal) -> golden-section đến < 0.01 um
% - Sweep   : lặp lại cho mọi cặp (p, p + idx2 - idx1), so zBest với z_stage
clc; clear; close all;
tic

%% 0. PATH
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261128');
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261202');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\DarkFocus-main\DarkFocus-main');
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261202');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261128');

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

lambda0  = 639e-9;       % Wavelength in vacuum/air (m)
n_medium = 1.0;          % Refractive index of medium (1.0 = air, ~1.333 = water, etc.)
lambda   = lambda0 / n_medium;

ima_list = {
    'sample_3.5mm.bmp';   %  1:  3.5 mm
    'sample_4mm.bmp';     %  2:  4.0 mm
    'sample_4.5mm.bmp';   %  3:  4.5 mm
    'sample_5mm.bmp';     %  4:  5.0 mm
    'sample_5.5mm.bmp';   %  5:  5.5 mm
    'sample_6mm.bmp';     %  6:  6.0 mm
    'sample_6.5mm.bmp';   %  7:  6.5 mm
    'sample_7mm.bmp';     %  8:  7.0 mm
    'sample_7.5mm.bmp';   %  9:  7.5 mm
    'sample_8mm.bmp';     % 10:  8.0 mm
    'sample_8.5mm.bmp';   % 11:  8.5 mm
    'sample_9mm.bmp';     % 12:  9.0 mm
    'sample_9.5mm.bmp';   % 13:  9.5 mm
    'sample_10mm.bmp';    % 14: 10.0 mm
    'sample_10.5mm.bmp';  % 15: 10.5 mm
    'sample_11mm.bmp';    % 16: 11.0 mm
    'sample_11.5mm.bmp'   % 17: 11.5 mm
};
z_list  = (3.5 : 0.5 : 11.5) * 1e-3;   % Tương ứng 1..17 (đơn vị: m)
bg_file = 'bg_4.5mm_Image__2026-11-28__18-06-28.bmp';

idx1 = 4;   % 4 -> sample_5mm.bmp (5.0 mm)
idx2 = 8;   % 8 -> sample_7mm.bmp (7.0 mm)

dx = 2e-6;               % Effective pixel size at hologram/sample plane (m)
dy = dx;

Iterations      = 100;       % số vòng phase retrieval
roi_max         = 1024;       % center-crop về tối đa roi_max x roi_max
use_bg_division = false;     % true: chia nền để khử vân sọc ngang (trước là 3 dòng comment)
% --- Tìm z theo bài báo SoG (Zhang et al., 2017) ---
scan_hw         = 1.5e-3;    % [bước 1] nửa bề rộng dải quét thô quanh z_stage (m)
scan_step       = 10e-6;     % [bước 1] bước quét thô (m)             (bài báo: 10 um)
refine_range    = 40e-6;     % [bước 2] bề rộng vùng quanh đỉnh thô (m) (bài báo: 40 um)
M_pts           = 3;         % [bước 3] số điểm 4M+1 cách đều          (bài báo: M = 3)
max_halve       = 8;         % [bước 4] số lần thu hẹp tối đa nếu chưa unimodal
gss_tol         = 0.01e-6;   % [bước 5] dừng golden-section khi vùng < tol (m) (bài báo: 0.01 um)
do_sweep        = true;      % true: chạy tất cả các cặp mặt phẳng (mất vài phút)

% Gói tham số để truyền vào run_pair
cfg.ima_list        = ima_list;
cfg.z_list          = z_list;
cfg.lambda0         = lambda0;
cfg.lambda          = lambda;
cfg.dx              = dx;
cfg.dy              = dy;
cfg.roi_max         = roi_max;
cfg.use_bg_division = use_bg_division;
cfg.scan_hw         = scan_hw;
cfg.scan_step       = scan_step;
cfg.refine_range    = refine_range;
cfg.M_pts           = M_pts;
cfg.max_halve       = max_halve;
cfg.gss_tol         = gss_tol;
cfg.I_bg            = prep_img(imread(bg_file), roi_max);

%% 2. CASE ĐƠN: cặp (idx1, idx2)
R = run_pair(cfg, idx1, idx2, Iterations);

z1    = R.z1;
z2    = R.z2;
zBest = R.zBest;
Ny = R.Ny;  Nx = R.Nx;

fprintf('Plane 1 [%d]: %.1f mm -> %s\n', idx1, z1*1e3, ima_list{idx1});
fprintf('Plane 2 [%d]: %.1f mm -> %s\n', idx2, z2*1e3, ima_list{idx2});
fprintf('Image size: %d x %d pixels\n', Ny, Nx);
fprintf('FOV X: %.3f mm\n', Nx*dx*1e3);
fprintf('FOV Y: %.3f mm\n', Ny*dy*1e3);
fprintf('zBest (ToG): %.3f mm (lệch %+.1f um so với z1 = %.2f mm)%s\n', ...
    zBest*1e3, (zBest - z1)*1e6, z1*1e3, ternary_edge(R.edge));
fprintf('Tìm z: đỉnh quét thô = %.4f mm -> golden-section = %.4f mm | %d lần đánh giá thêm, %d lần thu hẹp, unimodal = %d\n', ...
    R.AF.z_rough*1e3, zBest*1e3, R.AF.n_extra, R.AF.n_halve, R.AF.unimodal);

% Coordinate axes in micrometers for plotting
x_um = ((1:Nx) - floor(Nx/2) - 1) * dx * 1e6;
y_um = ((1:Ny) - floor(Ny/2) - 1) * dy * 1e6;

% Tái tạo lại bằng trường phức u1 (sau phase retrieval) tại đúng zBest
area_x = Nx * dx;
area_y = Ny * dy;
prop_focus = Propagator(Ny, Nx, lambda, area_y, area_x, -zBest);
u_obj_rec  = IFT2Dc(FT2Dc(R.u1) .* prop_focus);

figure('Color', 'w', 'Position', [200, 200, 1000, 450]);
subplot(1,2,1);
imagesc(x_um, y_um, abs(R.u1)); axis image; colormap(gca, gray); colorbar;
title('amplitude u1'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(1,2,2);
imagesc(x_um, y_um, abs(u_obj_rec)); axis image; colormap(gca, gray); colorbar;
title(sprintf('amplitude at zBest = %.3f mm', zBest*1e3));
xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');

% Đồ thị hội tụ của GS: NRMSE giữa I1 (đo) và I1' (sau 1 vòng khứ hồi 1 -> 2 -> 1) theo số lần lặp
figure('Color', 'w');
semilogy(1:Iterations, R.err, 'LineWidth', 1.5);
grid on; xlabel('Iteration'); ylabel('NRMSE($I_1$, $I_1^{\prime}$)');
title('GS convergence');
fprintf('GS: NRMSE(I1, I1'') vòng 1 = %.4f, vòng %d = %.4f\n', R.err(1), Iterations, R.err(end));

figure('Color', 'w', 'Position', [250, 250, 1000, 400]);
subplot(1,2,1);   % quét thô (bước 1) + vị trí z stage và zBest
plot(R.zs * 1e3, R.s, 'LineWidth', 1.5); hold on;
xline(z1*1e3, 'k--', 'z stage');
xline(zBest*1e3, 'r--', 'zBest');
grid on; xlabel('$z$ (mm)'); ylabel('ToG'); title('Coarse scan');
subplot(1,2,2);   % phóng to quanh zBest: các điểm đã đánh giá (quét thô + 4M+1 điểm + golden-section)
sel = abs(R.AF.zc - zBest) <= 30e-6;
plot((R.AF.zc(sel) - zBest) * 1e6, R.AF.fc(sel), 'o-', 'LineWidth', 1.2); hold on;
xline(0, 'r--', 'zBest');
grid on; xlabel('$z - z_{best}$ ($\mu$m)'); ylabel('ToG'); title('Refinement (evaluated points)');

fprintf('Hoàn thành phục hồi!\n');
toc

%% 3. SWEEP: sog_autofocus cho nhiều mặt phẳng
% Mỗi cặp (p, p + step_idx) cho một u1 tại mặt phẳng p; autofocus quanh z_stage(p).
% Không có ground truth tuyệt đối: z_stage có thể lệch hằng số so với khoảng cách thật
% (cover glass, chất lỏng...). Phép kiểm tra hợp lý là offset ổn định và độ dốc ~ 1.
if do_sweep
    step_idx = idx2 - idx1;                        % 4 -> dz = 2.0 mm
    p_list   = 1 : (numel(z_list) - step_idx);     % mặt phẳng 1 của từng cặp
    nP       = numel(p_list);
    z_stage  = z_list(p_list);

    zB_all   = nan(1, nP);
    edge_all = false(1, nP);
    curves   = cell(1, nP);
    zs_all   = cell(1, nP);

    for ip = 1:nP
        Rk = run_pair(cfg, p_list(ip), p_list(ip) + step_idx, Iterations);
        zB_all(ip)   = Rk.zBest;
        edge_all(ip) = Rk.edge;
        curves{ip}   = Rk.s;
        zs_all{ip}   = Rk.zs;
        fprintf('sweep: [%2d/%2d] plane %2d (%.1f mm) xong, zBest = %.3f mm (%.0f s)\n', ...
            ip, nP, p_list(ip), z_stage(ip)*1e3, Rk.zBest*1e3, toc);
    end

    off_um = (zB_all - z_stage) * 1e6;
    ok     = ~edge_all;

    fprintf('\n=== SWEEP: zBest so với z_stage (dz = %.1f mm) ===\n', R.dz*1e3);
    fprintf('%4s %-22s %10s %10s %12s\n', 'idx', 'file', 'z_stage', 'zBest', 'offset (um)');
    for ip = 1:nP
        fprintf('%4d %-22s %10.3f %10.3f %+12.1f%s\n', p_list(ip), ima_list{p_list(ip)}, ...
            z_stage(ip)*1e3, zB_all(ip)*1e3, off_um(ip), ternary_edge(edge_all(ip)));
    end
    fprintf('Offset (zBest - z_stage): mean = %+.1f um, std = %.1f um  (%d/%d điểm hợp lệ)\n', ...
        mean(off_um(ok)), std(off_um(ok)), nnz(ok), nP);
    if nnz(ok) >= 3
        p_fit  = polyfit(z_stage(ok)*1e3, zB_all(ok)*1e3, 1);          % đơn vị mm
        res_um = (zB_all(ok)*1e3 - polyval(p_fit, z_stage(ok)*1e3)) * 1e3;
        fprintf('Fit zBest = a*z_stage + b: a = %.4f, b = %+.1f um, RMS phần dư = %.1f um\n', ...
            p_fit(1), p_fit(2)*1e3, sqrt(mean(res_um.^2)));
    end

    % --- zBest vs z_stage
    figure('Color', 'w'); hold on; grid on;
    plot(z_stage*1e3, zB_all*1e3, 'o-', 'LineWidth', 1.4);
    plot(z_stage([1 end])*1e3, z_stage([1 end])*1e3, 'k--');
    leg = {'ToG', '$y = x$'};
    if any(edge_all)
        plot(z_stage(edge_all)*1e3, zB_all(edge_all)*1e3, 'rx', 'MarkerSize', 10, 'LineWidth', 1.5);
        leg{end+1} = 'edge';
    end
    xlabel('$z_{stage}$ (mm)'); ylabel('$z_{best}$ (mm)');
    legend(leg, 'Location', 'best');

    % --- offset vs z_stage
    figure('Color', 'w'); hold on; grid on;
    plot(z_stage*1e3, off_um, 's-', 'LineWidth', 1.4);
    if any(ok), yline(mean(off_um(ok)), 'k:'); end
    xlabel('$z_{stage}$ (mm)'); ylabel('$z_{best} - z_{stage}$ ($\mu$m)');

    % --- tất cả đường cong ToG, căn theo z_stage (đỉnh lệch khỏi 0 = offset)
    mm_norm = @(v) (v - min(v)) ./ (max(v) - min(v) + eps);
    figure('Color', 'w'); hold on; grid on;
    for ip = 1:nP
        plot((zs_all{ip} - z_stage(ip))*1e3, mm_norm(curves{ip}(:).'), 'LineWidth', 1);
    end
    xline(0, 'k--');
    xlabel('$z - z_{stage}$ (mm)'); ylabel('ToG (normalized)');
    title('ToG curves, all planes');

    toc
end

%% 4. CROSS-SECTION EVALUATION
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
function R = run_pair(cfg, idx1, idx2, Iterations)
    % Đọc 2 hologram (idx1, idx2) -> tiền xử lý -> phase retrieval -> sog_autofocus trên u1
    lambda = cfg.lambda;  dx = cfg.dx;  dy = cfg.dy;
    z1 = cfg.z_list(idx1);
    z2 = cfg.z_list(idx2);
    dz = z2 - z1;

    % --- READ & PREPROCESS ---
    I_obj1 = prep_img(imread(cfg.ima_list{idx1}), cfg.roi_max);
    I_obj2 = prep_img(imread(cfg.ima_list{idx2}), cfg.roi_max);

    assert(isequal(size(I_obj1), size(I_obj2)), ...
        'Two holograms must have the same dimensions.');
    assert(isequal(size(I_obj1), size(cfg.I_bg)), ...
        'Background and holograms must have the same dimensions.');

    if cfg.use_bg_division
        epsilon = 1e-6;
        I_obj1 = I_obj1 ./ (cfg.I_bg + epsilon);
        I_obj2 = I_obj2 ./ (cfg.I_bg + epsilon);
    end

    [Ny, Nx] = size(I_obj1);
    area_x = Nx * dx;
    area_y = Ny * dy;

    % Ensure non-negative & normalize mean intensity between the two planes
    hologram1 = max(I_obj1, 0);
    hologram2 = max(I_obj2, 0);
    hologram1 = hologram1 / mean(hologram1(:));
    hologram2 = hologram2 / mean(hologram2(:));

    amp1_measured = sqrt(hologram1);
    amp2_measured = sqrt(hologram2);

    % --- PHASE RETRIEVAL (Plane-to-Plane) ---
    prop_dz       = Propagator(Ny, Nx, lambda, area_y, area_x, dz);
    prop_minus_dz = Propagator(Ny, Nx, lambda, area_y, area_x, -dz);

    u1 = amp1_measured .* exp(1i * zeros(Ny, Nx));
    err = zeros(1, Iterations);    % sai lệch giữa I1 (đo) và I1' (sau 1 vòng khứ hồi) theo số lần lặp
    for iter = 1:Iterations
        % Lan truyền z1 -> z2
        u2_sim = IFT2Dc(FT2Dc(u1) .* prop_dz);
        u2 = amp2_measured .* exp(1i * angle(u2_sim));

        % Lan truyền ngược z2 -> z1
        u1_sim = IFT2Dc(FT2Dc(u2) .* prop_minus_dz);

        % I1' = |u1_sim|^2 (ảnh tại mặt 1 sau 1 vòng 1 -> 2 -> 1, trước khi ép lại biên độ đo)
        I1_prime = abs(u1_sim).^2;
        err(iter) = norm(I1_prime - hologram1, 'fro') / norm(hologram1, 'fro');   % NRMSE(I1, I1')

        u1 = amp1_measured .* exp(1i * angle(u1_sim));
    end

    % --- sog_autofocus (ToG) quanh z1, tìm z theo thuật toán 5 bước của bài báo SoG ---
    AF = autofocus_golden(u1, z1, cfg);

    R.z1 = z1;  R.z2 = z2;  R.dz = dz;
    R.Ny = Ny;  R.Nx = Nx;
    R.u1 = u1;  R.hologram1 = hologram1;
    R.err = err;
    R.zs = AF.zs;  R.s = AF.s;          % đường cong quét thô (bước 1)
    R.zBest = AF.zBest;
    R.edge = AF.edge;
    R.AF = AF;                          % toàn bộ thông tin tìm kiếm (điểm đã đánh giá, số lần thu hẹp ...)
end

function AF = autofocus_golden(u, z_center, cfg)
    % Thuật toán 5 bước (Zhang et al., Opt. Lett. 42, 3824, 2017), tiêu chí = ToG (sog_autofocus 'tamura'):
    %  (1) quét thô quanh z_center, bước scan_step
    %  (2) vùng tìm kiếm refine_range quanh đỉnh thô
    %  (3) đánh giá 4M+1 điểm cách đều trên vùng đó, lấy cực đại
    %  (4) kiểm tra unimodal; nếu chưa -> thu hẹp một nửa quanh điểm cực đại, lặp lại bước 3
    %  (5) golden-section trong vùng đã unimodal cho đến khi vùng < gss_tol
    M = cfg.M_pts;
    F = @(z) sog_eval(u, z, cfg.lambda0, cfg.dx);   % tiêu chí tại MỘT giá trị z

    % --- (1) quét thô: gọi sog_autofocus một lần với cả vector zs ---
    zs = (z_center - cfg.scan_hw : cfg.scan_step : z_center + cfg.scan_hw);
    [~, s] = sog_autofocus(u, zs, cfg.lambda0, cfg.dx, 1, 'tamura');
    s = s(:).';
    [~, imax] = max(s);

    % Kiểm tra: giá trị tính cho 1 điểm riêng lẻ phải bằng giá trị trong lần quét vector.
    % Nếu sog_autofocus chuẩn hoá s theo dải quét thì golden-section (so sánh giữa các lần gọi) sẽ sai.
    f_chk = F(zs(imax));
    if abs(f_chk - s(imax)) > 1e-6 * abs(s(imax))
        error(['sog_autofocus trả về giá trị khác nhau khi gọi 1 điểm (%.6g) và khi quét vector (%.6g): ' ...
               'hàm đang chuẩn hoá s theo dải quét. Cần dùng giá trị chưa chuẩn hoá cho golden-section.'], ...
               f_chk, s(imax));
    end

    cache.z = zs;  cache.f = s;          % bộ nhớ các điểm đã đánh giá (dùng lại, không tính lại)
    n_rough = numel(zs);

    % --- (2)-(4) vùng refine_range quanh đỉnh thô; 4M+1 điểm; thu hẹp một nửa nếu chưa unimodal ---
    zc = zs(imax);
    half = cfg.refine_range / 2;
    n_halve = 0;
    while true
        zg = zc + (-2*M : 2*M) * (half / (2*M));               % 4M+1 điểm cách đều
        [fg, cache] = eval_cached(F, cache, zg);
        uni = is_unimodal(fg);
        if uni || n_halve >= cfg.max_halve, break; end
        [~, im] = max(fg);
        zc = zg(im);  half = half / 2;  n_halve = n_halve + 1;  % thu hẹp một nửa quanh điểm cực đại
    end
    a = zg(1);  b = zg(end);
    [~, im] = max(fg);
    at_boundary = (im == 1) || (im == numel(fg));              % cực đại nằm ở biên vùng tìm kiếm

    % --- (5) golden-section (cực đại) trong [a, b] ---
    gr = (sqrt(5) - 1) / 2;                                     % 0.618...
    x1 = b - gr * (b - a);  x2 = a + gr * (b - a);
    [f1, cache] = eval_cached(F, cache, x1);
    [f2, cache] = eval_cached(F, cache, x2);
    while (b - a) > cfg.gss_tol
        if f1 > f2          % cực đại nằm trong [a, x2]
            b = x2;  x2 = x1;  f2 = f1;
            x1 = b - gr * (b - a);
            [f1, cache] = eval_cached(F, cache, x1);
        else                % cực đại nằm trong [x1, b]
            a = x1;  x1 = x2;  f1 = f2;
            x2 = a + gr * (b - a);
            [f2, cache] = eval_cached(F, cache, x2);
        end
    end
    zBest = (a + b) / 2;

    % Đỉnh sát biên dải quét thô, hoặc cực đại ở biên vùng tìm kiếm -> coi như thất bại
    tol_edge = 2 * cfg.scan_step;
    rough_edge = (zBest - zs(1) < tol_edge) || (zs(end) - zBest < tol_edge);

    [zc_sorted, order] = sort(cache.z);
    AF.zBest = zBest;
    AF.z_rough = zs(imax);               % đỉnh của lần quét thô
    AF.zs = zs;  AF.s = s;               % đường cong quét thô
    AF.zc = zc_sorted;  AF.fc = cache.f(order);   % mọi điểm đã đánh giá (thô + tinh chỉnh)
    AF.n_extra = numel(cache.z) - n_rough;        % số lần đánh giá thêm sau quét thô
    AF.n_halve = n_halve;
    AF.unimodal = uni;
    AF.edge = rough_edge || at_boundary;
end

function f = sog_eval(u, z, lambda0, dx)
    % Giá trị ToG tại một z duy nhất (gọi sog_autofocus với zs vô hướng)
    [~, s] = sog_autofocus(u, z, lambda0, dx, 1, 'tamura');
    f = s(1);
end

function [f, cache] = eval_cached(F, cache, zlist)
    % Đánh giá F tại các z trong zlist; điểm đã có trong cache thì dùng lại
    f = zeros(size(zlist));
    for k = 1:numel(zlist)
        j = find(abs(cache.z - zlist(k)) < 1e-12, 1);
        if isempty(j)
            f(k) = F(zlist(k));
            cache.z(end+1) = zlist(k);
            cache.f(end+1) = f(k);
        else
            f(k) = cache.f(j);
        end
    end
end

function tf = is_unimodal(f)
    % Tăng ngặt đến cực đại rồi giảm ngặt
    [~, im] = max(f);
    tf = all(diff(f(1:im)) > 0) && all(diff(f(im:end)) < 0);
end

function I = prep_img(I, roi_max)
    % Center-crop về tối đa roi_max x roi_max, RGB -> grayscale, đổi sang double
    [Ny, Nx, ~] = size(I);
    roi = min([roi_max, Ny, Nx]);
    r0  = floor((Ny - roi)/2) + 1;
    c0  = floor((Nx - roi)/2) + 1;
    I = I(r0 : r0 + roi - 1, c0 : c0 + roi - 1, :);
    if size(I, 3) == 3, I = rgb2gray(I); end
    I = double(I);
end

function str = ternary_edge(flag)
    if flag, str = '  <-- EDGE (đỉnh sát biên dải quét)'; else, str = ''; end
end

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