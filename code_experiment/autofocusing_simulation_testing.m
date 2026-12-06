%% autofocusing algorithm testing
clc; clear; close all;
tic

%% 0. PATH
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261128');
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261202');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\DarkFocus-main\DarkFocus-main');
addpath('D:\tuan\UU_prj_1st\data_experiment\data_20261202');
addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\akansha\UU_prj_1st\data_experiment\data_20261128');

%% autofocus_sim_compare.m
% So sánh SoG-ToG (sog_autofocus, 'tamura') và DarkFocus trên hologram MÔ PHỎNG
% (biết trước ground truth z1) thay cho ảnh thực.
%
% 3 phép đo được so với ground truth:
%   (A) SoG-ToG  trên sqrt(hologram1)  -> chỉ có hologram, chưa phase retrieval
%   (B) SoG-ToG  trên u1 (sau PR)      -> như script gốc
%   (C) DarkFocus trên hologram1       -> như script gốc
% (A) và (C) cùng đầu vào => so sánh công bằng giữa 2 thuật toán.
% (B) cho thấy phase retrieval có giúp SoG-ToG hay không.

tic

%% 0. PATH
% addpath('D:\tuan\DarkFocus-main\DarkFocus-main');
% addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\codeMatlab\DarkFocus-main\DarkFocus-main');
% % sog_autofocus.m phải nằm cùng thư mục với file này (hoặc đã addpath)

%% 1. SETTINGS & PARAMETERS
set(groot, 'defaultAxesFontName', 'Times New Roman', ...
           'defaultTextFontName', 'Times New Roman', ...
           'defaultAxesTickLabelInterpreter', 'latex', ...
           'defaultTextInterpreter', 'latex', ...
           'defaultLegendInterpreter', 'latex');

n_medium      = 1.0;                 % 1.0 = air, ~1.333 = water ...
cfg.lambda    = 639e-9 / n_medium;   % bước sóng trong môi trường (m)
cfg.dx        = 2e-6;                % pixel hiệu dụng (m)
cfg.N         = 512;                 % ROI giống script thật
cfg.Ns        = 2048;                % lưới mô phỏng (lớn hơn ROI để không bị wrap-around)
cfg.z1        = 5.0e-3;              % GROUND TRUTH: khoảng cách vật -> mặt phẳng 1 (m)
cfg.dz        = 2.0e-3;              % z2 - z1 (giống idx1 = 4, idx2 = 8)
cfg.scan_off  = 0.3e-3;              % lệch tâm quét so với z1 thật (giả lập sai số đọc stage)
cfg.scan_hw   = 1.5e-3;              % nửa bề rộng dải quét, DÙNG CHUNG cho cả 2 thuật toán (m)
cfg.scan_step = 10e-6;               % bước quét chung (m)
cfg.obj_type   = 'mixed';             % 'lines' | 'grating' | 'dots' | 'mixed'  (vật pha thuần)
cfg.phase_peak = 1;                 % độ lệch pha cực đại (rad) = 2*pi*dn*L/lambda0
cfg.line_w     = 5e-6;                % bề rộng vạch/đường (m); nên >= 2 pixel
cfg.absorb     = 0;                   % hấp thụ tương đối ở vùng ghi (0 = pha thuần)
cfg.noise_rel  = 0.01;                % nhiễu Gauss so với mean (0 = không nhiễu)
cfg.seed      = 1;
Iterations    = 100;                 % số vòng phase retrieval
do_sweep      = true;                % true: quét nhiều z1 và nhiều loại vật (mất vài phút)

method_names = {'SoG-ToG on hologram (no PR)', ...
                'SoG-ToG on u1 (after PR)', ...
                'DarkFocus on hologram'};
flag_str = {'', ' EDGE'};            % EDGE = đỉnh nằm sát biên dải quét -> coi như thất bại

%% 2. CASE ĐƠN (có figure + progress của DarkFocus)
R = run_case(cfg, Iterations, 1);

z_est  = [R.zA, R.zB, R.zC];                 % m
err_um = (z_est - cfg.z1) * 1e6;

fprintf('\n=== Ground truth z1 = %.4f mm | tâm quét = %.4f mm | dải quét = +-%.2f mm | vật = %s ===\n', ...
    cfg.z1*1e3, (cfg.z1 + cfg.scan_off)*1e3, cfg.scan_hw*1e3, cfg.obj_type);
fprintf('%-28s %12s %12s\n', 'Method', 'z_est (mm)', 'err (um)');
for k = 1:3
    fprintf('%-28s %12.4f %+12.1f%s\n', method_names{k}, z_est(k)*1e3, err_um(k), flag_str{R.edge(k) + 1});
end
fprintf('Độ trùng vật thật / tái tạo tại -z1:  hologram-only = %.3f | sau PR = %.3f\n', ...
    R.ov_holo, R.ov_PR);

% --- Figure 1: dữ liệu mô phỏng + tái tạo tại z1 thật
x_um = ((1:cfg.N) - floor(cfg.N/2) - 1) * cfg.dx * 1e6;
figure('Color', 'w', 'Position', [100, 100, 1150, 700]);
subplot(2,3,1); imagesc(x_um, x_um, angle(R.t_roi));      axis image; colormap(gca, gray); colorbar;
title('True phase (rad)'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(2,3,2); imagesc(x_um, x_um, R.hologram1);         axis image; colormap(gca, gray); colorbar;
title('Hologram 1 ($z_1$)'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(2,3,3); imagesc(x_um, x_um, R.hologram2);         axis image; colormap(gca, gray); colorbar;
title('Hologram 2 ($z_2$)'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(2,3,4); imagesc(x_um, x_um, angle(R.u_obj_holo)); axis image; colormap(gca, gray); colorbar;
title('Phase, back-prop $-z_1$, hologram only'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(2,3,5); imagesc(x_um, x_um, angle(R.u_obj_PR));   axis image; colormap(gca, gray); colorbar;
title('Phase, back-prop $-z_1$, after PR'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
subplot(2,3,6); imagesc(x_um, x_um, abs(R.u_obj_PR));     axis image; colormap(gca, gray); colorbar;
title('Amplitude, back-prop $-z_1$, after PR'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');
figure;
imagesc(x_um, x_um, abs(R.t_roi));      axis image; colormap(gca, gray); colorbar;
title('True phase (rad)'); xlabel('$x$ ($\mu$m)'); ylabel('$y$ ($\mu$m)');


% --- Figure 2: đường cong focus (min-max normalize để đặt chung 1 trục)
mm_norm = @(v) (v - min(v)) ./ (max(v) - min(v) + eps);
figure('Color', 'w'); hold on; grid on;
plot(R.zs*1e3, mm_norm(R.sA(:).'), 'LineWidth', 1.5);
plot(R.zs*1e3, mm_norm(R.sB(:).'), 'LineWidth', 1.5);
leg = method_names(1:2);
if ~isempty(R.zD)
    plot(R.zD, mm_norm(R.fC_plot), 'LineWidth', 1.5);
    leg{end+1} = method_names{3};
end
xline(cfg.z1*1e3, 'k--', 'truth');
xlabel('$z$ (mm)'); ylabel('Focus metric (normalized)');
legend(leg, 'Location', 'best');
title('Focus curves');

% Muốn xem GUI của DarkFocus như script gốc, bỏ comment dòng dưới:
% DarkFocusGUI_single(R.fC, R.opts, R.DarkVolume);

%% 3. SWEEP: nhiều z1 x nhiều loại vật
if do_sweep
    z_list = [3.5 5 6.5 8 9.5] * 1e-3;
    types  = {'amp', 'phase', 'mixed'};
    nT = numel(types);  nZ = numel(z_list);
    ERR  = nan(nT, nZ, 3);
    EDGE = false(nT, nZ, 3);
    OV   = nan(nT, nZ, 2);

    for it = 1:nT
        for iz = 1:nZ
            c2 = cfg;  c2.obj_type = types{it};  c2.z1 = z_list(iz);
            Rk = run_case(c2, Iterations, 0);
            ERR(it, iz, :)  = ([Rk.zA, Rk.zB, Rk.zC] - c2.z1) * 1e6;
            EDGE(it, iz, :) = Rk.edge;
            OV(it, iz, :)   = [Rk.ov_holo, Rk.ov_PR];
            fprintf('sweep: %-6s z1 = %.1f mm xong (%.0f s)\n', types{it}, c2.z1*1e3, toc);
        end
    end

    fprintf('\n=== SWEEP: sai số z_est - z_true (um) ===\n');
    for it = 1:nT
        fprintf('\n--- vật: %s ---\n', types{it});
        fprintf('%-28s', 'z1 (mm)');  fprintf('%9.2f', z_list*1e3);  fprintf('%12s\n', 'mean|err|');
        for k = 1:3
            e = squeeze(ERR(it, :, k));
            fprintf('%-28s', method_names{k});  fprintf('%9.1f', e);
            fprintf('%12.1f  (EDGE: %d/%d)\n', mean(abs(e)), sum(EDGE(it, :, k)), nZ);
        end
        fprintf('%-28s', 'overlap hologram-only');  fprintf('%9.3f\n', mean(OV(it, :, 1)));
        fprintf('%-28s', 'overlap after PR');        fprintf('%9.3f\n', mean(OV(it, :, 2)));
    end

    figure('Color', 'w', 'Position', [100, 100, 1250, 380]);
    mk = {'o-', 's-', '^-'};
    for it = 1:nT
        subplot(1, nT, it); hold on; grid on;
        for k = 1:3
            plot(z_list*1e3, squeeze(ERR(it, :, k)), mk{k}, 'LineWidth', 1.4);
        end
        yline(0, 'k:');
        xlabel('$z_1$ (mm)'); ylabel('$z_{est} - z_{true}$ ($\mu$m)');
        title(types{it});
        if it == 1, legend(method_names, 'Location', 'best'); end
    end
end

toc

%% =========================================================================
%                               FUNCTIONS
% =========================================================================
function R = run_case(cfg, Iterations, verbose)
    N = cfg.N;  dx = cfg.dx;  lambda = cfg.lambda;
    z1 = cfg.z1;  dz = cfg.dz;  z2 = z1 + dz;
    area = N * dx;

    % --- 1) Tạo vật + hologram mô phỏng trên lưới lớn, cắt ROI NxN ---
    t = make_object(cfg);
    c = floor((cfg.Ns - N)/2) + 1;
    t_roi = t(c:c+N-1, c:c+N-1);
    hologram1 = sim_hologram(t, cfg, z1, cfg.seed + 1);
    hologram2 = sim_hologram(t, cfg, z2, cfg.seed + 2);

    % --- 2) Tiền xử lý y hệt script thật ---
    hologram1 = max(hologram1, 0);   hologram2 = max(hologram2, 0);
    hologram1 = hologram1 / mean(hologram1(:));
    hologram2 = hologram2 / mean(hologram2(:));
    amp1 = sqrt(hologram1);          amp2 = sqrt(hologram2);

    % --- 3) Phase retrieval 2 mặt phẳng (y hệt script thật) ---
    prop_dz       = Propagator(N, N, lambda, area, area,  dz);
    prop_minus_dz = Propagator(N, N, lambda, area, area, -dz);
    prop_minus_z1 = Propagator(N, N, lambda, area, area, -z1);

    u1 = amp1 .* exp(1i * zeros(N, N));
    for iter = 1:Iterations
        u2_sim = IFT2Dc(FT2Dc(u1) .* prop_dz);
        u2     = amp2 .* exp(1i * angle(u2_sim));
        u1_sim = IFT2Dc(FT2Dc(u2) .* prop_minus_dz);
        u1     = amp1 .* exp(1i * angle(u1_sim));
    end

    % --- 4) Chất lượng tái tạo tại -z1 so với vật thật ---
    u_obj_PR   = IFT2Dc(FT2Dc(u1) .* prop_minus_z1);
    u_obj_holo = IFT2Dc(FT2Dc(amp1 .* exp(1i * zeros(N, N))) .* prop_minus_z1);

    % --- 5) Autofocus: dải quét và bước quét CHUNG cho cả 2 thuật toán ---
    zc = z1 + cfg.scan_off;
    zs = (zc - cfg.scan_hw : cfg.scan_step : zc + cfg.scan_hw);

    [zA, sA] = sog_autofocus(amp1, zs, lambda, dx, 1, 'tamura');   % (A) hologram only
    [zB, sB] = sog_autofocus(u1,   zs, lambda, dx, 1, 'tamura');   % (B) sau PR

    opts = [];
    opts.dist      = zc * 1e3;                          % mm
    opts.distRange = [-cfg.scan_hw, cfg.scan_hw] * 1e6; % um
    opts.distStep  = cfg.scan_step * 1e6;               % um
    opts.lambda    = lambda * 1e6;                      % um
    opts.pixSize   = dx * 1e6;                          % um
    opts.mag       = 1;
    adv = [];
    adv.ROI          = 0;
    adv.showProgress = verbose;
    adv.otherMethods = 0;
    [zC_mm, fC, DarkVolume] = DarkFocus(hologram1, opts, adv); % (C)
    zC = zC_mm * 1e-3;

    % Trục z cho đường cong DarkFocus (giả định trải đều trên dải quét)
    if isnumeric(fC) && isvector(fC)
        fC_plot = fC(:).';
        zD = opts.dist + linspace(opts.distRange(1), opts.distRange(2), numel(fC_plot)) * 1e-3;  % mm
    else
        fC_plot = [];  zD = [];
    end

    % Đỉnh sát biên dải quét -> thất bại
    lo = zs(1);  hi = zs(end);  tol = 2 * cfg.scan_step;
    is_edge = @(z) (z - lo < tol) || (hi - z < tol);

    R.zA = zA;  R.zB = zB;  R.zC = zC;
    R.sA = sA;  R.sB = sB;  R.zs = zs;
    R.fC = fC;  R.fC_plot = fC_plot;  R.zD = zD;
    R.opts = opts;  R.DarkVolume = DarkVolume;
    R.edge = [is_edge(zA), is_edge(zB), is_edge(zC)];
    R.ov_PR   = field_overlap(t_roi, u_obj_PR);
    R.ov_holo = field_overlap(t_roi, u_obj_holo);
    R.t_roi = t_roi;  R.hologram1 = hologram1;  R.hologram2 = hologram2;
    R.u_obj_PR = u_obj_PR;  R.u_obj_holo = u_obj_holo;
end

function t = make_object(cfg)
    % Vật PHA thuần mô phỏng pattern laser ghi trong cover glass:
    %   'lines'   : các đoạn thẳng ngẫu nhiên (kiểu waveguide)
    %   'grating' : 2 ô cách tử 160x160 um (pitch 16 um và 24 um, xoay khác nhau)
    %   'dots'    : mảng chấm 5x5 (voxel), pitch 50 um, đường kính 10 um
    %   'mixed'   : cả ba
    % m (0..1, mép mềm ~1 pixel) -> pha = phase_peak * m ;  t = (1 - absorb*m) .* exp(i*pha)
    Ns = cfg.Ns;  dx = cfg.dx;  um = 1e-6;
    rng(cfg.seed);
    x = ((1:Ns) - Ns/2 - 1) * dx;
    [X, Y] = meshgrid(x, x);
    w = cfg.line_w;
    m = zeros(Ns);

    % --- đường thẳng: vị trí, góc, độ dài, biên độ pha ngẫu nhiên (nằm trong ROI)
    if any(strcmp(cfg.obj_type, {'lines', 'mixed'}))
        for k = 1:10
            hl = (30 + 70*rand) * um;                           % nửa chiều dài 30-100 um
            c  = (2*rand(1,2) - 1) * (0.45*cfg.N*dx - hl);      % tâm
            th = pi * rand;                                     % góc
            d  = hl * [cos(th), sin(th)];
            m  = max(m, (0.6 + 0.4*rand) * seg_mask(X, Y, c - d, c + d, w, dx));
        end
    end

    % --- cách tử: [cx cy pitch angle] (um, um, um, độ)
    if any(strcmp(cfg.obj_type, {'grating', 'mixed'}))
        gr = [-200, 0, 16,  0;
               200, 0, 24, 60];
        for k = 1:size(gr, 1)
            p  = gr(k,3) * um;  th = gr(k,4) * pi/180;
            u  =  (X - gr(k,1)*um)*cos(th) + (Y - gr(k,2)*um)*sin(th);   % vuông góc vạch
            v  = -(X - gr(k,1)*um)*sin(th) + (Y - gr(k,2)*um)*cos(th);   % dọc vạch
            d  = abs(mod(u + p/2, p) - p/2);                             % khoảng cách tới vạch gần nhất
            inside = (abs(u) <= 80*um) & (abs(v) <= 80*um);
            m  = max(m, inside .* 0.5 .* (1 - tanh((d - w/2) / dx)));
        end
    end

    % --- mảng chấm 5x5
    if any(strcmp(cfg.obj_type, {'dots', 'mixed'}))
        p  = 50*um;  rd = 5*um;
        dc = [0, 0];
        if strcmp(cfg.obj_type, 'mixed'), dc = [0, -280] * um; end   % tránh chồng lên cách tử
        u  = X - dc(1);  v = Y - dc(2);
        d  = hypot(mod(u + p/2, p) - p/2, mod(v + p/2, p) - p/2);
        inside = (abs(u) < 2.5*p) & (abs(v) < 2.5*p);
        m  = max(m, inside .* 0.5 .* (1 - tanh((d - rd) / dx)));
    end

    t = (1 - cfg.absorb * m) .* exp(1i * cfg.phase_peak * m);
end

function m = seg_mask(X, Y, a, b, w, dx)
    % Mặt nạ mềm quanh đoạn thẳng a->b, bề rộng w
    ab = b - a;
    s  = ((X - a(1))*ab(1) + (Y - a(2))*ab(2)) / sum(ab.^2);
    s  = min(max(s, 0), 1);
    d  = hypot(X - (a(1) + s*ab(1)), Y - (a(2) + s*ab(2)));
    m  = 0.5 * (1 - tanh((d - w/2) / dx));
end
function I = sim_hologram(t, cfg, z, seed)
    U = asm_forward(t, cfg.lambda, cfg.dx, z);   % chiếu sáng sóng phẳng biên độ 1
    I = abs(U).^2;
    c = floor((cfg.Ns - cfg.N)/2) + 1;
    I = I(c:c+cfg.N-1, c:c+cfg.N-1);
    I = I / mean(I(:)) * 128;                    % giống ảnh bmp 8 bit
    if cfg.noise_rel > 0
        rng(seed);
        I = I + cfg.noise_rel * 128 * randn(size(I));
    end
    I = round(min(max(I, 0), 255));              % lượng tử hoá 8 bit
end

function U = asm_forward(U0, lambda, dx, z)
    % Angular spectrum band-limited (Matsushima 2009), viết độc lập với Propagator
    % của pipeline để tránh "inverse crime". Cùng quy ước dấu: exp(+i*k*z).
    [Ny, Nx] = size(U0);
    fx = [0:Nx/2-1, -Nx/2:-1] / (Nx*dx);
    fy = [0:Ny/2-1, -Ny/2:-1].' / (Ny*dx);
    [FX, FY] = meshgrid(fx, fy);
    arg = 1/lambda^2 - FX.^2 - FY.^2;
    H = exp(1i * 2*pi * z * sqrt(max(arg, 0)));
    df   = 1 / (Nx*dx);
    fmax = 1 / (lambda * sqrt((2*df*z)^2 + 1));
    H(abs(FX) > fmax | abs(FY) > fmax | arg <= 0) = 0;
    U = ifft2(fft2(U0) .* H);
end

function ov = field_overlap(a, b)
    % Độ trùng phức (0..1) giữa vật thật và trường tái tạo, đã bỏ nền và pha/biên độ toàn cục
    sel = 65:size(a, 1)-64;
    a = a(sel, sel);  b = b(sel, sel);
    a = a / mean(a(:)) - 1;
    b = b / mean(b(:)) - 1;
    ov = abs(sum(conj(a(:)) .* b(:))) / sqrt(sum(abs(a(:)).^2) * sum(abs(b(:)).^2));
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