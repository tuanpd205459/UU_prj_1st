%% Autofocusing Algorithm Testing - Fixed Capture at 5 mm
clc; clear; close all;
addpath('D:\tuan\DarkFocus-main\DarkFocus-main');

%% 1. THAM SỐ
lambda     = 639e-9;           % Bước sóng (m)
dx         = 2e-6;             % Kích thước pixel hiệu dụng (m)
N          = 512;              % Kích thước ảnh (N x N)

z_capture  = 5e-3;             % Vị trí thu ảnh hologram 1 cố định (5 mm)
dz         = 2e-3;             % Khoảng cách tới hologram 2 (z2 = 7 mm)
z_search   = (3.5 : 0.01 : 6.5) * 1e-3; % Vùng tìm kiếm tiêu điểm quanh 5 mm (bước 10 um)
Iterations = 400;              % Số vòng lặp Phase Retrieval

%% 2. TẠO VẬT MẪU (4 viền hình chữ nhật khắc laser)
um = 1e-6;
x = ((1:N) - N/2 - 1) * dx;
[X, Y] = meshgrid(x);

m_edge = zeros(N);
for xc = [-360, -120, 120, 360] * um
    d_rect = max(abs(X - xc) - 65*um, abs(Y) - 380*um);
    m_edge = max(m_edge, exp(-(d_rect / (10*um)).^2));
end

t    = max(1 - 0.45*m_edge, 0.05) .* exp(1i * 4.0 * m_edge);
Fobj = FT2Dc(t);

%% 3. THU 2 HOLOGRAM TẠI z = 5 mm VÀ z = 7 mm
area = N * dx;
holo = cell(1, 2);

for k = 1:2
    H_sim   = Propagator(N, N, lambda, area, area, z_capture + (k-1)*dz);
    U       = IFT2Dc(Fobj .* H_sim);
    holo{k} = abs(U).^2;
end
amp1 = sqrt(holo{1}); 
amp2 = sqrt(holo{2});

%% 4. PHASE RETRIEVAL (Gerchberg-Saxton)
Hf = Propagator(N, N, lambda, area, area, dz);
Hb = conj(Hf);
u1 = amp1;

for it = 1:Iterations
    u2 = amp2 .* exp(1i * angle(IFT2Dc(FT2Dc(u1) .* Hf)));
    u1 = amp1 .* exp(1i * angle(IFT2Dc(FT2Dc(u2) .* Hb)));
end

%% 5. TÌM TIÊU ĐIỂM QUANH VÙNG 5 mm & VẼ KẾT QUẢ
[z_est, score] = sog_autofocus(u1, z_search, lambda, dx, 1.0, 'tamura');
fprintf('Vị trí thu: %.2f mm | Tìm được: %.3f mm | Sai số: %+.1f um\n', ...
        z_capture*1e3, z_est*1e3, (z_est - z_capture)*1e6);

% Tái tạo ảnh pha tại đúng điểm z_est vừa tìm được & khử lệch pha nền
H_back = Propagator(N, N, lambda, area, area, -z_est);
u_PR   = IFT2Dc(FT2Dc(u1) .* H_back);
phi    = angle(u_PR);
phi    = angle(exp(1i * (phi - angle(mean(exp(1i * phi(:)))))));

figure('Color', 'w', 'Position', [100 100 1000 350]);
subplot(1,3,1); imagesc(holo{1}); axis image off; colormap gray; title('Hologram 1 (z = 5 mm)');
subplot(1,3,2); imagesc(phi); axis image off; title(sprintf('Pha tái tạo tại z = %.2f mm', z_est*1e3));
subplot(1,3,3); plot(z_search*1e3, score, 'LineWidth', 1.5); hold on; grid on;
xline(z_capture*1e3, 'r--', '5.0 mm (Thật)');
xlabel('z (mm)'); ylabel('Focus metric'); title('Đường cong hội tụ');
%% 5b. TÁCH LỚP: ToG trên trường CHÍNH XÁC (không qua PR)
Hz     = Propagator(N, N, lambda, area, area, z_capture);
U1true = IFT2Dc(Fobj .* Hz);                       % trường thật tại mặt phẳng 1
[z_ex, score_ex] = sog_autofocus(U1true, z_search, lambda, dx, 1.0, 'tamura');
fprintf('ToG trên trường chính xác: %.3f mm (%+.1f um)\n', z_ex*1e3, (z_ex - z_capture)*1e6);

% chất lượng PR: độ trùng u1 với trường thật (1 = hoàn hảo, bỏ pha toàn cục)
ov = abs(sum(conj(U1true(:)) .* u1(:))) / (norm(U1true(:)) * norm(u1(:)));
fprintf('Độ trùng u1 (PR) vs trường thật: %.4f\n', ov);

nm = @(v) (v - min(v)) / (max(v) - min(v));
figure('Color','w'); hold on; grid on;
plot(z_search*1e3, nm(score), 'LineWidth', 1.5);
plot(z_search*1e3, nm(score_ex), 'LineWidth', 1.5);
xline(z_capture*1e3, 'k--'); legend('sau PR', 'trường chính xác');

%% 5c. PHỤ THUỘC VÀO ĐỘ MẠNH PHA (trường chính xác)
for ph = [0.5 1 2 4]
    Ut = IFT2Dc(FT2Dc((1 - 0.45*m_edge) .* exp(1i*ph*m_edge)) .* Hz);
    ze = sog_autofocus(Ut, z_search, lambda, dx, 1.0, 'tamura');
    fprintf('phase = %.1f rad -> z_est = %.3f mm (%+.1f um)\n', ph, ze*1e3, (ze - z_capture)*1e6);
end
%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================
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