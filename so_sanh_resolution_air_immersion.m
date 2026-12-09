
%% immersion_sim.m
% So sanh lensless in-line holography: khong immersion (n = 1) vs immersion (n > 1)
% Hien thi day du Profile & Mat cat ngang x-z cho ca PHA (Phase) va BIEN DO (Amplitude)

clear; close all; clc;

%% 1. THAM SO ------------------------------------------------------------
lam0    = 639e-9;                % buoc song chan khong [m]
p       = 2e-6;                  % pixel hieu dung [m]
N       = 1024;                  % cam bien N x N
n_list  = [1 1.515];             % [khong immersion, immersion]

z1_list = [8.5]*1e-3;    % mat phang gan vat nhat (z1), quet theo bien nay
K       = 5;                     % so anh lien tiep
dz      = 0.5e-3;                % khoang cach giua cac anh [m]
nIter   = 30;                    % so vong GS

phi0    = 1.5;                   % do sau pha cua cot [rad]
absn    = 0.02;                  % hap thu (cuong do) trong vung cot
w_px    = [1];             % be rong cot = khe [pixel]  (1 px = 2 um)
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
end