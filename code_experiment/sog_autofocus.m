%% autofocusing algorithm testing
function [zBest, scores] = sog_autofocus(U0, zs, wl, dx, n, metric, roi)
% SOG_AUTOFOCUS  Autofocus bang Sparsity of the Gradient (Gini / Tamura).
%
%   [zBest, scores] = sog_autofocus(U0, zs, wl, dx, n, metric, roi)
%
%   U0     : truong phuc tai mat sensor (hologram in-line: sqrt(I ./ I_nen))
%   zs     : vector khoang cach quet [m]
%   wl     : buoc song trong chan khong [m]
%   dx     : pixel pitch [m]
%   n      : chi so khuc xa moi truong (glycerin ~1.47), mac dinh 1
%   metric : 'gini' (mac dinh) | 'tamura'
%   roi    : {rows, cols} chi so ROI, mac dinh toan anh
%
%   Vi du:
%     zs = (1:0.05:5) * 1e-3;
%     [zBest, s] = sog_autofocus(U0, zs, 532e-9, 2.2e-6, 1.47, 'gini');
%     plot(zs*1e3, s); xlabel('z [mm]'); ylabel('SoG');
%
%   Luu y: cong thuc gradient (sai phan phuc) va chieu cuc tri (max) viet
%   theo dinh nghia SoG(U) = S(|grad U|); can doi chieu voi bai goc
%   (Zhang et al., Opt. Lett. 42, 3824, 2017).

if nargin < 5 || isempty(n),      n = 1;          end
if nargin < 6 || isempty(metric), metric = 'gini'; end
if nargin < 7,                    roi = [];       end

scores = zeros(size(zs));
for k = 1:numel(zs)
    U = asm_prop(U0, -zs(k), wl, dx, n);   % lan truyen nguoc
    if ~isempty(roi)
        U = U(roi{1}, roi{2});
    end
    scores(k) = sog_metric(U, metric);
end
[~, idx] = max(scores);
zBest = zs(idx);
end

function U = asm_prop(U0, z, wl, dx, n)
% Angular spectrum trong moi truong chi so n; z la khoang cach vat ly.
[ny, nx] = size(U0);
fx = [0:ceil(nx/2)-1, -floor(nx/2):-1] / (nx*dx);
fy = [0:ceil(ny/2)-1, -floor(ny/2):-1] / (ny*dx);
[FX, FY] = meshgrid(fx, fy);
arg = 1 - (wl*FX/n).^2 - (wl*FY/n).^2;
H = exp(1i * 2*pi * n/wl * z * sqrt(max(arg, 0))) .* (arg > 0);
U = ifft2(fft2(U0) .* H);
end

function s = sog_metric(U, metric)
% S(|grad U|) voi sai phan phuc theo hai huong.
gx = diff(U, 1, 2);  gx = gx(1:end-1, :);
gy = diff(U, 1, 1);  gy = gy(:, 1:end-1);
g  = sqrt(abs(gx).^2 + abs(gy).^2);
g  = g(:);

switch lower(metric)
    case 'tamura'
        s = sqrt(std(g) / mean(g));
    case 'gini'
        c = sort(g);
        N = numel(c);
        k = (1:N).';
        s = 1 - 2 * sum( (c / sum(c)) .* ((N - k + 0.5) / N) );
    otherwise
        error('metric phai la ''gini'' hoac ''tamura''.');
end
end