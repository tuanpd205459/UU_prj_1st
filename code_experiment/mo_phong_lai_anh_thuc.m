clear; clc; close all;

%% 1. Tham số hệ quang
width      = 1280;
height     = 720;
dx         = 3.45e-6;    % Kích thước pixel cảm biến (3.45 µm)
wavelength = 532e-9;     % Bước sóng laser xanh (532 nm)
z          = 7.5e-3;     % Khoảng cách truyền z = 7.5 mm
noise_std  = 0.04;       % Độ lệch chuẩn nhiễu cảm biến
seed       = 42;

[obj_img, holo_img] = simulate_inline_hologram(width, height, dx, wavelength, z, noise_std, seed);

%% 2. Lưu và hiển thị kết quả
imwrite(obj_img, 'synthetic_object.png');
imwrite(holo_img, 'synthetic_inline_hologram_7.5mm.png');

figure('Name', 'In-line Hologram Simulation');
subplot(1, 2, 1); imshow(obj_img);  title('Synthetic Object');
subplot(1, 2, 2); imshow(holo_img); title('Simulated In-line Hologram (z = 7.5 mm)');
fprintf('Đã tạo xong: synthetic_object.png và synthetic_inline_hologram_7.5mm.png\n');


%% ==================== CÁC HÀM HỖ TRỢ ====================

function [object_u8, hologram_u8] = simulate_inline_hologram(width, height, dx, wavelength, z, noise_std, seed)
    rng(seed);
    [obj_amp, obj_phase, dust_layers] = create_synthetic_object(width, height, 4, 180);

    % Trường sóng phức tại mặt phẳng vật (z = 0)
    field = obj_amp .* exp(1i * obj_phase);
    total_field = angular_spectrum_propagate(field, dx, wavelength, z);

    % Cộng dồn nhiễu xạ từ các lớp hạt bụi ở nhiều độ sâu khác nhau
    for idx = 1:numel(dust_layers)
        dust_mask = dust_layers{idx}.mask;
        z_off     = dust_layers{idx}.z_off;
        z_to_sensor = max(1e-3, z + z_off);

        dust_diffraction = angular_spectrum_propagate(complex(dust_mask), dx, wavelength, z_to_sensor);
        total_field = total_field .* dust_diffraction;
    end

    % Cường độ giao thoa ghi nhận trên cảm biến: I = |U|^2
    intensity = abs(total_field).^2 + noise_std * randn(height, width);

    % Chuẩn hóa về [0, 255] (cắt ngưỡng 0.5% - 99.5%)
    vals = sort(intensity(:));
    n_vals = numel(vals);
    p_low  = vals(max(1, round(0.005 * n_vals)));
    p_high = vals(min(n_vals, round(0.995 * n_vals)));

    hologram_norm = min(max((intensity - p_low) / (p_high - p_low + 1e-12), 0), 1);
    hologram_u8   = uint8(hologram_norm * 255);

    % Ảnh object tham chiếu (kết hợp biên độ & pha để dễ quan sát)
    obj_vis   = min(max(obj_amp .* (1 - 0.25 * double(obj_phase > 0)), 0), 1);
    object_u8 = uint8(obj_vis * 255);
end


function [amplitude, phase, dust_layers] = create_synthetic_object(width, height, num_bars, num_dust)
    amplitude = ones(height, width);
    phase     = zeros(height, width);

    bar_width      = floor(width * 0.14);
    gap            = floor(width * 0.10);
    start_x        = -floor(width * 0.04) + 1; % chỉ số MATLAB bắt đầu từ 1
    edge_thickness = 4;

    for i = 0:(num_bars - 1)
        x0 = start_x + i * (bar_width + gap);
        x1 = x0 + bar_width - 1;
        y0 = max(1, floor(height * (0.19 - 0.008 * i)) + 1);
        y1 = height;

        cx0 = max(1, x0);
        cx1 = min(width, x1);
        if cx1 >= cx0
            % Bên trong thanh trong suốt nhưng có độ lệch pha (vật pha)
            phase(y0:y1, cx0:cx1) = 1.6;

            % Viền khắc (tán xạ/hấp thụ nhẹ dọc theo cạnh trên và 2 cạnh đứng)
            amplitude(y0:min(height, y0 + edge_thickness - 1), cx0:cx1) = 0.45;
            if x0 >= 1
                amplitude(y0:y1, x0:min(width, x0 + edge_thickness - 1)) = 0.45;
            end
            if x1 <= width
                amplitude(y0:y1, max(1, x1 - edge_thickness + 1):x1) = 0.45;
            end
        end
    end

    % Thêm độ nhám bề mặt nhẹ
    amplitude = min(max(amplitude .* (1 + 0.03 * randn(height, width)), 0), 1);

    % Tạo các hạt bụi nhỏ ở nhiều mặt phẳng z khác nhau
    [xx, yy] = meshgrid(1:width, 1:height);
    z_offsets = [0.0, -2.5e-3, 2.5e-3];
    num_layers = numel(z_offsets);
    dust_layers = cell(1, num_layers);
    count = floor(num_dust / num_layers);

    for l = 1:num_layers
        layer_mask = ones(height, width);
        for p = 1:count
            cx      = rand() * width;
            cy      = rand() * height;
            radius  = 1.5 + rand() * 2.5;
            opacity = 0.25 + rand() * 0.50;

            dist2 = (xx - cx).^2 + (yy - cy).^2;
            particle = exp(-dist2 / (2 * (radius * 0.65)^2));
            layer_mask = layer_mask .* (1 - opacity * particle);
        end
        dust_layers{l} = struct('mask', layer_mask, 'z_off', z_offsets(l));
    end
end


function out = angular_spectrum_propagate(field, dx, wavelength, z)
    % Truyền trường sóng phức bằng Angular Spectrum (có edge padding)
    [ny, nx] = size(field);
    pad_y = floor(ny / 4);
    pad_x = floor(nx / 4);
    padded = pad_edge(field, pad_y, pad_x);

    [pny, pnx] = size(padded);
    fx = ifftshift((-floor(pnx/2) : ceil(pnx/2)-1) / (pnx * dx));
    fy = ifftshift((-floor(pny/2) : ceil(pny/2)-1) / (pny * dx));
    [FX, FY] = meshgrid(fx, fy);

    k   = 2 * pi / wavelength;
    arg = 1 - (wavelength * FX).^2 - (wavelength * FY).^2;
    kz  = k * sqrt(max(arg, 0));
    H   = exp(1i * kz * z) .* double(arg > 0);

    prop = ifft2(fft2(padded) .* H);
    out  = prop((pad_y + 1):(pad_y + ny), (pad_x + 1):(pad_x + nx));
end


function padded = pad_edge(A, pad_y, pad_x)
    % Edge padding không cần Image Processing Toolbox
    top    = repmat(A(1, :), pad_y, 1);
    bottom = repmat(A(end, :), pad_y, 1);
    V      = [top; A; bottom];
    left   = repmat(V(:, 1), 1, pad_x);
    right  = repmat(V(:, end), 1, pad_x);
    padded = [left, V, right];
end