
clc; clear; close all;

addpath('C:\Users\admin\Máy tính\Lab Hayasaki\in-line holography liquid immersion\data_experiment\data_20261128');

%% 1. Read sample and background images
I_obj = double(imread('sample_4.5mm_Image__2026-11-28__18-08-00.bmp'));
I_bg  = double(imread('bg_4.5mm_Image__2026-11-28__18-06-28.bmp'));

% Convert RGB to grayscale
if size(I_obj, 3) == 3
    I_obj = rgb2gray(uint8(I_obj));
    I_obj = double(I_obj);
end

if size(I_bg, 3) == 3
    I_bg = rgb2gray(uint8(I_bg));
    I_bg = double(I_bg);
end

% Check image dimensions
assert(isequal(size(I_obj), size(I_bg)), ...
    'Sample and background images must have the same dimensions.');

%% 2. Background correction

epsilon = 1e-6;

% Method 1: Background subtraction
I_sub = I_obj - I_bg;

% Method 2: Background division (Flat-field correction)
I_div = I_obj ./ (I_bg + epsilon);

% Normalize mean intensity
I_div = I_div / mean(I_div(:));

% Method 3: Background normalization (Division - 1)
I_norm = (I_obj - I_bg) ./ (I_bg + epsilon);


%% 3. Display results in 4 separate figures

% Figure 1: Original sample
figure('Color', 'w');
imagesc(I_obj);
axis image;
colormap gray;
colorbar;
title('Original Sample (I_{obj})', ...
    'FontName', 'Times New Roman', 'FontSize', 14);

% Figure 2: Background subtraction
figure('Color', 'w');
imagesc(I_sub);
axis image;
colormap gray;
colorbar;
title('Background Subtraction (I_{obj} - I_{bg})', ...
    'FontName', 'Times New Roman', 'FontSize', 14);

% Figure 3: Background division
figure('Color', 'w');
imagesc(I_div);
axis image;
colormap gray;
colorbar;
title('Background Division (I_{obj} / I_{bg})', ...
    'FontName', 'Times New Roman', 'FontSize', 14);

% Figure 4: Background normalization
figure('Color', 'w');
imagesc(I_norm);
axis image;
colormap gray;
colorbar;
title('Background Normalization (I_{obj}/I_{bg} - 1)', ...
    'FontName', 'Times New Roman', 'FontSize', 14);
