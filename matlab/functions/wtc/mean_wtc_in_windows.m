function [window_mats, window_mats_norm, roi_labels] = ...
    mean_wtc_in_windows(wtc_entries, window_size_sec, stride_sec)
%MEAN_WTC_IN_WINDOWS  Region-by-region coherence matrix per sliding window.
%
% The coherence time series of every pair of regions is averaged within
% sliding windows. The result is one symmetric region-by-region matrix per
% window. The two orders of a pair (A with B, B with A) are averaged
% before the windows are formed.
%
% Inputs
%   wtc_entries      Output of wtc_by_epochs for ONE epoch.
%   window_size_sec  Length of a window in seconds.
%   stride_sec       Step between the starts of two windows in seconds.
%
% Outputs
%   window_mats       nROI x nROI x nWindows, mean coherence per window.
%   window_mats_norm  The same array after min-max scaling to [0, 1] with
%                     the minimum and maximum of the whole array.
%   roi_labels        Labels of the rows and columns (sorted).

n_entries = length(wtc_entries);
dt = wtc_entries(1).dt;

roi_1 = cell(n_entries, 1);
roi_2 = cell(n_entries, 1);
for i = 1:n_entries
    roi_1{i} = wtc_entries(i).roi_1;
    roi_2{i} = wtc_entries(i).roi_2;
end
roi_labels = unique([roi_1; roi_2]);
n_rois = length(roi_labels);

%% Mean time series per pair of regions, the two orders together
pair_wtc = cell(n_rois, n_rois);
for i = 1:n_rois
    for j = i:n_rois
        indices = find((strcmp(roi_1, roi_labels{i}) & strcmp(roi_2, roi_labels{j})) | ...
                       (strcmp(roi_1, roi_labels{j}) & strcmp(roi_2, roi_labels{i})));
        if ~isempty(indices)
            pair_wtc{i, j} = mean(cat(1, wtc_entries(indices).wtc), 1);
        end
    end
end

%% Mean within sliding windows
n_samples     = length(wtc_entries(1).wtc);
sample_rate   = 1 / dt;
window_length = floor(window_size_sec * sample_rate);
stride        = floor(stride_sec * sample_rate);

if n_samples < window_length
    window_length = n_samples;
end
n_windows = 1 + floor((n_samples - window_length) / stride);

window_mats = nan(n_rois, n_rois, n_windows);
for i = 1:n_rois
    for j = i:n_rois
        if ~isempty(pair_wtc{i, j})
            ts = pair_wtc{i, j};
            for w = 1:n_windows
                start_idx = floor((w - 1) * stride + 1);
                end_idx   = start_idx + window_length - 1;
                window_mean = mean(ts(start_idx:end_idx));

                window_mats(i, j, w) = window_mean;
                window_mats(j, i, w) = window_mean;
            end
        end
    end
end

%% Min-max scaling
min_val = min(window_mats(:));
max_val = max(window_mats(:));
window_mats_norm = (window_mats - min_val) / (max_val - min_val);

end
