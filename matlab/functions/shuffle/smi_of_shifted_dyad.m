function [smi_parent, smi_child, n_windows] = smi_of_shifted_dyad(prep, shift_samples, cfg)
%SMI_OF_SHIFTED_DYAD  SMI of one dyad after a circular time shift of one participant.
%
% The wavelet transforms of the first participant are shifted circularly
% along time. The inter-brain coherence and the intra-brain coherence of
% the shifted participant are computed again, averaged in sliding windows
% and scaled as in the build of the window matrices, and the SMI of the
% dyad is computed from them. The trials are not cut to the game records.
%
% Inputs
%   prep           Output of prepare_dyad_for_shuffle.
%   shift_samples  Shift in samples.
%   cfg            Output of smi_config.
%
% Outputs
%   smi_parent, smi_child  1 x nROI
%   n_windows              number of windows of the dyad

roi_labels = cfg.roi_labels_in_data;

%% Shift
recording_x = prep.recording_x;
for row_i = 1:numel(recording_x.data.wtVals)
    recording_x.data.wtVals(row_i).wave = ...
        circular_shift_in_time(recording_x.data.wtVals(row_i).wave, shift_samples);
end

%% Coherence
inter_wtc = wtc_by_epochs(recording_x, prep.recording_y, cfg.period_band_sec, cfg.trial_epochs);
x_wtc     = wtc_by_epochs(recording_x, recording_x, cfg.period_band_sec, cfg.trial_epochs);

%% Windows of every trial
mats = struct();
mats.roi_names    = cfg.roi_names;
mats.inter_brain  = [];
mats.parent_intra = [];
mats.child_intra  = [];
mats.trial        = [];

for trial_i = 1:length(cfg.trial_epochs)
    epoch = cfg.trial_epochs{trial_i};
    [~, inter_norm, inter_rois] = mean_wtc_in_windows( ...
        inter_wtc(strcmp({inter_wtc.epoch}, epoch)), cfg.window_size_sec, cfg.stride_sec);
    [~, x_norm, x_rois] = mean_wtc_in_windows( ...
        x_wtc(strcmp({x_wtc.epoch}, epoch)), cfg.window_size_sec, cfg.stride_sec);

    if prep.x_is_parent
        parent_norm = x_norm;                parent_rois = x_rois;
        child_norm  = prep.y_norm{trial_i};  child_rois  = prep.y_rois{trial_i};
    else
        parent_norm = prep.y_norm{trial_i};  parent_rois = prep.y_rois{trial_i};
        child_norm  = x_norm;                child_rois  = x_rois;
    end

    inter_mat  = reorder_rois(inter_norm, inter_rois, roi_labels);
    parent_mat = reorder_rois(parent_norm, parent_rois, roi_labels);
    child_mat  = reorder_rois(child_norm, child_rois, roi_labels);

    if ~isequal(size(inter_mat), size(parent_mat), size(child_mat))
        error('smi:stop', ['Trial %d: the inter-brain and intra-brain matrices differ in size. ' ...
            'No handling is defined for this case.'], trial_i);
    end

    mats.inter_brain  = cat(3, mats.inter_brain, inter_mat);
    mats.parent_intra = cat(3, mats.parent_intra, parent_mat);
    mats.child_intra  = cat(3, mats.child_intra, child_mat);
    mats.trial        = [mats.trial; repmat(trial_i, size(inter_mat, 3), 1)];
end

%% SMI of the dyad
n_windows    = size(mats.inter_brain, 3);
mats.dyad_id = ones(n_windows, 1);

smi = compute_smi(node_strength_and_ibs(mats), cfg.smi_q_low, cfg.smi_q_high);
smi_parent = smi.parent;
smi_child  = smi.child;

end


function reordered = reorder_rois(mat, mat_rois, roi_labels)
% Rows and columns of mat in the order of roi_labels.

[is_present, idx] = ismember(roi_labels, mat_rois);
if ~all(is_present)
    error('smi:stop', 'A region is missing in a windowed matrix. No handling is defined for this case.');
end
reordered = mat(idx, idx, :);

end
