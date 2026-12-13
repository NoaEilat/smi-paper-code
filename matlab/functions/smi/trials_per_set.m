function counts = trials_per_set(metrics, q_low, q_high)
%TRIALS_PER_SET  Number of trials that contribute windows to the low and to the high set.
%
% For every dyad and region, the windows are divided into a low and a high
% set by the inter-brain synchrony of the region (see high_low_sets). The
% function counts the trials that have at least one window in each set.
%
% Inputs
%   metrics        Output of node_strength_and_ibs.
%   q_low, q_high  Quantile levels.
%
% Output
%   counts  Table with one row per dyad and region: dyad_id, roi,
%           n_trials (trials of the dyad), n_trials_in_low_set,
%           n_trials_in_high_set, n_windows_in_low_set,
%           n_windows_in_high_set.

dyad_ids = unique(metrics.dyad_id);
n_dyads  = length(dyad_ids);
n_rois   = length(metrics.roi_names);
n_rows   = n_dyads * n_rois;

dyad_id               = nan(n_rows, 1);
roi                   = cell(n_rows, 1);
n_trials              = nan(n_rows, 1);
n_trials_in_low_set   = nan(n_rows, 1);
n_trials_in_high_set  = nan(n_rows, 1);
n_windows_in_low_set  = nan(n_rows, 1);
n_windows_in_high_set = nan(n_rows, 1);

row = 0;
for dyad_i = 1:n_dyads
    in_dyad = metrics.dyad_id == dyad_ids(dyad_i);
    trial_of_window = metrics.trial(in_dyad);
    for roi_i = 1:n_rois
        [low_idx, high_idx] = high_low_sets(metrics.inter_brain_sync(in_dyad, roi_i), q_low, q_high);

        row = row + 1;
        dyad_id(row)               = dyad_ids(dyad_i);
        roi{row}                   = metrics.roi_names{roi_i};
        n_trials(row)              = numel(unique(trial_of_window));
        n_trials_in_low_set(row)   = numel(unique(trial_of_window(low_idx)));
        n_trials_in_high_set(row)  = numel(unique(trial_of_window(high_idx)));
        n_windows_in_low_set(row)  = sum(low_idx);
        n_windows_in_high_set(row) = sum(high_idx);
    end
end

counts = table(dyad_id, roi, n_trials, n_trials_in_low_set, n_trials_in_high_set, ...
    n_windows_in_low_set, n_windows_in_high_set);

end
