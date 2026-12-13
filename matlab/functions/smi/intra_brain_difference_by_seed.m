function differences = intra_brain_difference_by_seed(mats, q_low, q_high)
%INTRA_BRAIN_DIFFERENCE_BY_SEED  Intra-brain coherence in high minus low inter-brain synchrony.
%
% For every seed region, the windows of a dyad are divided into a low and a
% high set by the inter-brain synchrony of the seed (see high_low_sets).
% For every pair of regions of one brain, the difference of a dyad is
%   (high - low) / mean([high, low])
% where high and low are the mean intra-brain coherence of the pair in the
% high set and in the low set. The result is the mean of these differences
% across dyads: one region-by-region matrix per seed region and role.
%
% Inputs
%   mats           Output of build_wtc_window_matrices.
%   q_low, q_high  Quantile levels, 0 < q_low <= q_high < 1.
%
% Output
%   differences  Structure with the fields
%                  parent     nROI x nROI x nROI (third dimension: seed)
%                  child      nROI x nROI x nROI (third dimension: seed)
%                  n_dyads    number of dyads
%                  roi_names  names of the regions

dyad_ids = unique(mats.dyad_id);
n_dyads  = length(dyad_ids);
n_rois   = length(mats.roi_names);

parent = zeros(n_rois, n_rois, n_rois);
child  = zeros(n_rois, n_rois, n_rois);

for seed_i = 1:n_rois
    parent_sum = zeros(n_rois, n_rois);
    child_sum  = zeros(n_rois, n_rois);

    for dyad_i = 1:n_dyads
        dyad_windows = find(mats.dyad_id == dyad_ids(dyad_i));
        inter_brain_sync = squeeze(mats.inter_brain(seed_i, seed_i, dyad_windows));
        [low_idx, high_idx] = high_low_sets(inter_brain_sync(:), q_low, q_high);

        parent_sum = parent_sum + high_low_difference( ...
            mats.parent_intra(:, :, dyad_windows(high_idx)), ...
            mats.parent_intra(:, :, dyad_windows(low_idx)));
        child_sum = child_sum + high_low_difference( ...
            mats.child_intra(:, :, dyad_windows(high_idx)), ...
            mats.child_intra(:, :, dyad_windows(low_idx)));
    end

    parent(:, :, seed_i) = parent_sum / n_dyads;
    child(:, :, seed_i)  = child_sum / n_dyads;
end

differences = struct();
differences.parent    = parent;
differences.child     = child;
differences.n_dyads   = n_dyads;
differences.roi_names = mats.roi_names;

end


function difference = high_low_difference(high_mats, low_mats)
% Difference between the mean matrix of the high and of the low set,
% divided by the mean of the two, for every cell.

high_mean = mean(high_mats, 3);
low_mean  = mean(low_mats, 3);
difference = (high_mean - low_mean) ./ ((high_mean + low_mean) / 2);

end
