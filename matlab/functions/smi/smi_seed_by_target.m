function scores = smi_seed_by_target(metrics, q_low, q_high)
%SMI_SEED_BY_TARGET  Modulation of node strength for every seed and target region.
%
% For one dyad, the windows are divided into a low and a high set by the
% inter-brain synchrony of the SEED region (see high_low_sets). For every
% TARGET region the score of a participant is
%   (high - low) / mean([high, low])
% where high and low are the mean node strength of the target region in
% the high set and in the low set.
%
% With seed = target the score is the Synchrony Modulation Index (SMI) of
% the region. With seed ~= target it is the specificity score: the
% modulation of another region by the inter-brain synchrony of the seed.
%
% Inputs
%   metrics        Output of node_strength_and_ibs.
%   q_low, q_high  Quantile levels, 0 < q_low <= q_high < 1.
%
% Output
%   scores  Structure with the fields
%             parent     nDyads x nROI (seed) x nROI (target)
%             child      nDyads x nROI (seed) x nROI (target)
%             dyad_ids   nDyads x 1 (sorted)
%             roi_names  names of the regions
%             q_low, q_high

assert(isscalar(q_low) && isscalar(q_high) && q_low > 0 && q_high < 1 && q_low <= q_high, ...
    'Expected 0 < q_low <= q_high < 1, got q_low = %g, q_high = %g.', q_low, q_high);

dyad_ids = unique(metrics.dyad_id);
n_dyads  = length(dyad_ids);
n_rois   = length(metrics.roi_names);

parent = nan(n_dyads, n_rois, n_rois);
child  = nan(n_dyads, n_rois, n_rois);

for seed_i = 1:n_rois
    for dyad_i = 1:n_dyads
        in_dyad = metrics.dyad_id == dyad_ids(dyad_i);
        [low_idx, high_idx] = high_low_sets(metrics.inter_brain_sync(in_dyad, seed_i), q_low, q_high);

        for target_j = 1:n_rois
            parent(dyad_i, seed_i, target_j) = high_low_index( ...
                metrics.parent_node_strength(in_dyad, target_j), low_idx, high_idx);
            child(dyad_i, seed_i, target_j) = high_low_index( ...
                metrics.child_node_strength(in_dyad, target_j), low_idx, high_idx);
        end
    end
end

scores = struct();
scores.parent    = parent;
scores.child     = child;
scores.dyad_ids  = dyad_ids(:);
scores.roi_names = metrics.roi_names;
scores.q_low     = q_low;
scores.q_high    = q_high;

end


function index = high_low_index(node_strength, low_idx, high_idx)
% Difference between the mean node strength in the high and in the low
% set, divided by the mean of the two.

high_mean = mean(node_strength(high_idx));
low_mean  = mean(node_strength(low_idx));
index = (high_mean - low_mean) ./ mean([high_mean, low_mean]);

end
