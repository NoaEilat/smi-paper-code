function smi = compute_smi(metrics, q_low, q_high)
%COMPUTE_SMI  Synchrony Modulation Index (SMI) per dyad, role and region.
%
% For one dyad and one region, the windows of the dyad are divided by the
% inter-brain synchrony of that region:
%   low set   windows at or below the q_low quantile,
%   high set  windows at or above the q_high quantile.
% The SMI of a participant is the difference between the mean node
% strength of the region in the high set and in the low set, divided by
% the mean of the two:
%   SMI = (high - low) / mean([high, low])
%
% Inputs
%   metrics        Output of node_strength_and_ibs.
%   q_low, q_high  Quantile levels, 0 < q_low <= q_high < 1.
%
% Output
%   smi  Structure with the fields
%          parent     nDyads x nROI
%          child      nDyads x nROI
%          dyad_ids   nDyads x 1 (sorted)
%          roi_names  names of the columns
%          q_low, q_high

% The SMI of a region is the score with that region as seed and as target.
scores = smi_seed_by_target(metrics, q_low, q_high);

n_dyads = length(scores.dyad_ids);
n_rois  = length(scores.roi_names);
smi_parent = nan(n_dyads, n_rois);
smi_child  = nan(n_dyads, n_rois);
for roi_i = 1:n_rois
    smi_parent(:, roi_i) = scores.parent(:, roi_i, roi_i);
    smi_child(:, roi_i)  = scores.child(:, roi_i, roi_i);
end

smi = struct();
smi.parent    = smi_parent;
smi.child     = smi_child;
smi.dyad_ids  = scores.dyad_ids;
smi.roi_names = scores.roi_names;
smi.q_low     = q_low;
smi.q_high    = q_high;

end
