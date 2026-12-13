function smi = compute_smi_graded(metrics, version_type, n_bins)
%COMPUTE_SMI_GRADED  Graded versions of the Synchrony Modulation Index.
%
% Within one dyad and region, the windows are ordered by the inter-brain
% synchrony of the region and every window receives a weight between -1
% (lowest synchrony) and +1 (highest synchrony). With H the weighted mean
% node strength of the windows with a positive weight and L the weighted
% mean of the windows with a negative weight (weighted by the size of the
% weight), the index is
%   (H - L) / mean([H, L])
%
% Inputs
%   metrics       Output of node_strength_and_ibs.
%   version_type  'bins'  The ordered windows are divided into n_bins bins
%                         that hold equal numbers of windows. The weights
%                         of the bins are evenly spaced from -1 to +1, and
%                         every bin enters with its mean node strength.
%                 'rank'  Continuous version: every window has its own
%                         weight, evenly spaced by rank from -1 to +1.
%                         Windows with the same synchrony share the mean of
%                         their ranks.
%   n_bins        Number of bins for 'bins' (a whole number, at least 2).
%
% Output
%   smi  Structure with the fields parent and child (nDyads x nROI),
%        dyad_ids (sorted) and roi_names.

assert(ischar(version_type) && any(strcmp(version_type, {'bins', 'rank'})), ...
    'version_type must be ''bins'' or ''rank''.');
if strcmp(version_type, 'bins')
    assert(nargin == 3 && isscalar(n_bins) && n_bins == round(n_bins) && n_bins >= 2, ...
        'n_bins must be a whole number of at least 2.');
end

dyad_ids = unique(metrics.dyad_id);
n_dyads  = length(dyad_ids);
n_rois   = length(metrics.roi_names);

smi_parent = nan(n_dyads, n_rois);
smi_child  = nan(n_dyads, n_rois);

for roi_i = 1:n_rois
    for dyad_i = 1:n_dyads
        in_dyad = metrics.dyad_id == dyad_ids(dyad_i);
        inter_brain_sync     = metrics.inter_brain_sync(in_dyad, roi_i);
        parent_node_strength = metrics.parent_node_strength(in_dyad, roi_i);
        child_node_strength  = metrics.child_node_strength(in_dyad, roi_i);
        n = numel(inter_brain_sync);

        if strcmp(version_type, 'rank')
            window_weights = -1 + 2 * (mean_ranks(inter_brain_sync) - 1) / (n - 1);
            smi_parent(dyad_i, roi_i) = index_from_window_weights(parent_node_strength, window_weights);
            smi_child(dyad_i, roi_i)  = index_from_window_weights(child_node_strength, window_weights);
        else
            [bins, weights] = bins_and_weights(inter_brain_sync, n_bins);
            smi_parent(dyad_i, roi_i) = index_from_bins(parent_node_strength, bins, weights);
            smi_child(dyad_i, roi_i)  = index_from_bins(child_node_strength, bins, weights);
        end
    end
end

smi = struct();
smi.parent    = smi_parent;
smi.child     = smi_child;
smi.dyad_ids  = dyad_ids(:);
smi.roi_names = metrics.roi_names;

end


function [bins, weights] = bins_and_weights(inter_brain_sync, n_bins)
% The bins of windows (logical columns) and their weights for one dyad and
% region. Windows with the same synchrony keep their stored order.

n = numel(inter_brain_sync);
[~, order] = sort(inter_brain_sync, 'ascend');
window_rank = zeros(n, 1);
window_rank(order) = (1:n)';
bin_of_window = bin_of_rank(window_rank, n, n_bins);

bins = cell(1, n_bins);
for k = 1:n_bins
    bins{k} = bin_of_window == k;
end
weights = -1 + 2 * ((1:n_bins) - 1) / (n_bins - 1);

end


function bin = bin_of_rank(window_rank, n, n_bins)
% The bin (1 to n_bins) of the window with rank r among n windows. The
% window sits at the position (r - 0.5) / n of the ordered windows and
% belongs to bin k when (k - 1) / n_bins <= position < k / n_bins.
% Computed from whole numbers, so that rounding cannot change the result.

assert(n_bins <= n, 'More bins (%d) than windows (%d).', n_bins, n);
bin = floor(((2 * window_rank - 1) * n_bins) / (2 * n)) + 1;

end


function r = mean_ranks(x)
% Ranks 1 to n; equal values share the mean of their ranks.

n = numel(x);
[sorted, order] = sort(x(:), 'ascend');
ranks_sorted = (1:n)';
first = 1;
while first <= n
    last = first;
    while last < n && sorted(last + 1) == sorted(first)
        last = last + 1;
    end
    ranks_sorted(first:last) = (first + last) / 2;
    first = last + 1;
end
r = zeros(n, 1);
r(order) = ranks_sorted;

end


function index = index_from_bins(node_strength, bins, weights)
% The index from the mean node strength of every bin and its weight.

n_bins = numel(bins);
bin_means = nan(1, n_bins);
for k = 1:n_bins
    assert(any(bins{k}), 'A bin of windows is empty.');
    bin_means(k) = mean(node_strength(bins{k}));
end
pos  = weights > 0;
neg  = weights < 0;
high = sum(weights(pos) .* bin_means(pos)) / sum(weights(pos));
low  = sum(-weights(neg) .* bin_means(neg)) / sum(-weights(neg));
index = (high - low) ./ mean([high, low]);

end


function index = index_from_window_weights(node_strength, window_weights)
% The same formula with one weight per window.

pos  = window_weights > 0;
neg  = window_weights < 0;
high = sum(window_weights(pos) .* node_strength(pos)) / sum(window_weights(pos));
low  = sum(-window_weights(neg) .* node_strength(neg)) / sum(-window_weights(neg));
index = (high - low) ./ mean([high, low]);

end
