function metrics = node_strength_and_ibs(mats)
%NODE_STRENGTH_AND_IBS  Intra-brain node strength and inter-brain synchrony per window.
%
% For every window:
%   node strength of a region  = mean intra-brain coherence of the region
%                                with the other regions of the same brain;
%   inter-brain synchrony      = coherence between the same region of the
%                                parent and of the child (the diagonal of
%                                the inter-brain matrix).
%
% Input
%   mats  Output of build_wtc_window_matrices.
%
% Output
%   metrics  Structure with the fields
%              parent_node_strength  nWindows x nROI
%              child_node_strength   nWindows x nROI
%              inter_brain_sync      nWindows x nROI
%              dyad_id, trial        nWindows x 1
%              roi_names             names of the columns

assert(~any(isnan(mats.inter_brain(:))) && ~any(isnan(mats.parent_intra(:))) && ...
    ~any(isnan(mats.child_intra(:))), 'The window matrices must not contain NaN.');

n_windows = size(mats.inter_brain, 3);
n_rois    = length(mats.roi_names);

parent_node_strength = nan(n_windows, n_rois);
child_node_strength  = nan(n_windows, n_rois);
inter_brain_sync     = nan(n_windows, n_rois);

for t = 1:n_windows
    parent_net = squeeze(mats.parent_intra(:, :, t));
    child_net  = squeeze(mats.child_intra(:, :, t));

    % The diagonal (a region with itself) is not part of the node strength.
    parent_net(logical(eye(size(parent_net)))) = NaN;
    child_net(logical(eye(size(child_net))))   = NaN;

    parent_node_strength(t, :) = mean(parent_net, 2, 'omitnan')';
    child_node_strength(t, :)  = mean(child_net, 2, 'omitnan')';
    inter_brain_sync(t, :)     = diag(mats.inter_brain(:, :, t));
end

metrics = struct();
metrics.parent_node_strength = parent_node_strength;
metrics.child_node_strength  = child_node_strength;
metrics.inter_brain_sync     = inter_brain_sync;
metrics.dyad_id              = mats.dyad_id;
metrics.trial                = mats.trial;
metrics.roi_names            = mats.roi_names;

end
