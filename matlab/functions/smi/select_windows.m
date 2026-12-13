function subset = select_windows(metrics, window_mask)
%SELECT_WINDOWS  The per-window measures of a subset of the windows.
%
% Inputs
%   metrics      Output of node_strength_and_ibs.
%   window_mask  Logical vector, true for the windows to keep.
%
% Output
%   subset  The same structure with the chosen windows only.

subset = metrics;
subset.parent_node_strength = metrics.parent_node_strength(window_mask, :);
subset.child_node_strength  = metrics.child_node_strength(window_mask, :);
subset.inter_brain_sync     = metrics.inter_brain_sync(window_mask, :);
subset.dyad_id              = metrics.dyad_id(window_mask);
subset.trial                = metrics.trial(window_mask);

end
