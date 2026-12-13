function [low_idx, high_idx] = high_low_sets(inter_brain_sync, q_low, q_high)
%HIGH_LOW_SETS  Windows of low and of high inter-brain synchrony.
%
% Inputs
%   inter_brain_sync  Inter-brain synchrony of one region in the windows of
%                     one dyad (vector).
%   q_low, q_high     Quantile levels.
%
% Outputs
%   low_idx   true for windows at or below the q_low quantile
%   high_idx  true for windows at or above the q_high quantile

thresh_high = quantile(inter_brain_sync, q_high);
thresh_low  = quantile(inter_brain_sync, q_low);
high_idx = inter_brain_sync >= thresh_high;
low_idx  = inter_brain_sync <= thresh_low;

end
