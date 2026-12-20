function stability = alignment_stability(directional_alignment)
%ALIGNMENT_STABILITY  Stability of the directional alignment over a game.
%
% The stability is the negative of the standard deviation of the change of
% the directional alignment from one sample to the next, after the linear
% trend and the mean of the series were removed. Values closer to zero
% mean a steadier alignment.
%
% Input
%   directional_alignment  Directional alignment over time (vector).
%
% Output
%   stability  Scalar; NaN when the series holds a NaN or fewer than two
%              samples.

signal = detrend(directional_alignment, 'linear');
signal = signal - mean(signal);
stability = -std(diff(signal));

end
