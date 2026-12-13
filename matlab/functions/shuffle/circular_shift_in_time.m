function shifted = circular_shift_in_time(signal, shift_samples)
%CIRCULAR_SHIFT_IN_TIME  Circular shift of a matrix along its second dimension (time).
%
% Inputs
%   signal         Matrix, time along the columns.
%   shift_samples  Number of samples by which the series is shifted. The
%                  first shift_samples columns move to the end.
%
% Output
%   shifted  The shifted matrix.

n = size(signal, 2);
shift_samples = mod(shift_samples, n);

if shift_samples > 0
    shifted = [signal(:, shift_samples + 1:end), signal(:, 1:shift_samples)];
else
    shifted = signal;
end

end
