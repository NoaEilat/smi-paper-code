function n_windows = count_sliding_windows(n_samples, window_size_sec, stride_sec, dt)
%COUNT_SLIDING_WINDOWS  Number of sliding windows over the game record of a trial.
%
% The game record of a trial has n_samples rows at the sampling interval dt
% (seconds). One more window is counted when the record is a single sample
% short of it.

sample_rate   = 1 / dt;
window_length = floor(window_size_sec * sample_rate);
stride        = floor(stride_sec * sample_rate);

n_windows = 1 + floor((n_samples - window_length) / stride);
if floor(n_windows * stride + window_length) == (n_samples + 1)
    n_windows = n_windows + 1;
end

end
