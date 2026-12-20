function n_samples = count_game_samples(game_time_range, resolution_sec, start_time, end_time)
%COUNT_GAME_SAMPLES  Length of the record of a game on a regular time grid.
%
% The stretch from start_time to end_time is laid on a time grid with the
% spacing resolution_sec (the end time is added when the grid stops before
% it). One sample is counted for every pair of consecutive grid points.
% A game is counted only when it has the records of exactly two players
% and the two records overlap in time; otherwise the count is 0.
%
% Inputs
%   game_time_range  Rows of the game in the table of time ranges (one row
%                    per player, with first_timestamp and last_timestamp).
%   resolution_sec   Spacing of the time grid in seconds.
%   start_time, end_time  The stretch of the trial that is counted.
%
% Output
%   n_samples  Number of samples of the game record in that stretch.

n_samples = 0;

if height(game_time_range) ~= 2
    return
end
if max(game_time_range.first_timestamp) >= min(game_time_range.last_timestamp)
    return
end

time_grid = start_time : seconds(resolution_sec) : end_time;
if time_grid(end) < end_time
    time_grid(end + 1) = end_time;
end

n_samples = 1 + floor((length(time_grid) - 2) / 2);

end
