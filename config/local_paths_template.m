function paths = local_paths(paths)
%LOCAL_PATHS  Data folders on this machine.
%
% Copy this file to config/local_paths.m and edit the paths below.
% local_paths.m is not tracked by git.

% Folder with the wavelet transform files (two .mat files per dyad).
paths.wavelet_dir = '/path/to/wavelet_transforms';

% Game times for step 1, and game records for step 5.
paths.game_start_times_file = '/path/to/behavior/trial_game_start_times.csv';
paths.game_time_ranges_file = '/path/to/behavior/trial_game_time_ranges.csv';
paths.behavior_positions_file = '/path/to/behavior/game_positions.csv';
paths.behavior_game_list_file = '/path/to/behavior/game_list.csv';

% Folder for the output of the analysis steps (optional).
% paths.output_dir = '/path/to/output';

end
