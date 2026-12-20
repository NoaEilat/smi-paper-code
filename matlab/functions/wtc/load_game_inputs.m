function game_inputs = load_game_inputs(cfg)
%LOAD_GAME_INPUTS  Game times used to cut every trial to the time of its game.
%
% Output
%   game_inputs.game_start_times  One row per game: the dyad (grp_nm), the
%                                 game identifier (game_uuid_text), the
%                                 start time (Time) and the event (Event).
%   game_inputs.game_time_ranges  One row per game and player: the game
%                                 identifier (game_uuid_text), the player
%                                 (player_uuid_text), and the first and the
%                                 last time stamp of the record of that
%                                 player (first_timestamp, last_timestamp).

game_start_times = readtable(cfg.paths.game_start_times_file);
game_start_times = renamevars(game_start_times, 'matched_game_uuid_text', 'game_uuid_text');

% The time stamps are read as text and then converted, to keep the milliseconds.
opts = detectImportOptions(cfg.paths.game_time_ranges_file);
opts = setvaropts(opts, {'first_timestamp', 'last_timestamp'}, 'Type', 'string');
game_time_ranges = readtable(cfg.paths.game_time_ranges_file, opts);
game_time_ranges.first_timestamp = datetime(game_time_ranges.first_timestamp, 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');
game_time_ranges.first_timestamp.Format = 'yyyy-MM-dd HH:mm:ss.SSS';
game_time_ranges.last_timestamp = datetime(game_time_ranges.last_timestamp, 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');
game_time_ranges.last_timestamp.Format = 'yyyy-MM-dd HH:mm:ss.SSS';

game_inputs.game_start_times = game_start_times;
game_inputs.game_time_ranges = game_time_ranges;

end
