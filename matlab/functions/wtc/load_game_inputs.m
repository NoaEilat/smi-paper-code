function game_inputs = load_game_inputs(cfg)
%LOAD_GAME_INPUTS  Game records used to cut every trial to the time of its game.
%
% Output
%   game_inputs.game_start_times  One row per game: the dyad (grp_nm), the
%                                 game identifier (game_uuid_text), the
%                                 start time (Time) and the event (Event).
%   game_inputs.game_positions    Positions of the two players over time,
%                                 one row per player and time stamp.

game_start_times = readtable(cfg.paths.game_start_times_file);
game_start_times = renamevars(game_start_times, 'matched_game_uuid_text', 'game_uuid_text');

% The time stamps are read as text and then converted, to keep the milliseconds.
opts = detectImportOptions(cfg.paths.game_positions_file);
opts = setvaropts(opts, 'timestamp', 'Type', 'string');
game_positions = readtable(cfg.paths.game_positions_file, opts);
game_positions.timestamp = datetime(game_positions.timestamp, 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');
game_positions.timestamp.Format = 'yyyy-MM-dd HH:mm:ss.SSS';

game_inputs.game_start_times = game_start_times;
game_inputs.game_positions   = game_positions;

end
