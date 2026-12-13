function step5_behavior()
%STEP5_BEHAVIOR  Movement coordination of every dyad: mean directional alignment and alignment stability.
%
% For every game of the dyads that have an SMI (step 2):
%   1. the positions of the two players are resampled to a common time
%      grid, and the directional alignment (cosine of the angle between
%      the two velocity vectors) is computed for every step of the grid;
%   2. the mean directional alignment and the alignment stability of the
%      game are computed.
% The measures of a dyad are the means over its games.
%
% Reads   output/smi_<signal>.csv (step 2; for the list of dyads)
%         the game positions and the list of games (see smi_config)
% Writes  output/behavior_per_game.csv
%           columns dyad_id, game_uuid_text, n_samples,
%           mean_directional_alignment, alignment_stability
%         output/behavior_per_dyad.csv
%           columns dyad_id, n_games, mean_directional_alignment,
%           alignment_stability

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

smi_table = readtable(fullfile(cfg.paths.output_dir, sprintf('smi_%s.csv', cfg.signals(1).name)));
dyads = unique(smi_table.dyad_id);

game_list = load_game_list(cfg.paths.behavior_game_list_file, dyads);

% Positions, with the time stamps read as text and then converted, to keep
% the milliseconds.
opts = detectImportOptions(cfg.paths.behavior_positions_file);
opts = setvaropts(opts, 'timestamp', 'Type', 'string');
positions = readtable(cfg.paths.behavior_positions_file, opts);
positions.timestamp = datetime(positions.timestamp, 'Format', 'yyyy-MM-dd HH:mm:ss.SSS');
positions.timestamp.Format = 'yyyy-MM-dd HH:mm:ss.SSS';
positions = positions(ismember(string(positions.game_uuid_text), game_list.game_uuid_text), :);

features   = game_features_per_sample(positions, cfg.behavior_resolution_sec);
game_table = behavior_per_game(features, game_list);

dyad_table = groupsummary(game_table, 'dyad_id', 'mean', ...
    {'mean_directional_alignment', 'alignment_stability'});
dyad_table = renamevars(dyad_table, ...
    {'GroupCount', 'mean_mean_directional_alignment', 'mean_alignment_stability'}, ...
    {'n_games', 'mean_directional_alignment', 'alignment_stability'});

writetable(game_table, fullfile(cfg.paths.output_dir, 'behavior_per_game.csv'));
writetable(dyad_table, fullfile(cfg.paths.output_dir, 'behavior_per_dyad.csv'));

fprintf('Behavior of %d dyads (%d games) written.\n', height(dyad_table), height(game_table));

end
