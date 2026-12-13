function game_table = behavior_per_game(features, game_list)
%BEHAVIOR_PER_GAME  Mean directional alignment and alignment stability of every game.
%
% Inputs
%   features   Output of game_features_per_sample.
%   game_list  Output of load_game_list.
%
% Output
%   game_table  game_list with the added columns n_samples,
%               mean_directional_alignment and alignment_stability. A game
%               without samples has NaN in both measures.

n_games = height(game_list);
n_samples                  = zeros(n_games, 1);
mean_directional_alignment = nan(n_games, 1);
stability                  = nan(n_games, 1);

for game_i = 1:n_games
    in_game = features.game_uuid_text == game_list.game_uuid_text(game_i);
    alignment = features.directional_correlation(in_game);

    n_samples(game_i) = sum(in_game);
    if n_samples(game_i) > 0
        mean_directional_alignment(game_i) = mean(alignment, 'omitnan');
        stability(game_i) = alignment_stability(alignment);
    end
end

game_table = game_list;
game_table.n_samples                  = n_samples;
game_table.mean_directional_alignment = mean_directional_alignment;
game_table.alignment_stability        = stability;

end
