function features = game_features_per_sample(varargin)
%GAME_FEATURES_PER_SAMPLE  Distance and directional alignment of the two players over time.
%
% The positions of the two players of a game are resampled to a common,
% evenly spaced time grid. For every pair of consecutive grid points the
% function returns the mean distance between the players and their
% directional alignment (the cosine of the angle between the two velocity
% vectors).
%
% Usage
%   features = game_features_per_sample(positions, resolution_sec, Name, Value)
%
% Inputs
%   positions       Table with the columns game_uuid_text, player_uuid_text,
%                   timestamp, pos_x, pos_y, collision_flag.
%   resolution_sec  Spacing of the time grid in seconds.
% Optional name-value pairs
%   'epsilonVel'            Speeds at or below this value are treated as no
%                           movement (default 1e-6).
%   'forcedStartTime'       Start of the time grid (default: the first time
%                           stamp that both players have).
%   'forcedEndTime'         End of the time grid (default: the last time
%                           stamp that both players have).
%   'forcedTimeCorrection'  Hours added to the time stamps of the game.
%
% Output
%   features  Table with one row per pair of consecutive grid points:
%             game_uuid_text, window_start_time, euclidean_distance,
%             directional_correlation, collisions_player1,
%             collisions_player2, collisions_overall.

par = inputParser();
par.addRequired('rawData', @istable);
par.addRequired('resolutionSec', @isnumeric);
par.addParameter('epsilonVel', 1e-6, @isnumeric);
par.addParameter('forcedStartTime', nan);
par.addParameter('forcedEndTime', nan);
par.addParameter('forcedTimeCorrection', nan);
parse(par, varargin{:});

rawData              = par.Results.rawData;
resolutionSec        = par.Results.resolutionSec;
epsilonVel           = par.Results.epsilonVel;
forcedStartTime      = par.Results.forcedStartTime;
forcedEndTime        = par.Results.forcedEndTime;
forcedTimeCorrection = par.Results.forcedTimeCorrection;

uniqueGames = unique(rawData.game_uuid_text);
if ~isnan(forcedTimeCorrection)
    rawData.timestamp = rawData.timestamp + hours(forcedTimeCorrection);
end

% Every row is computed from two consecutive grid points.
windowLength = 2;
stride = 2;

%% First pass: number of rows
totalNumRows = 0;
for gameIdx = 1:length(uniqueGames)
    currentGame = uniqueGames{gameIdx};
    gameData    = rawData(strcmp(rawData.game_uuid_text, currentGame), :);

    % A game is used only if it has exactly two players.
    players = unique(gameData.player_uuid_text);
    if length(players) ~= 2
        continue;
    end

    [aligned_times, ~, ~, ~, ~, ~, ~] = ...
        resamplePlayerData(gameData, players, resolutionSec, forcedStartTime, forcedEndTime);
    if isempty(aligned_times)
        continue;
    end

    n = length(aligned_times);
    if n < windowLength
        windowLength = n;
    end
    nWindows = 1 + floor((n - windowLength) / stride);
    if nWindows < 1
        continue;
    end

    totalNumRows = totalNumRows + nWindows;
end

%% Table of the results
column_names = {'game_uuid_text', 'window_start_time', 'euclidean_distance', ...
    'directional_correlation', 'collisions_player1', 'collisions_player2', 'collisions_overall'};
results = table('Size', [totalNumRows, length(column_names)], ...
    'VariableTypes', {'string', 'datetime', 'double', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', column_names);
results.window_start_time.Format = 'yyyy-MM-dd HH:mm:ss.SSS';

%% Second pass: values
rowOffset = 0;
for gameIdx = 1:length(uniqueGames)
    currentGame = uniqueGames{gameIdx};
    gameData    = rawData(strcmp(rawData.game_uuid_text, currentGame), :);

    players = unique(gameData.player_uuid_text);
    if length(players) ~= 2
        warning('Game %s does not have exactly 2 players. Skipping.', currentGame);
        continue;
    end

    [aligned_times, p1_pos_x, p1_pos_y, p2_pos_x, p2_pos_y, ...
        collisions_player1, collisions_player2] = ...
        resamplePlayerData(gameData, players, resolutionSec, forcedStartTime, forcedEndTime);
    if isempty(aligned_times)
        continue;
    end

    n = length(aligned_times);
    if n < windowLength
        windowLength = n;
    end
    numberOfWindows = 1 + floor((n - windowLength) / stride);

    for w = 1:numberOfWindows
        startIdx = floor((w - 1) * stride + 1);
        endIdx = startIdx + windowLength - 1;
        windowMask = startIdx:endIdx;

        if length(windowMask) ~= 2
            error('A row must be computed from exactly two grid points.')
        end

        [euclidean_distance, directional_correlation] = ...
            calculateMetrics(p1_pos_x(windowMask), p1_pos_y(windowMask), ...
                             p2_pos_x(windowMask), p2_pos_y(windowMask), ...
                             aligned_times(windowMask), epsilonVel);

        collisions_p1      = sum(collisions_player1(windowMask), "omitnan");
        collisions_p2      = sum(collisions_player2(windowMask), "omitnan");
        overall_collisions = collisions_p1 + collisions_p2;

        rowOffset = rowOffset + 1;
        results.game_uuid_text(rowOffset)          = string(currentGame);
        results.window_start_time(rowOffset)       = aligned_times(startIdx);
        results.euclidean_distance(rowOffset)      = euclidean_distance;
        results.directional_correlation(rowOffset) = directional_correlation;
        results.collisions_player1(rowOffset)      = collisions_p1;
        results.collisions_player2(rowOffset)      = collisions_p2;
        results.collisions_overall(rowOffset)      = overall_collisions;
    end
end

features = results;

end


function [aligned_times, p1_pos_x, p1_pos_y, p2_pos_x, p2_pos_y, ...
    collisions_player1, collisions_player2] = ...
    resamplePlayerData(gameData, players, resolutionSec, forcedStartTime, forcedEndTime)
% Positions and collisions of the two players on a common time grid.

gameData = sortrows(gameData, "timestamp");
p1_data = gameData(strcmp(gameData.player_uuid_text, players{1}), :);
p2_data = gameData(strcmp(gameData.player_uuid_text, players{2}), :);

% Period in which both players have data.
startTime = max([p1_data.timestamp(1), p2_data.timestamp(1)]);
endTime   = min([p1_data.timestamp(end), p2_data.timestamp(end)]);

if startTime >= endTime
    aligned_times      = datetime.empty;
    p1_pos_x           = [];
    p1_pos_y           = [];
    p2_pos_x           = [];
    p2_pos_y           = [];
    collisions_player1 = [];
    collisions_player2 = [];
    return;
end

if isnan(second(forcedStartTime))
    final_start_time = startTime;
else
    final_start_time = forcedStartTime;
end

if isnan(second(forcedEndTime))
    final_end_time = endTime;
else
    final_end_time = forcedEndTime;
end

aligned_times = final_start_time : seconds(resolutionSec) : final_end_time;
% The end time is added when the grid stops before it.
if aligned_times(end) < final_end_time
    aligned_times(end + 1) = final_end_time;
end

p1_pos_x = interp1(p1_data.timestamp, p1_data.pos_x, aligned_times, 'linear', 'extrap');
p1_pos_y = interp1(p1_data.timestamp, p1_data.pos_y, aligned_times, 'linear', 'extrap');
p2_pos_x = interp1(p2_data.timestamp, p2_data.pos_x, aligned_times, 'linear', 'extrap');
p2_pos_y = interp1(p2_data.timestamp, p2_data.pos_y, aligned_times, 'linear', 'extrap');

collisions_player1 = round(interp1(p1_data.timestamp, double(p1_data.collision_flag), ...
                                   aligned_times, 'nearest'));
collisions_player2 = round(interp1(p2_data.timestamp, double(p2_data.collision_flag), ...
                                   aligned_times, 'nearest'));

end


function [euclidean_distance, directional_correlation] = ...
    calculateMetrics(pos1_x, pos1_y, pos2_x, pos2_y, times, epsilonVel)
% Mean distance between the players and the cosine of the angle between
% their velocity vectors.

euclidean_distance = mean(sqrt((pos1_x - pos2_x).^2 + (pos1_y - pos2_y).^2));

dt   = seconds(diff(times));
v1_x = diff(pos1_x) ./ dt;
v1_y = diff(pos1_y) ./ dt;
v2_x = diff(pos2_x) ./ dt;
v2_y = diff(pos2_y) ./ dt;

v1_mag = sqrt(v1_x.^2 + v1_y.^2);
v2_mag = sqrt(v2_x.^2 + v2_y.^2);

validVel = (v1_mag > epsilonVel) & (v2_mag > epsilonVel);
if any(validVel)
    dotProduct = v1_x(validVel) .* v2_x(validVel) + v1_y(validVel) .* v2_y(validVel);
    dcorr      = dotProduct ./ (v1_mag(validVel) .* v2_mag(validVel));
    directional_correlation = mean(dcorr);
else
    directional_correlation = NaN;
end

end
