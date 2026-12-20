function game_list = load_game_list(file_name, dyads)
%LOAD_GAME_LIST  Games of every dyad, from the list of games played in the lab.
%
% The list holds one row per game in the order in which the games were
% played. The dyad label is written only in the row of the first game of a
% dyad; every following row without a label belongs to the same dyad. The
% dyad number is the first number in the label.
%
% Inputs
%   file_name  CSV file with the columns game_uuid_text and "group ID".
%   dyads      Dyad numbers to keep.
%
% Output
%   game_list  Table with the columns dyad_id and game_uuid_text, one row
%              per game of the requested dyads.

opts = detectImportOptions(file_name);
opts = setvaropts(opts, 'groupID', 'Type', 'string');
opts = setvaropts(opts, 'game_start_time', 'Type', 'string');
opts = setvaropts(opts, 'game_end_time', 'Type', 'string');
data = readtable(file_name, opts);

% Carry the label of a dyad forward to its following games.
label_of_row = strings(height(data), 1);
current_label = '';
for i = 1:height(data)
    if ~ismissing(data.groupID(i))
        current_label = data.groupID(i);
    end
    label_of_row(i) = current_label;
end

% The dyad number is the first number in the label.
dyad_id = zeros(height(data), 1);
for i = 1:height(data)
    numbers = regexp(label_of_row(i), '\d+', 'match');
    if ~isempty(numbers)
        dyad_id(i) = str2double(numbers{1});
    end
end

game_uuid_text = string(data.game_uuid_text);
keep = ismember(dyad_id, dyads) & ~ismissing(game_uuid_text) & strlength(game_uuid_text) > 0;
game_list = table(dyad_id(keep), game_uuid_text(keep), ...
    'VariableNames', {'dyad_id', 'game_uuid_text'});

end
