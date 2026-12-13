function [x_trimmed, y_trimmed] = trim_recordings_to_trials(recording_x, recording_y, first_marker, last_marker)
%TRIM_RECORDINGS_TO_TRIALS  Cut the two recordings of a dyad to the stretch of the trials.
%
% The wavelet transforms of both recordings are cut to the stretch from
% the first marker (start of the first trial) to the last marker (end of
% the last trial). The events inside the stretch are kept, with their
% sample numbers counted from the first marker.
%
% The end of the stretch is read from the epoch that starts at the last
% marker, so a recording needs an event after the last marker. A dyad
% without such an event in both recordings cannot be trimmed, and the
% function ends with an error.
%
% Inputs
%   recording_x, recording_y  Structures loaded from the two wavelet
%                             transform files of a dyad (field "data").
%   first_marker, last_marker Names of the two event markers.
%
% Outputs
%   x_trimmed, y_trimmed  The recordings with trimmed data.wtVals.wave and
%                         data.Events. data.SampleTimeStamps is unchanged.

% Epochs that start at one of the two markers, in each recording.
recordings = {recording_x, recording_y};
marker_epochs = cell(2, 1);
for i = 1:2
    events = table2struct(sortrows(struct2table(recordings{i}.data.Events), 'Time', 'ascend'));

    epochs = struct([]);
    epoch_count = 1;
    for event_i = 1:numel(events) - 1
        if any(strcmp(events(event_i).Event, {first_marker, last_marker}))
            epochs(epoch_count).StartEvent = events(event_i).Event;
            epochs(epoch_count).StartIndex = events(event_i).Sample;
            epochs(epoch_count).EndEvent   = events(event_i + 1).Event;
            epochs(epoch_count).EndIndex   = events(event_i + 1).Sample - 1;
            epoch_count = epoch_count + 1;
        end
    end
    marker_epochs{i} = epochs;
end

matched_epochs = match_epochs(marker_epochs{1}, marker_epochs{2});

start_x = matched_epochs(1, 1).StartIndex;
start_y = matched_epochs(2, 1).StartIndex;
end_x   = matched_epochs(1, 2).StartIndex;
end_y   = matched_epochs(2, 2).StartIndex;

x_trimmed = recording_x;
y_trimmed = recording_y;
for row_i = 1:size(x_trimmed.data.wtVals, 2)
    x_trimmed.data.wtVals(row_i).wave = recording_x.data.wtVals(row_i).wave(:, start_x:end_x);
    y_trimmed.data.wtVals(row_i).wave = recording_y.data.wtVals(row_i).wave(:, start_y:end_y);
end

x_trimmed.data.Events = events_between_markers(recording_x.data.Events, first_marker, last_marker);
y_trimmed.data.Events = events_between_markers(recording_y.data.Events, first_marker, last_marker);

end


function trimmed_events = events_between_markers(events, first_marker, last_marker)
% The events from the first occurrence of first_marker to the last
% occurrence of last_marker, with sample numbers counted from the first.

start_idx = find(strcmp({events.Event}, first_marker), 1, 'first');
end_idx   = find(strcmp({events.Event}, last_marker), 1, 'last');
if isempty(start_idx) || isempty(end_idx) || end_idx < start_idx
    error('Start or end marker not found (or out of order).');
end

trimmed_events = events(start_idx:end_idx);
first_sample = trimmed_events(1).Sample;
samples = num2cell([trimmed_events.Sample] - first_sample + 1);
[trimmed_events.Sample] = samples{:};

end
