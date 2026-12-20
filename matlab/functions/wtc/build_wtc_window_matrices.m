function [mats, build_notes] = build_wtc_window_matrices(signal, cfg, game_inputs, dyads)
%BUILD_WTC_WINDOW_MATRICES  Windowed inter- and intra-brain WTC matrices of all dyads.
%
% Every dyad that has files in the wavelet transform folder is processed.
% For every dyad and every game trial:
%   1. the wavelet transform coherence (WTC) is computed between the two
%      participants (inter-brain) and within each participant (intra-brain),
%      for every pair of regions;
%   2. the trial is cut to the time in which the game ran;
%   3. the coherence is averaged in sliding windows and scaled to [0, 1]
%      (min-max scaling, separately for the inter-brain,
%      the parent and the child matrices).
% The windows of all trials and dyads are stacked along the third dimension.
%
% A dyad is left out when one of its steps fails (for example a region is
% missing in one of the recordings, or no game is matched to the dyad).
% Every dyad that is left out is listed in build_notes.excluded with the
% reason. Cases for which no handling is defined stop the run with an error.
%
% Inputs
%   signal       One element of cfg.signals (fields name and data_label).
%   cfg          Output of smi_config.
%   game_inputs  Output of load_game_inputs.
%   dyads        Optional. Dyad numbers to build; empty or omitted = all dyads.
%
% Outputs
%   mats         Structure with the fields
%                  signal            name of the signal ('HbO' or 'HbR')
%                  roi_names         names of the rows and columns
%                  inter_brain       nROI x nROI x nWindows
%                  parent_intra      nROI x nROI x nWindows
%                  child_intra       nROI x nROI x nWindows
%                  dyad_id           nWindows x 1, dyad of every window
%                  trial             nWindows x 1, trial (1 to 8) of every window
%                  period_band_sec, trial_epochs, window_size_sec, stride_sec
%   build_notes  Structure with the tables
%                  excluded   dyads that were left out, with the reason
%                  messages   notes written during the build

if nargin < 4
    dyads = [];
end

roi_labels = cfg.roi_labels_in_data;
n_rois     = length(roi_labels);

mats = struct();
mats.signal          = signal.name;
mats.roi_names       = cfg.roi_names;
mats.inter_brain     = [];
mats.parent_intra    = [];
mats.child_intra     = [];
mats.dyad_id         = [];
mats.trial           = [];
mats.period_band_sec = cfg.period_band_sec;
mats.trial_epochs    = cfg.trial_epochs;
mats.window_size_sec = cfg.window_size_sec;
mats.stride_sec      = cfg.stride_sec;

excluded = cell(0, 2);     % dyad, reason
messages = cell(0, 2);     % dyad, message

[dyad_numbers, dyad_files] = list_wavelet_files_by_dyad(cfg);

for dyad_i = 1:length(dyad_numbers)
    dyad = dyad_numbers(dyad_i);
    file_names = dyad_files{dyad_i};
    if ~isempty(dyads) && ~ismember(dyad, dyads)
        continue
    end
    fprintf('Dyad %d (%s)\n', dyad, signal.name);

    n_trials_stacked = 0;
    try
        if length(file_names) ~= 2
            error('Expected two wavelet transform files, found %d.', length(file_names));
        end
        file_x = fullfile(cfg.paths.wavelet_dir, file_names{1});
        file_y = fullfile(cfg.paths.wavelet_dir, file_names{2});
        recording_x = load(file_x);
        recording_y = load(file_y);

        %% Regions and signal
        rois_x = unique({recording_x.data.wtVals.ROI});
        rois_y = unique({recording_y.data.wtVals.ROI});
        if sum(ismember(roi_labels, rois_x)) ~= n_rois || sum(ismember(roi_labels, rois_y)) ~= n_rois
            error('A region is missing in one of the recordings.');
        end

        recording_x.data.wtVals = recording_x.data.wtVals( ...
            ismember({recording_x.data.wtVals.ROI}, roi_labels));
        recording_y.data.wtVals = recording_y.data.wtVals( ...
            ismember({recording_y.data.wtVals.ROI}, roi_labels));

        recording_x.data.wtVals = recording_x.data.wtVals( ...
            strcmp({recording_x.data.wtVals.DataType}, signal.data_label));
        recording_y.data.wtVals = recording_y.data.wtVals( ...
            strcmp({recording_y.data.wtVals.DataType}, signal.data_label));
        if numel(recording_x.data.wtVals) ~= n_rois || numel(recording_y.data.wtVals) ~= n_rois
            error('smi:stop', ['Dyad %d: expected one "%s" wavelet transform per region, ' ...
                'found %d and %d.'], dyad, signal.data_label, ...
                numel(recording_x.data.wtVals), numel(recording_y.data.wtVals));
        end

        %% Sampling interval
        dt_x = mean(seconds(diff(recording_x.data.SampleTimeStamps.Time)));
        dt_y = mean(seconds(diff(recording_y.data.SampleTimeStamps.Time)));
        if abs(dt_x - dt_y) > 1e-5
            error('smi:stop', ['Dyad %d: the sampling interval differs between the two ' ...
                'recordings. No handling is defined for this case.'], dyad);
        end
        if floor(1 / dt_x) ~= 5
            messages(end + 1, :) = {dyad, sprintf('Sampling rate is %.4g Hz', 1 / dt_x)}; %#ok<AGROW>
        end

        %% Wavelet transform coherence
        inter_wtc = wtc_by_epochs(recording_x, recording_y, cfg.period_band_sec, cfg.trial_epochs);
        x_wtc     = wtc_by_epochs(recording_x, recording_x, cfg.period_band_sec, cfg.trial_epochs);
        y_wtc     = wtc_by_epochs(recording_y, recording_y, cfg.period_band_sec, cfg.trial_epochs);

        %% Games of the dyad
        dyad_games = game_inputs.game_start_times( ...
            game_inputs.game_start_times.grp_nm == dyad, {'game_uuid_text', 'Time', 'Event'});
        dyad_games = renamevars(dyad_games, 'Time', 'start_time');
        dyad_time_ranges = game_inputs.game_time_ranges( ...
            ismember(game_inputs.game_time_ranges.game_uuid_text, dyad_games.game_uuid_text), :);

        if isempty(dyad_games)
            error('No games were found for this dyad.');
        end
        if height(dyad_games) ~= length(cfg.trial_epochs)
            error('smi:stop', 'Dyad %d: expected %d games, found %d.', ...
                dyad, length(cfg.trial_epochs), height(dyad_games));
        end
        if any(ismissing(dyad_games.start_time))
            error('smi:stop', 'Dyad %d: a game has no start time.', dyad);
        end
        dyad_games = sortrows(dyad_games, 'start_time', 'ascend');

        % The participant with the odd subject number is the parent.
        x_is_parent = mod(subject_number_of_file(file_x), 2) == 1;

        %% Trials
        for trial_i = 1:length(cfg.trial_epochs)
            epoch = cfg.trial_epochs{trial_i};
            start_event = split(epoch, '-');
            start_event = start_event{1};
            event_ind = find(strcmp(start_event, {recording_x.data.Events.Event}));

            inter_epoch = inter_wtc(strcmp({inter_wtc.epoch}, epoch));
            x_epoch     = x_wtc(strcmp({x_wtc.epoch}, epoch));
            y_epoch     = y_wtc(strcmp({y_wtc.epoch}, epoch));

            game_id = dyad_games(trial_i, "game_uuid_text").Variables;
            game_time_range = dyad_time_ranges(strcmp(dyad_time_ranges.game_uuid_text, game_id), :);

            %% Times of the trial in the recording and in the game record
            event_start_x = recording_x.data.Events(event_ind).Time;
            event_start_y = recording_y.data.Events(event_ind).Time;
            event_end_x   = recording_x.data.Events(event_ind + 1).Time;

            if event_start_x ~= event_start_y
                error('smi:stop', ['Dyad %d, trial %d: the start event has different times in ' ...
                    'the two recordings. No handling is defined for this case.'], dyad, trial_i);
            end

            game_start_time = dyad_games(trial_i, "start_time").Variables;
            if day(event_start_x) - day(game_start_time) ~= 0
                error('smi:stop', ['Dyad %d, trial %d: the recording and the game are not from ' ...
                    'the same date. No handling is defined for this case.'], dyad, trial_i);
            end

            % The clock of the game record is shifted by whole hours
            % relative to the clock of the recording.
            if isempty(game_time_range)
                error('Trial %d: no time range was found for its game.', trial_i);
            end
            game_first_time = min(game_time_range.first_timestamp);
            game_last_time  = max(game_time_range.last_timestamp);
            clock_shift_hours = round(hours(event_start_x - game_first_time));
            game_end_time = game_last_time + hours(clock_shift_hours);

            session_times = recording_x.data.SampleTimeStamps.Time;
            epoch_times = session_times(session_times >= event_start_x & session_times < event_end_x);

            n_wtc_samples = length(inter_epoch(1).wtc);
            if abs(length(epoch_times) - n_wtc_samples) < 2
                epoch_times = epoch_times(1:n_wtc_samples);
            else
                error('Trial %d: the number of time stamps (%d) does not match the length of the coherence (%d).', ...
                    trial_i, length(epoch_times), n_wtc_samples);
            end

            start_gap_ms = ms_difference_within_hour(epoch_times(1), game_start_time);
            end_gap_ms   = ms_difference_within_hour(epoch_times(end), game_end_time);
            if start_gap_ms > 3000
                messages(end + 1, :) = {dyad, sprintf('Trial %d: start of the recording epoch and of the game differ by %g ms', trial_i, start_gap_ms)}; %#ok<AGROW>
            end
            if end_gap_ms > 3000
                messages(end + 1, :) = {dyad, sprintf('Trial %d: end of the recording epoch and of the game differ by %g ms', trial_i, end_gap_ms)}; %#ok<AGROW>
            end
            if start_gap_ms > 6000
                error('Trial %d: start of the recording epoch and of the game differ by %g ms.', trial_i, start_gap_ms);
            end
            if end_gap_ms > 10000
                error('Trial %d: end of the recording epoch and of the game differ by %g ms.', trial_i, end_gap_ms);
            end

            %% The part of the trial in which the game ran
            trial_start = max([epoch_times(1), game_start_time]);
            trial_end   = min([epoch_times(end), game_end_time]);

            [~, start_idx] = min(abs(epoch_times - trial_start));
            closest_start_time = epoch_times(start_idx);
            [~, end_idx] = min(abs(epoch_times - trial_end));
            closest_end_time = epoch_times(end_idx);

            if seconds(closest_end_time - closest_start_time) < 30
                error('Trial %d is too short (%g seconds).', trial_i, ...
                    seconds(closest_end_time - closest_start_time));
            end

            in_trial = epoch_times >= closest_start_time & epoch_times <= closest_end_time;

            % The game record of the same period, at twice the sampling
            % rate of the recording, must have the matching length.
            n_game_samples = count_game_samples(game_time_range, dt_x / 2, ...
                closest_start_time, closest_end_time);
            if abs(n_game_samples - sum(in_trial)) > 2
                error('Trial %d: the game record and the recording are not aligned (%d, %d).', ...
                    trial_i, n_game_samples, sum(in_trial));
            end

            for i = 1:length(inter_epoch)
                inter_epoch(i).wtc = inter_epoch(i).wtc(in_trial);
                x_epoch(i).wtc     = x_epoch(i).wtc(in_trial);
                y_epoch(i).wtc     = y_epoch(i).wtc(in_trial);
            end

            %% Mean coherence in sliding windows
            [inter_raw, inter_norm, inter_rois] = ...
                mean_wtc_in_windows(inter_epoch, cfg.window_size_sec, cfg.stride_sec);
            [~, x_norm, x_rois] = ...
                mean_wtc_in_windows(x_epoch, cfg.window_size_sec, cfg.stride_sec);
            [~, y_norm, y_rois] = ...
                mean_wtc_in_windows(y_epoch, cfg.window_size_sec, cfg.stride_sec);

            n_game_windows = count_sliding_windows(n_game_samples, ...
                cfg.window_size_sec, cfg.stride_sec, dt_x);
            if abs(size(inter_raw, 3) - n_game_windows) > 1
                error('Trial %d: the windows of the game record and of the recording are not aligned (%d, %d).', ...
                    trial_i, size(inter_raw, 3), n_game_windows);
            end

            %% Parent and child, regions in the order of the configuration
            if x_is_parent
                parent_norm = x_norm;  parent_rois = x_rois;
                child_norm  = y_norm;  child_rois  = y_rois;
            else
                parent_norm = y_norm;  parent_rois = y_rois;
                child_norm  = x_norm;  child_rois  = x_rois;
            end

            inter_mat  = reorder_rois(inter_norm, inter_rois, roi_labels);
            parent_mat = reorder_rois(parent_norm, parent_rois, roi_labels);
            child_mat  = reorder_rois(child_norm, child_rois, roi_labels);

            if ~isequal(size(inter_mat), size(parent_mat), size(child_mat))
                error('smi:stop', ['Dyad %d, trial %d: the inter-brain and intra-brain matrices ' ...
                    'differ in size. No handling is defined for this case.'], dyad, trial_i);
            end

            %% Stack
            n_windows = size(inter_mat, 3);
            mats.inter_brain  = cat(3, mats.inter_brain, inter_mat);
            mats.parent_intra = cat(3, mats.parent_intra, parent_mat);
            mats.child_intra  = cat(3, mats.child_intra, child_mat);
            mats.dyad_id      = [mats.dyad_id; repmat(dyad, n_windows, 1)];
            mats.trial        = [mats.trial; repmat(trial_i, n_windows, 1)];
            n_trials_stacked  = n_trials_stacked + 1;
        end

    catch err
        if strcmp(err.identifier, 'smi:stop')
            rethrow(err);
        end
        if n_trials_stacked > 0
            error('smi:stop', ['Dyad %d failed after %d of its trials were built (%s). ' ...
                'No handling is defined for a dyad with part of its trials.'], ...
                dyad, n_trials_stacked, err.message);
        end
        excluded(end + 1, :) = {dyad, err.message}; %#ok<AGROW>
        fprintf('  Dyad %d is left out: %s\n', dyad, err.message);
    end
end

build_notes = struct();
build_notes.excluded = cell2table(excluded, 'VariableNames', {'dyad_id', 'reason'});
build_notes.messages = cell2table(messages, 'VariableNames', {'dyad_id', 'message'});

end


function subject_number = subject_number_of_file(file_name)
% Subject number from the "sub=" part of a wavelet transform file name.

token = regexp(file_name, 'sub=(\d+)', 'tokens');
if isempty(token)
    error('Subject number not found in the file name.');
end
subject_number = str2double(token{1}{1});

end


function reordered = reorder_rois(mat, mat_rois, roi_labels)
% Rows and columns of mat in the order of roi_labels.

[is_present, idx] = ismember(roi_labels, mat_rois);
if ~all(is_present)
    error('smi:stop', 'A region is missing in a windowed matrix. No handling is defined for this case.');
end
reordered = mat(idx, idx, :);

end


function ms_diff = ms_difference_within_hour(time_a, time_b)
% Difference between two times in milliseconds, from their minutes and
% seconds only (the hour is ignored).

ms_a = (minute(time_a) * 60 + second(time_a)) * 1000;
ms_b = (minute(time_b) * 60 + second(time_b)) * 1000;
ms_diff = ms_a - ms_b;

end
