function prep = prepare_dyad_for_shuffle(file_x, file_y, signal, cfg)
%PREPARE_DYAD_FOR_SHUFFLE  Everything of one dyad that does not depend on the shift.
%
% Loads the two recordings of a dyad, keeps the wavelet transforms of the
% requested signal, cuts both recordings to the stretch of the trials, and
% computes the windowed intra-brain matrices of the participant that is
% not shifted (the second file of the dyad).
%
% Inputs
%   file_x, file_y  Full paths of the two wavelet transform files of the
%                   dyad. The first is the participant that is shifted.
%   signal          One element of cfg.signals.
%   cfg             Output of smi_config.
%
% Output
%   prep  Structure with the fields
%           recording_x, recording_y  trimmed recordings
%           x_is_parent               true when the shifted participant is
%                                     the parent
%           sampling_rate             samples per second (rounded)
%           y_norm, y_rois            windowed intra-brain matrices of the
%                                     second participant per trial, and
%                                     their region labels

roi_labels = cfg.roi_labels_in_data;
n_rois     = length(roi_labels);

recording_x = load(file_x);
recording_y = load(file_y);

%% Regions and signal
rois_x = unique({recording_x.data.wtVals.ROI});
rois_y = unique({recording_y.data.wtVals.ROI});
if sum(ismember(roi_labels, rois_x)) ~= n_rois || sum(ismember(roi_labels, rois_y)) ~= n_rois
    error('A region is missing in one of the recordings.');
end

recording_x.data.wtVals = recording_x.data.wtVals( ...
    ismember({recording_x.data.wtVals.ROI}, roi_labels) & ...
    strcmp({recording_x.data.wtVals.DataType}, signal.data_label));
recording_y.data.wtVals = recording_y.data.wtVals( ...
    ismember({recording_y.data.wtVals.ROI}, roi_labels) & ...
    strcmp({recording_y.data.wtVals.DataType}, signal.data_label));
if numel(recording_x.data.wtVals) ~= n_rois || numel(recording_y.data.wtVals) ~= n_rois
    error('smi:stop', 'Expected one "%s" wavelet transform per region, found %d and %d.', ...
        signal.data_label, numel(recording_x.data.wtVals), numel(recording_y.data.wtVals));
end

%% Sampling rate
dt_x = mean(seconds(diff(recording_x.data.SampleTimeStamps.Time)));
dt_y = mean(seconds(diff(recording_y.data.SampleTimeStamps.Time)));
if isnan(dt_x) || isnan(dt_y)
    error('The sampling interval of a recording could not be determined.');
end
if abs(dt_x - dt_y) > 1e-5
    error('smi:stop', ['The sampling interval differs between the two recordings. ' ...
        'No handling is defined for this case.']);
end

%% Stretch of the trials
first_marker = split(cfg.trial_epochs{1}, '-');
first_marker = first_marker{1};
last_marker  = split(cfg.trial_epochs{end}, '-');
last_marker  = last_marker{end};
[recording_x, recording_y] = trim_recordings_to_trials(recording_x, recording_y, first_marker, last_marker);

%% Intra-brain matrices of the participant that is not shifted
y_wtc = wtc_by_epochs(recording_y, recording_y, cfg.period_band_sec, cfg.trial_epochs);
n_trials = length(cfg.trial_epochs);
y_norm = cell(1, n_trials);
y_rois = cell(1, n_trials);
for trial_i = 1:n_trials
    y_epoch = y_wtc(strcmp({y_wtc.epoch}, cfg.trial_epochs{trial_i}));
    [~, y_norm{trial_i}, y_rois{trial_i}] = ...
        mean_wtc_in_windows(y_epoch, cfg.window_size_sec, cfg.stride_sec);
end

%% The participant with the odd subject number is the parent
token = regexp(file_x, 'sub=(\d+)', 'tokens');
if isempty(token)
    error('Subject number not found in the file name.');
end

prep = struct();
prep.recording_x   = recording_x;
prep.recording_y   = recording_y;
prep.x_is_parent   = mod(str2double(token{1}{1}), 2) == 1;
prep.sampling_rate = round(1 / dt_y);
prep.y_norm        = y_norm;
prep.y_rois        = y_rois;

end
