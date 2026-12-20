function wtc_entries = wtc_by_epochs(recording_x, recording_y, period_band_sec, epochs_to_compute)
%WTC_BY_EPOCHS  Wavelet transform coherence between two recordings, per epoch.
%
% The coherence is computed from the wavelet transforms of the two
% recordings for every pair of regions (one region of recording_x, one of
% recording_y) and every epoch that exists in both recordings. An epoch
% runs from one event marker to the next. The coherence is then averaged
% over the wavelet periods of the requested band, which gives one time
% series per pair of regions and epoch.
%
% Passing the same recording twice gives the intra-brain coherence of that
% participant; passing the two participants of a dyad gives the
% inter-brain coherence.
%
% Inputs
%   recording_x, recording_y  Structures loaded from two wavelet transform
%                             files (field "data"). data.wtVals must hold
%                             the transforms of one signal only, all with
%                             the same scale and period vectors.
%   period_band_sec           [low high], band of wavelet periods in seconds.
%   epochs_to_compute         Optional cell array of epoch names
%                             ('<start event>-<end event>'). When given,
%                             only these epochs are returned.
%
% Output
%   wtc_entries  Structure array, one element per epoch and pair of regions:
%                  roi_1, roi_2  region of recording_x and of recording_y
%                  epoch         '<start event>-<end event>'
%                  wtc           coherence over time (row vector)
%                  dt            sampling interval in seconds

if nargin < 4
    epochs_to_compute = {};
end

transforms_x = recording_x.data.wtVals;
transforms_y = recording_y.data.wtVals;
% When the two inputs are the same recording, the coefficients and their
% smoothed power are computed once.
same_recording = isequal(size(transforms_x), size(transforms_y)) && ...
    isequal({transforms_x.ROI}, {transforms_y.ROI}) && ...
    isequal(transforms_x(1).wave, transforms_y(1).wave);

scale  = transforms_x(1).scale;
period = transforms_x(1).period;
same_scales = @(t) isequal(t.scale, scale) && isequal(t.period, period);
assert(all(arrayfun(same_scales, transforms_x)) && all(arrayfun(same_scales, transforms_y)), ...
    'The wavelet transforms must share one scale vector and one period vector.');

% Spacing between the wavelet scales, used by the smoothing operator.
dj = recording_x.data.Dj;

sinv = 1 ./ (scale');
period_ind = [ ...
    find(period >= period_band_sec(1), 1, 'first'), ...
    find(period <  period_band_sec(2), 1, 'last')];

matched_epochs = match_epochs(epochs_of_recording(recording_x), epochs_of_recording(recording_y));

wtc_entries = struct('roi_1', {}, 'roi_2', {}, 'epoch', {}, 'wtc', {}, 'dt', {});
entry_count = 0;

for epoch_i = 1:size(matched_epochs, 2)
    nx = matched_epochs(1, epoch_i).EndIndex - matched_epochs(1, epoch_i).StartIndex + 1;
    ny = matched_epochs(2, epoch_i).EndIndex - matched_epochs(2, epoch_i).StartIndex + 1;
    n = min(nx, ny);

    % An epoch whose length differs by more than 5 samples between the two
    % recordings ends the computation: this epoch and the epochs after it
    % are not computed.
    if abs(nx - ny) > 5
        break
    end

    epoch_name = [matched_epochs(1, epoch_i).StartEvent '-' matched_epochs(1, epoch_i).EndEvent];
    if ~isempty(epochs_to_compute) && ~any(strcmp(epochs_to_compute, epoch_name))
        continue
    end

    ix = [matched_epochs(1, epoch_i).StartIndex, ...
          matched_epochs(1, epoch_i).StartIndex + n - 1];
    iy = [matched_epochs(2, epoch_i).StartIndex, ...
          matched_epochs(2, epoch_i).StartIndex + n - 1];

    timestamps_x = recording_x.data.SampleTimeStamps(ix(1):ix(2), :);
    dt = mean(seconds(diff(timestamps_x.Time)));

    % Wavelet coefficients of the epoch and their smoothed power, once per
    % region.
    n_x = numel(transforms_x);
    X  = cell(1, n_x);
    sX = cell(1, n_x);
    for a = 1:n_x
        X{a}  = transforms_x(a).wave(:, ix(1):ix(2));
        sX{a} = smoothwavelet(sinv(:, ones(1, n)) .* (abs(X{a}).^2), dt, period, dj, scale);
    end
    if same_recording
        Y  = X;
        sY = sX;
    else
        n_y = numel(transforms_y);
        Y  = cell(1, n_y);
        sY = cell(1, n_y);
        for b = 1:n_y
            Y{b}  = transforms_y(b).wave(:, iy(1):iy(2));
            sY{b} = smoothwavelet(sinv(:, ones(1, n)) .* (abs(Y{b}).^2), dt, period, dj, scale);
        end
    end

    for a = 1:numel(X)
        for b = 1:numel(Y)
            % Cross wavelet transform and wavelet coherence.
            Wxy  = X{a} .* conj(Y{b});
            sWxy = smoothwavelet(sinv(:, ones(1, n)) .* Wxy, dt, period, dj, scale);
            Rsq  = abs(sWxy).^2 ./ (sX{a} .* sY{b});

            entry_count = entry_count + 1;
            wtc_entries(entry_count).roi_1 = transforms_x(a).ROI;
            wtc_entries(entry_count).roi_2 = transforms_y(b).ROI;
            wtc_entries(entry_count).epoch = epoch_name;
            % Mean coherence over the periods of the band.
            wtc_entries(entry_count).wtc = mean(Rsq(period_ind(1):period_ind(2), :), 1);
            wtc_entries(entry_count).dt  = dt;
        end
    end
end

if isempty(wtc_entries)
    error('No coherence could be computed: the two recordings share no epoch of matching length.');
end
if ~isempty(epochs_to_compute)
    is_computed = ismember(epochs_to_compute, {wtc_entries.epoch});
    if ~all(is_computed)
        error('The coherence of epoch %s could not be computed.', ...
            strjoin(epochs_to_compute(~is_computed), ', '));
    end
end

end


function epochs = epochs_of_recording(recording)
% Epochs of a recording: every epoch runs from one event to the next
% (events sorted by time). Indices are in samples.

events = table2struct(sortrows(struct2table(recording.data.Events), 'Time', 'ascend'));

epochs = struct([]);
for epoch_i = 1:numel(events) - 1
    epochs(epoch_i).StartEvent = events(epoch_i).Event;
    epochs(epoch_i).StartIndex = events(epoch_i).Sample;
    epochs(epoch_i).EndEvent   = events(epoch_i + 1).Event;
    epochs(epoch_i).EndIndex   = events(epoch_i + 1).Sample - 1;
end

end
