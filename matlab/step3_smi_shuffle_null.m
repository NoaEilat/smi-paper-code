function step3_smi_shuffle_null(shift_positions)
%STEP3_SMI_SHUFFLE_NULL  Null distribution of the SMI under circular time shifts.
%
% For every dyad, the wavelet transforms of one participant (the first
% file of the dyad) are shifted circularly in time, which breaks the
% temporal relation between the two brains and keeps the structure of
% each signal. The window matrices and the SMI are computed again for
% every shift. The null value of a shift is the mean SMI across dyads.
%
% The shifts are evenly spaced between the two values of
% cfg.shuffle_shift_range_sec; their number is cfg.shuffle_n_shifts. All
% dyads receive the same shifts in seconds.
%
% A dyad is left out when it cannot be prepared (for example a region is
% missing, or the recordings cannot be cut to the stretch of the trials).
% The dyads that were left out are listed with the reason.
%
% This step takes long: about 2.5 seconds per dyad and shift on one core.
% The shifts of a dyad run in parallel when the Parallel Computing Toolbox
% is available.
%
% Reads   the wavelet transform files
% Writes  output/smi_shuffle_per_dyad_<signal>.csv
%           columns signal, shift_index, shift_sec, dyad_id, n_windows,
%           role, roi, smi
%         output/smi_shuffle_null_<signal>.csv
%           columns signal, shift_index, shift_sec, role, roi, mean_smi,
%           n_dyads
%         output/smi_shuffle_excluded_dyads_<signal>.csv
%
% Usage
%   step3_smi_shuffle_null()            all shifts
%   step3_smi_shuffle_null([1 2 1000])  only the shifts at these positions
%                                       of the list (a quick test; the
%                                       output files get the suffix _test)

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

n_all_shifts = cfg.shuffle_n_shifts;
if nargin < 1 || isempty(shift_positions)
    shift_positions = 1:n_all_shifts;
    suffix = '';
else
    suffix = '_test';
end
all_shifts_sec = linspace(cfg.shuffle_shift_range_sec(1), cfg.shuffle_shift_range_sec(2), n_all_shifts);
shifts_sec = all_shifts_sec(shift_positions);
n_shifts   = numel(shift_positions);
n_rois     = length(cfg.roi_names);

if ~exist(cfg.paths.output_dir, 'dir')
    mkdir(cfg.paths.output_dir);
end

[dyad_numbers, dyad_files] = list_wavelet_files_by_dyad(cfg);

for signal_i = 1:numel(cfg.signals)
    signal = cfg.signals(signal_i);

    dyad_ids   = [];
    smi_parent = [];     % dyads x shifts x regions
    smi_child  = [];
    n_windows  = [];     % dyads x shifts
    excluded   = cell(0, 2);

    for dyad_i = 1:length(dyad_numbers)
        dyad = dyad_numbers(dyad_i);
        fprintf('Dyad %d (%s)\n', dyad, signal.name);

        % Preparation of the dyad, and one pass without a shift to confirm
        % that every trial can be computed.
        try
            file_names = dyad_files{dyad_i};
            if length(file_names) ~= 2
                error('Expected two wavelet transform files, found %d.', length(file_names));
            end
            prep = prepare_dyad_for_shuffle( ...
                fullfile(cfg.paths.wavelet_dir, file_names{1}), ...
                fullfile(cfg.paths.wavelet_dir, file_names{2}), signal, cfg);
            smi_of_shifted_dyad(prep, 0, cfg);
        catch err
            if strcmp(err.identifier, 'smi:stop')
                rethrow(err);
            end
            excluded(end + 1, :) = {dyad, err.message}; %#ok<AGROW>
            fprintf('  Dyad %d is left out: %s\n', dyad, err.message);
            continue
        end

        % The shifts in samples of this dyad, from its sampling rate.
        all_shifts_samples = round(linspace( ...
            cfg.shuffle_shift_range_sec(1) * prep.sampling_rate, ...
            cfg.shuffle_shift_range_sec(2) * prep.sampling_rate, n_all_shifts));
        shifts_samples = all_shifts_samples(shift_positions);

        dyad_parent  = nan(n_shifts, n_rois);
        dyad_child   = nan(n_shifts, n_rois);
        dyad_windows = nan(n_shifts, 1);
        parfor shift_i = 1:n_shifts
            [dyad_parent(shift_i, :), dyad_child(shift_i, :), dyad_windows(shift_i)] = ...
                smi_of_shifted_dyad(prep, shifts_samples(shift_i), cfg);
        end

        dyad_ids   = [dyad_ids; dyad];                                        %#ok<AGROW>
        smi_parent = cat(1, smi_parent, reshape(dyad_parent, 1, n_shifts, n_rois));
        smi_child  = cat(1, smi_child, reshape(dyad_child, 1, n_shifts, n_rois));
        n_windows  = [n_windows; dyad_windows'];                              %#ok<AGROW>
    end

    if isempty(dyad_ids)
        error('No dyad could be prepared for %s. See the reasons printed above.', signal.name);
    end

    per_dyad_table = shuffle_per_dyad_table(signal.name, shift_positions, shifts_sec, ...
        dyad_ids, n_windows, smi_parent, smi_child, cfg.roi_names);
    null_table = shuffle_null_table(signal.name, shift_positions, shifts_sec, ...
        smi_parent, smi_child, cfg.roi_names);

    writetable(per_dyad_table, fullfile(cfg.paths.output_dir, ...
        sprintf('smi_shuffle_per_dyad_%s%s.csv', signal.name, suffix)));
    writetable(null_table, fullfile(cfg.paths.output_dir, ...
        sprintf('smi_shuffle_null_%s%s.csv', signal.name, suffix)));
    writetable(cell2table(excluded, 'VariableNames', {'dyad_id', 'reason'}), ...
        fullfile(cfg.paths.output_dir, ...
        sprintf('smi_shuffle_excluded_dyads_%s%s.csv', signal.name, suffix)));

    fprintf('%s: null of %d shifts from %d dyads written.\n', signal.name, n_shifts, numel(dyad_ids));
end

end


function t = shuffle_per_dyad_table(signal_name, shift_positions, shifts_sec, ...
    dyad_ids, n_windows, smi_parent, smi_child, roi_names)
% One row per shift, dyad, role and region.

roles  = {'parent', 'child'};
values = {smi_parent, smi_child};
[n_dyads, n_shifts, n_rois] = size(smi_parent);
n_rows = n_dyads * n_shifts * numel(roles) * n_rois;

shift_index = nan(n_rows, 1);
shift_sec   = nan(n_rows, 1);
dyad_id     = nan(n_rows, 1);
windows     = nan(n_rows, 1);
role        = cell(n_rows, 1);
roi         = cell(n_rows, 1);
smi         = nan(n_rows, 1);

row = 0;
for shift_i = 1:n_shifts
    for dyad_i = 1:n_dyads
        for role_i = 1:numel(roles)
            for roi_i = 1:n_rois
                row = row + 1;
                shift_index(row) = shift_positions(shift_i);
                shift_sec(row)   = shifts_sec(shift_i);
                dyad_id(row)     = dyad_ids(dyad_i);
                windows(row)     = n_windows(dyad_i, shift_i);
                role{row}        = roles{role_i};
                roi{row}         = roi_names{roi_i};
                smi(row)         = values{role_i}(dyad_i, shift_i, roi_i);
            end
        end
    end
end

signal = repmat({signal_name}, n_rows, 1);
t = table(signal, shift_index, shift_sec, dyad_id, windows, role, roi, smi, ...
    'VariableNames', {'signal', 'shift_index', 'shift_sec', 'dyad_id', 'n_windows', 'role', 'roi', 'smi'});

end


function t = shuffle_null_table(signal_name, shift_positions, shifts_sec, smi_parent, smi_child, roi_names)
% One row per shift, role and region: the mean SMI across dyads.

roles  = {'parent', 'child'};
values = {smi_parent, smi_child};
[n_dyads, n_shifts, n_rois] = size(smi_parent);
n_rows = n_shifts * numel(roles) * n_rois;

shift_index = nan(n_rows, 1);
shift_sec   = nan(n_rows, 1);
role        = cell(n_rows, 1);
roi         = cell(n_rows, 1);
mean_smi    = nan(n_rows, 1);

row = 0;
for shift_i = 1:n_shifts
    for role_i = 1:numel(roles)
        for roi_i = 1:n_rois
            row = row + 1;
            shift_index(row) = shift_positions(shift_i);
            shift_sec(row)   = shifts_sec(shift_i);
            role{row}        = roles{role_i};
            roi{row}         = roi_names{roi_i};
            mean_smi(row)    = mean(values{role_i}(:, shift_i, roi_i));
        end
    end
end

signal  = repmat({signal_name}, n_rows, 1);
n_dyads = repmat(n_dyads, n_rows, 1);
t = table(signal, shift_index, shift_sec, role, roi, mean_smi, n_dyads);

end
