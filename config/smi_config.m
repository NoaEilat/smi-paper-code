function cfg = smi_config()
%SMI_CONFIG  Paths and settings of all analysis steps.
%
% The data folders are set in config/local_paths.m. To create it, copy
% config/local_paths_template.m to config/local_paths.m and edit the paths.
% Without that file the defaults below are used (a folder named "data"
% next to the code). Every other value is a setting of the analysis as
% reported in the paper.

repo_root = fileparts(fileparts(mfilename('fullpath')));

%% Paths
paths = struct();
paths.repo_root  = repo_root;
paths.output_dir = fullfile(repo_root, 'output');

% Wavelet transforms: two .mat files per dyad, one per participant. Every
% file in this folder is processed.
paths.wavelet_dir = fullfile(repo_root, 'data', 'wavelet_transforms');

% Game times used to cut every trial to the time in which the game ran
% (step 1): the start time of every game, and the first and last time stamp
% of the record of each player in every game.
paths.game_start_times_file = fullfile(repo_root, 'data', 'behavior', ...
    'trial_game_start_times.csv');
paths.game_time_ranges_file = fullfile(repo_root, 'data', 'behavior', ...
    'trial_game_time_ranges.csv');

% Game records used for the behavioral measures (step 5): the positions of
% the two players over time, and the list of the games of every dyad.
paths.behavior_positions_file = fullfile(repo_root, 'data', 'behavior', 'game_positions.csv');
paths.behavior_game_list_file = fullfile(repo_root, 'data', 'behavior', 'game_list.csv');

if exist(fullfile(repo_root, 'config', 'local_paths.m'), 'file') == 2
    paths = local_paths(paths);
end
cfg.paths = paths;

%% Signals
% name: the term used in the paper and in the output files.
% data_label: the label of the signal in the wavelet transform files.
cfg.signals = struct( ...
    'name',       {'HbO',  'HbR'}, ...
    'data_label', {'O2Hb', 'HHb'});

%% Regions of interest
% roi_labels_in_data: the labels in the wavelet transform files.
% roi_names: the names used in the paper, in the same order.
cfg.roi_labels_in_data = {'lDLPFC', 'lIFG', 'lParietal', 'mPFC', 'rParietal', 'rIFG', 'rDLPFC'};
cfg.roi_names          = {'lDLPFC', 'lIFG', 'lIPL',      'mPFC', 'rIPL',      'rIFG', 'rDLPFC'};

%% Wavelet transform coherence (WTC)
% Band of wavelet periods over which the coherence is averaged, in seconds.
cfg.period_band_sec = [6 66];
% The eight game trials. Each trial runs from one event marker to the next.
cfg.trial_epochs = {'O.1-O.2', 'O.3-O.4', 'O.5-O.6', 'O.7-O.8', ...
    'O.9-O.10', 'O.11-O.12', 'O.13-O.14', 'O.15-O.16'};
% Sliding windows over which the coherence is averaged.
cfg.window_size_sec = 30;
cfg.stride_sec      = 1;

%% Synchrony Modulation Index (SMI)
% Windows of a dyad with inter-brain synchrony at or below the q_low
% quantile form the low set; windows at or above the q_high quantile form
% the high set.
cfg.smi_q_low  = 0.33;
cfg.smi_q_high = 0.66;

%% Shuffle null of the SMI (step 3)
% The wavelet transforms of one participant of every dyad are shifted
% circularly in time. The shifts are evenly spaced between the two values
% of shuffle_shift_range_sec (seconds).
cfg.shuffle_shift_range_sec = [60 260];
cfg.shuffle_n_shifts        = 1000;

%% Behavior
% Spacing of the time grid to which the positions of the two players are
% resampled, in seconds.
cfg.behavior_resolution_sec = 0.05;

%% Sensitivity analyses of the SMI
% Signals for which the sensitivity analyses (steps 6 to 8) are run.
cfg.sensitivity_signals = {'HbO'};

% Step 6: alternative thresholds. Every column is one pair of quantile
% levels (low set at or below q_low, high set at or above q_high).
cfg.threshold_q_low  = [0.20 0.25 0.30 0.33 0.35 0.40 0.45 0.50];
cfg.threshold_q_high = [0.80 0.75 0.70 0.66 0.65 0.60 0.55 0.50];

% Step 7: graded versions of the SMI (see compute_smi_graded).
cfg.graded_versions = struct( ...
    'label',  {'bins_5', 'bins_7', 'bins_10', 'bins_20', 'continuous'}, ...
    'type',   {'bins',   'bins',   'bins',    'bins',    'rank'}, ...
    'n_bins', {5,        7,        10,        20,        NaN});

% Step 8: blocks of trials for which the SMI is computed separately.
cfg.blocks = struct( ...
    'name',   {'spontaneous', 'intentional'}, ...
    'trials', {1:4,           5:8});

end
