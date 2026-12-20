function step1_build_wtc_matrices(dyads)
%STEP1_BUILD_WTC_MATRICES  Windowed inter- and intra-brain WTC matrices, HbO and HbR.
%
% Reads the wavelet transforms of every participant and the times of the
% games, and writes for each signal:
%   output/wtc_window_matrices_<signal>.mat   the matrices of all dyads
%                                             (structure "mats", see
%                                             build_wtc_window_matrices)
%   output/build_excluded_dyads_<signal>.csv  dyads that were left out, with
%                                             the reason
%   output/build_messages_<signal>.csv        notes written during the build
%
% Usage
%   step1_build_wtc_matrices()        all dyads
%   step1_build_wtc_matrices([10 43]) only the listed dyads (a quick test;
%                                     the output files get the suffix _test)

if nargin < 1
    dyads = [];
end

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

if ~exist(cfg.paths.output_dir, 'dir')
    mkdir(cfg.paths.output_dir);
end

suffix = '';
if ~isempty(dyads)
    suffix = '_test';
end

game_inputs = load_game_inputs(cfg);

for signal_i = 1:numel(cfg.signals)
    signal = cfg.signals(signal_i);

    [mats, build_notes] = build_wtc_window_matrices(signal, cfg, game_inputs, dyads);

    if isempty(mats.dyad_id)
        error('No dyad was built for %s. See the reasons printed above.', signal.name);
    end

    save(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s%s.mat', signal.name, suffix)), 'mats', 'build_notes');
    writetable(build_notes.excluded, fullfile(cfg.paths.output_dir, ...
        sprintf('build_excluded_dyads_%s%s.csv', signal.name, suffix)));
    writetable(build_notes.messages, fullfile(cfg.paths.output_dir, ...
        sprintf('build_messages_%s%s.csv', signal.name, suffix)));

    fprintf('%s: %d dyads, %d windows.\n', signal.name, ...
        numel(unique(mats.dyad_id)), numel(mats.dyad_id));
end

end
