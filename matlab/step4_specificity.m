function step4_specificity()
%STEP4_SPECIFICITY  Specificity scores: modulation of every region by every seed region.
%
% For every seed region, the windows of a dyad are divided by the
% inter-brain synchrony of the seed, and the modulation of node strength
% is computed for all regions (see smi_seed_by_target).
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/specificity_<signal>.csv, one row per dyad, role, seed
%         region and target region (columns signal, dyad_id, role,
%         seed_roi, target_roi, score)

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

for signal_i = 1:numel(cfg.signals)
    signal = cfg.signals(signal_i);

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal.name)), 'mats');

    metrics = node_strength_and_ibs(loaded.mats);
    scores  = smi_seed_by_target(metrics, cfg.smi_q_low, cfg.smi_q_high);

    score_table = specificity_long_table(scores, signal.name);
    writetable(score_table, fullfile(cfg.paths.output_dir, ...
        sprintf('specificity_%s.csv', signal.name)));

    fprintf('%s: specificity scores of %d dyads written.\n', signal.name, numel(scores.dyad_ids));
end

end
