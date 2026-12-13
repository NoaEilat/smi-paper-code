function step6_smi_by_threshold()
%STEP6_SMI_BY_THRESHOLD  SMI with alternative thresholds of inter-brain synchrony.
%
% The SMI is computed again for every pair of quantile levels listed in
% the configuration. For every pair the function also counts, per dyad and
% region, the trials that contribute windows to the low and to the high set.
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/smi_by_threshold_<signal>.csv
%           columns q_low, q_high, signal, dyad_id, role, roi, smi
%         output/trials_per_set_by_threshold_<signal>.csv
%           columns q_low, q_high, dyad_id, roi, n_trials,
%           n_trials_in_low_set, n_trials_in_high_set,
%           n_windows_in_low_set, n_windows_in_high_set

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

assert(numel(cfg.threshold_q_low) == numel(cfg.threshold_q_high), ...
    'threshold_q_low and threshold_q_high must have the same length.');

for signal_i = 1:numel(cfg.sensitivity_signals)
    signal_name = cfg.sensitivity_signals{signal_i};

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal_name)), 'mats');
    metrics = node_strength_and_ibs(loaded.mats);

    smi_table    = table();
    trials_table = table();
    for pair_i = 1:numel(cfg.threshold_q_low)
        q_low  = cfg.threshold_q_low(pair_i);
        q_high = cfg.threshold_q_high(pair_i);

        smi = compute_smi(metrics, q_low, q_high);
        smi_table = [smi_table; ...
            add_thresholds(smi_long_table(smi, signal_name), q_low, q_high)]; %#ok<AGROW>

        counts = trials_per_set(metrics, q_low, q_high);
        trials_table = [trials_table; add_thresholds(counts, q_low, q_high)]; %#ok<AGROW>
    end

    writetable(smi_table, fullfile(cfg.paths.output_dir, ...
        sprintf('smi_by_threshold_%s.csv', signal_name)));
    writetable(trials_table, fullfile(cfg.paths.output_dir, ...
        sprintf('trials_per_set_by_threshold_%s.csv', signal_name)));

    fprintf('%s: SMI for %d pairs of thresholds written.\n', signal_name, numel(cfg.threshold_q_low));
end

end


function t = add_thresholds(t, q_low, q_high)
% The table with the two quantile levels as its first columns.

n = height(t);
t = addvars(t, repmat(q_low, n, 1), repmat(q_high, n, 1), ...
    'Before', 1, 'NewVariableNames', {'q_low', 'q_high'});

end
