function step2_compute_smi()
%STEP2_COMPUTE_SMI  Synchrony Modulation Index per dyad, role and region, HbO and HbR.
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/smi_<signal>.csv, one row per dyad, role and region
%         (columns signal, dyad_id, role, roi, smi)

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

for signal_i = 1:numel(cfg.signals)
    signal = cfg.signals(signal_i);

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal.name)), 'mats');

    metrics = node_strength_and_ibs(loaded.mats);
    smi     = compute_smi(metrics, cfg.smi_q_low, cfg.smi_q_high);

    smi_table = smi_long_table(smi, signal.name);
    writetable(smi_table, fullfile(cfg.paths.output_dir, sprintf('smi_%s.csv', signal.name)));

    fprintf('%s: SMI of %d dyads written.\n', signal.name, numel(smi.dyad_ids));
end

end
