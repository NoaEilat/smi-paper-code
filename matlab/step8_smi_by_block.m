function step8_smi_by_block()
%STEP8_SMI_BY_BLOCK  SMI computed separately for every block of trials.
%
% For every block listed in the configuration, the SMI is computed from
% the windows of the trials of that block only. The low and the high set
% are therefore defined within the block.
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/smi_by_block_<signal>.csv
%           columns block, signal, dyad_id, role, roi, smi

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

for signal_i = 1:numel(cfg.sensitivity_signals)
    signal_name = cfg.sensitivity_signals{signal_i};

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal_name)), 'mats');
    metrics = node_strength_and_ibs(loaded.mats);

    block_table = table();
    for block_i = 1:numel(cfg.blocks)
        block = cfg.blocks(block_i);

        in_block = ismember(metrics.trial, block.trials);
        smi = compute_smi(select_windows(metrics, in_block), cfg.smi_q_low, cfg.smi_q_high);

        t = smi_long_table(smi, signal_name);
        t = addvars(t, repmat({block.name}, height(t), 1), ...
            'Before', 1, 'NewVariableNames', {'block'});
        block_table = [block_table; t]; %#ok<AGROW>
    end

    writetable(block_table, fullfile(cfg.paths.output_dir, ...
        sprintf('smi_by_block_%s.csv', signal_name)));

    fprintf('%s: SMI of %d blocks written.\n', signal_name, numel(cfg.blocks));
end

end
