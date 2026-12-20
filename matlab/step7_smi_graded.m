function step7_smi_graded()
%STEP7_SMI_GRADED  Graded versions of the SMI.
%
% The index is computed with graded weights instead of two sets: with the
% windows divided into bins, and with one weight per window (continuous
% version). The versions are listed in the configuration. The SMI itself
% (two sets) is included with the label "dichotomous".
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/smi_graded_<signal>.csv
%           columns version, signal, dyad_id, role, roi, smi

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

for signal_i = 1:numel(cfg.sensitivity_signals)
    signal_name = cfg.sensitivity_signals{signal_i};

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal_name)), 'mats');
    metrics = node_strength_and_ibs(loaded.mats);

    smi = compute_smi(metrics, cfg.smi_q_low, cfg.smi_q_high);
    graded_table = add_version(smi_long_table(smi, signal_name), 'dichotomous');

    for version_i = 1:numel(cfg.graded_versions)
        version = cfg.graded_versions(version_i);
        if strcmp(version.type, 'bins')
            smi = compute_smi_graded(metrics, 'bins', version.n_bins);
        else
            smi = compute_smi_graded(metrics, version.type);
        end
        graded_table = [graded_table; ...
            add_version(smi_long_table(smi, signal_name), version.label)]; %#ok<AGROW>
    end

    writetable(graded_table, fullfile(cfg.paths.output_dir, ...
        sprintf('smi_graded_%s.csv', signal_name)));

    fprintf('%s: %d graded versions written.\n', signal_name, numel(cfg.graded_versions));
end

end


function t = add_version(t, label)
% The table with the label of the version as its first column.

t = addvars(t, repmat({label}, height(t), 1), 'Before', 1, 'NewVariableNames', {'version'});

end
