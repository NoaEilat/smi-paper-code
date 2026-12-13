function step9_intra_brain_difference()
%STEP9_INTRA_BRAIN_DIFFERENCE  Mean intra-brain difference matrices per seed region.
%
% For every seed region, the difference of the intra-brain coherence
% between the windows of high and of low inter-brain synchrony of the
% seed, averaged across dyads (see intra_brain_difference_by_seed). The
% matrices illustrate which connections of each brain carry the SMI.
%
% Reads   output/wtc_window_matrices_<signal>.mat (step 1)
% Writes  output/intra_brain_difference_<signal>.csv, one row per role,
%         seed region and pair of regions (columns signal, role, seed_roi,
%         roi_1, roi_2, mean_difference, n_dyads)

addpath(fileparts(mfilename('fullpath')));
setup_paths();
cfg = smi_config();

for signal_i = 1:numel(cfg.signals)
    signal = cfg.signals(signal_i);

    loaded = load(fullfile(cfg.paths.output_dir, ...
        sprintf('wtc_window_matrices_%s.mat', signal.name)), 'mats');

    differences = intra_brain_difference_by_seed(loaded.mats, cfg.smi_q_low, cfg.smi_q_high);

    roles  = {'parent', 'child'};
    values = {differences.parent, differences.child};
    n_rois = length(differences.roi_names);
    n_rows = numel(roles) * n_rois^3;

    role            = cell(n_rows, 1);
    seed_roi        = cell(n_rows, 1);
    roi_1           = cell(n_rows, 1);
    roi_2           = cell(n_rows, 1);
    mean_difference = nan(n_rows, 1);

    row = 0;
    for role_i = 1:numel(roles)
        for seed_i = 1:n_rois
            for i = 1:n_rois
                for j = 1:n_rois
                    row = row + 1;
                    role{row}            = roles{role_i};
                    seed_roi{row}        = differences.roi_names{seed_i};
                    roi_1{row}           = differences.roi_names{i};
                    roi_2{row}           = differences.roi_names{j};
                    mean_difference(row) = values{role_i}(i, j, seed_i);
                end
            end
        end
    end

    signal_name = repmat({signal.name}, n_rows, 1);
    n_dyads     = repmat(differences.n_dyads, n_rows, 1);
    difference_table = table(signal_name, role, seed_roi, roi_1, roi_2, mean_difference, n_dyads, ...
        'VariableNames', {'signal', 'role', 'seed_roi', 'roi_1', 'roi_2', 'mean_difference', 'n_dyads'});

    writetable(difference_table, fullfile(cfg.paths.output_dir, ...
        sprintf('intra_brain_difference_%s.csv', signal.name)));

    fprintf('%s: difference matrices of %d dyads written.\n', signal.name, differences.n_dyads);
end

end
