function score_table = specificity_long_table(scores, signal_name)
%SPECIFICITY_LONG_TABLE  Seed-by-target scores as a table with one row per value.
%
% Inputs
%   scores       Output of smi_seed_by_target.
%   signal_name  Name of the signal ('HbO' or 'HbR').
%
% Output
%   score_table  Table with the columns signal, dyad_id, role, seed_roi,
%                target_roi, score. Rows with seed_roi equal to target_roi
%                hold the SMI of the region.

n_dyads = length(scores.dyad_ids);
n_rois  = length(scores.roi_names);
roles   = {'parent', 'child'};
values  = {scores.parent, scores.child};

n_rows     = n_dyads * numel(roles) * n_rois * n_rois;
signal     = repmat({signal_name}, n_rows, 1);
dyad_id    = nan(n_rows, 1);
role       = cell(n_rows, 1);
seed_roi   = cell(n_rows, 1);
target_roi = cell(n_rows, 1);
score      = nan(n_rows, 1);

row = 0;
for dyad_i = 1:n_dyads
    for role_i = 1:numel(roles)
        for seed_i = 1:n_rois
            for target_j = 1:n_rois
                row = row + 1;
                dyad_id(row)    = scores.dyad_ids(dyad_i);
                role{row}       = roles{role_i};
                seed_roi{row}   = scores.roi_names{seed_i};
                target_roi{row} = scores.roi_names{target_j};
                score(row)      = values{role_i}(dyad_i, seed_i, target_j);
            end
        end
    end
end

score_table = table(signal, dyad_id, role, seed_roi, target_roi, score);

end
