function smi_table = smi_long_table(smi, signal_name)
%SMI_LONG_TABLE  SMI values as a table with one row per dyad, role and region.
%
% Inputs
%   smi          Output of compute_smi.
%   signal_name  Name of the signal ('HbO' or 'HbR').
%
% Output
%   smi_table  Table with the columns signal, dyad_id, role, roi, smi.

n_dyads = length(smi.dyad_ids);
n_rois  = length(smi.roi_names);
roles   = {'parent', 'child'};
values  = {smi.parent, smi.child};

n_rows  = n_dyads * numel(roles) * n_rois;
signal  = repmat({signal_name}, n_rows, 1);
dyad_id = nan(n_rows, 1);
role    = cell(n_rows, 1);
roi     = cell(n_rows, 1);
smi_val = nan(n_rows, 1);

row = 0;
for dyad_i = 1:n_dyads
    for role_i = 1:numel(roles)
        for roi_i = 1:n_rois
            row = row + 1;
            dyad_id(row) = smi.dyad_ids(dyad_i);
            role{row}    = roles{role_i};
            roi{row}     = smi.roi_names{roi_i};
            smi_val(row) = values{role_i}(dyad_i, roi_i);
        end
    end
end

smi_table = table(signal, dyad_id, role, roi, smi_val, ...
    'VariableNames', {'signal', 'dyad_id', 'role', 'roi', 'smi'});

end
