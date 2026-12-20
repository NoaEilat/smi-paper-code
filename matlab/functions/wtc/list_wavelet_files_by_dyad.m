function [dyad_numbers, dyad_files] = list_wavelet_files_by_dyad(cfg)
%LIST_WAVELET_FILES_BY_DYAD  All wavelet transform files of the folder, grouped by dyad.
%
% The dyads are listed in the order in which they first appear in the
% folder listing. The dyad number is read from the "grp=" part of the file
% name. Files without that part are not wavelet transforms of a
% participant and are skipped.
%
% Outputs
%   dyad_numbers  Row vector of dyad numbers.
%   dyad_files    Cell array; element i holds the file names of dyad i.

files = dir(fullfile(cfg.paths.wavelet_dir, '*.mat'));
if isempty(files)
    error('smi:stop', 'No wavelet transform files were found in %s.', cfg.paths.wavelet_dir);
end

group_labels = {};
dyad_numbers = [];
dyad_files   = {};
for i = 1:length(files)
    file_name = files(i).name;
    token = regexp(file_name, 'grp=([\d\.]+)', 'tokens');
    if isempty(token)
        continue
    end
    group_label  = token{1}{1};
    group_number = str2double(group_label);

    group_ind = find(strcmp(group_labels, group_label));
    if isempty(group_ind)
        group_labels{end + 1} = group_label;      %#ok<AGROW>
        dyad_numbers(end + 1) = group_number;     %#ok<AGROW>
        dyad_files{end + 1}   = {file_name};      %#ok<AGROW>
    else
        dyad_files{group_ind}{end + 1} = file_name; %#ok<AGROW>
    end
end

end
