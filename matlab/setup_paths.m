function setup_paths()
%SETUP_PATHS  Add the configuration and function folders to the MATLAB path.

matlab_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(matlab_dir), 'config'));
addpath(genpath(fullfile(matlab_dir, 'functions')));

end
