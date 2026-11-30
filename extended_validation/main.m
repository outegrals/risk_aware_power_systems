% Run the standalone validation studies (default: smoke).
if ~exist('validation_mode','var'), validation_mode='smoke'; end
validation_root=fileparts(mfilename('fullpath'));
addpath(fullfile(validation_root,'matlab'),'-begin');
validation_summary=run_studies(validation_mode);
