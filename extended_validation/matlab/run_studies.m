function summary=run_studies(mode)
% Standalone reviewer experiments. Full mode uses 30 dynamic replicates.
if nargin<1, mode='smoke'; end
assert(ismember(mode,{'smoke','full'}));
root=fileparts(fileparts(mfilename('fullpath')));
previousPath=path; cleanup=onCleanup(@()path(previousPath));
addpath(fullfile(root,'matlab'),'-begin');
assert(strcmp(which('rap.physics'),fullfile(root,'matlab','+rap','physics.m')));
out=fullfile(root,'results',mode); if ~isfolder(out),mkdir(out);end
summary=struct('mode',mode,'matlab',version,'computer',computer,'status','running');
rap.save_report(out,'validation_summary',summary); started=tic;
validate_market_comparison(out);
validate_risk_and_caps(out);
validate_dynamic_microgrids(out,mode);
audit_dynamic_microgrids(out);
validate_dispatch_feasibility(out);
render_microgrid_evidence(out);
validate_state_communication(out,mode);
if strcmp(mode,'full'),render_results_gallery(out);end
summary.status='passed'; summary.elapsed_seconds=toc(started);
rap.save_report(out,'validation_summary',summary);
fprintf('Validation results: %s\n',out);
end
